/* -----------------------------------------------------------------------
   GutIBM – Unit tests for Track D / PR-D3:
     Opt-in secondary private carbon substrate (carbon2) with per-strain
     utilization capability (initial_strains[].can_utilize_carbon2),
     sharing locked metabolism.yield_carbon in both bulk chemostat mode
     and 3D spatial PDE mode, with 100% backward compatibility when off.
   ----------------------------------------------------------------------- */

#include "config_json.h"
#include "hdf5_writer.h"
#include "error.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

// RAII temporary config file in current working directory (avoids hardcoded
// shared temp paths per SonarCloud S5443).
struct ScopedConfigFile {
  std::filesystem::path path;

  ScopedConfigFile(const std::string& tag, const std::string& body)
      : path(std::filesystem::current_path()
             / ("gutibm_test_secondary_carbon_" + tag + ".json")) {
    std::ofstream out(path);
    assert(out.good());
    out << body;
    out.close();
  }

  ~ScopedConfigFile() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }

  ScopedConfigFile(const ScopedConfigFile&) = delete;
  ScopedConfigFile& operator=(const ScopedConfigFile&) = delete;
};

SimulationConfig make_chemostat_base(Real c1_feed, Real c1_init,
                                     bool c2_enabled,
                                     Real c2_feed, Real c2_init,
                                     Real dilution_rate_per_s,
                                     const std::string& uptake_limit = "delivery") {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;  // 4x4x4 = 64 cells, V = 1e-12 m^3
  cfg.species_subset = "carbon_only";
  cfg.carbon_boundary_conc = c1_feed;
  cfg.carbon_initial_conc = c1_init;
  cfg.carbon_bulk_chemostat_mode = true;
  cfg.culture_dilution_rate = dilution_rate_per_s;
  for (auto& spec : cfg.chemicals) {
    if (spec.name == species::CARBON) {
      spec.z_gradient_enabled = false;
      spec.boundary_conc = c1_feed;
      spec.initial_conc = c1_init;
      spec.bulk_chemostat_mode = true;
    }
  }
  cfg.carbon2.enabled = c2_enabled;
  cfg.carbon2.boundary_conc = c2_feed;
  cfg.carbon2.initial_conc = c2_init;
  cfg.carbon2.Km = 5.0e-3;
  cfg.carbon2.diffusivity = 5.0e-10;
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
  cfg.initial_population.async_cell_cycle = false;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 3600.0;
  cfg.time.output_interval = 3600.0;
  cfg.seed = 20260403;
  return cfg;
}

SimulationConfig make_spatial_base(Real c1_conc, bool c2_enabled,
                                   Real c2_conc,
                                   const std::string& uptake_limit) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;
  cfg.species_subset = "carbon_only";
  cfg.carbon_boundary_conc = c1_conc;
  cfg.carbon_initial_conc = c1_conc;
  cfg.carbon_bulk_chemostat_mode = false;
  cfg.culture_dilution_rate = 0.0;
  for (auto& spec : cfg.chemicals) {
    if (spec.name == species::CARBON) {
      spec.z_gradient_enabled = false;
      spec.boundary_conc = c1_conc;
      spec.initial_conc = c1_conc;
    }
  }
  cfg.carbon2.enabled = c2_enabled;
  cfg.carbon2.boundary_conc = c2_conc;
  cfg.carbon2.initial_conc = c2_conc;
  cfg.carbon2.Km = 5.0e-3;
  cfg.carbon2.diffusivity = 5.0e-10;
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
  cfg.closure.enforce_delivery_realization = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {"metabolism"};
  cfg.initial_population.placement = "z_slab";
  cfg.initial_population.z_min = 40.0e-6;
  cfg.initial_population.z_max = 60.0e-6;
  cfg.time.bio_dt = 30.0;
  cfg.time.total_time = 600.0;
  cfg.time.output_interval = 600.0;
  cfg.seed = 20260404;
  return cfg;
}

void assert_throws_config_error(const std::string& tag, const std::string& json) {
  ScopedConfigFile f(tag, json);
  bool threw = false;
  try {
    (void)InputParser::parse(f.path.string());
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
}

void test_parser_defaults_and_validation() {
  const SimulationConfig def = InputParser::default_config();
  assert(!def.carbon2.enabled);
  assert(def.carbon2.boundary_conc == 0.0);
  assert(!def.carbon2.initial_conc.has_value());
  assert(std::abs(def.carbon2.Km - 5.0e-3) < 1e-15);
  assert(std::abs(def.carbon2.diffusivity - 5.0e-10) < 1e-20);
  assert(def.carbon2.epithelial_boundary == "dirichlet");
  assert(def.carbon2.epithelial_transfer_coeff == 0.0);
  assert(def.carbon2.epithelial_flux == 0.0);
  for (const auto& strain : def.initial_strains) {
    assert(strain.can_utilize_carbon2 == 0.0);
  }
  for (const auto& spec : def.chemicals) {
    assert(spec.name != species::CARBON2);
  }
  assert(unexecuted_mechanism_params(def).empty());

  // Flat dot keys + bool-to-float coercion + partial float on initial_strains
  {
    ScopedConfigFile f("flat", R"({
      "carbon2.enabled": true,
      "carbon2.boundary_conc": 5.0,
      "carbon2.initial_conc": 2.5,
      "carbon2.Km": 0.01,
      "carbon2.diffusivity": 4.0e-10,
      "carbon2.epithelial_boundary": "robin",
      "carbon2.epithelial_transfer_coeff": 1.0e-5,
      "carbon2.epithelial_flux": 0.0,
      "initial_strains": [
        {"type": 1, "count": 10, "mu_max": 5.5e-4, "can_utilize_carbon2": false},
        {"type": 2, "count": 5, "mu_max": 5.5e-4, "can_utilize_carbon2": true},
        {"type": 3, "count": 5, "mu_max": 5.5e-4, "can_utilize_carbon2": 0.35}
      ]
    })");
    const SimulationConfig cfg = InputParser::parse(f.path.string());
    assert(cfg.carbon2.enabled);
    assert(std::abs(cfg.carbon2.boundary_conc - 5.0) < 1e-12);
    assert(cfg.carbon2.initial_conc.has_value());
    assert(std::abs(*cfg.carbon2.initial_conc - 2.5) < 1e-12);
    assert(std::abs(cfg.carbon2.Km - 0.01) < 1e-12);
    assert(std::abs(cfg.carbon2.diffusivity - 4.0e-10) < 1e-20);
    assert(cfg.carbon2.epithelial_boundary == "robin");
    assert(std::abs(cfg.carbon2.epithelial_transfer_coeff - 1.0e-5) < 1e-18);
    assert(cfg.initial_strains.size() == 3);
    assert(cfg.initial_strains[0].can_utilize_carbon2 == 0.0);
    assert(cfg.initial_strains[1].can_utilize_carbon2 == 1.0);
    assert(std::abs(cfg.initial_strains[2].can_utilize_carbon2 - 0.35) < 1e-12);

    bool found_c2 = false;
    for (const auto& spec : cfg.chemicals) {
      if (spec.name == species::CARBON2) {
        found_c2 = true;
        assert(std::abs(spec.boundary_conc - 5.0) < 1e-12);
        assert(std::abs(spec.initial_conc - 2.5) < 1e-12);
        assert(spec.epithelial_boundary_mode == EpithelialBoundaryMode::Robin);
      }
    }
    assert(found_c2);

    // Layer-2/3 capability guard flags carbon2.enabled
    const auto unexec = unexecuted_mechanism_params(cfg);
    assert(std::ranges::find(unexec, "carbon2.enabled") != unexec.end());

    // ConfigJson serialize/parse round-trip
    const std::string serialized = ConfigJson::serialize_document(cfg);
    ScopedConfigFile rt("roundtrip", serialized);
    const SimulationConfig parsed_rt = InputParser::parse(rt.path.string());
    assert(parsed_rt.carbon2.enabled == cfg.carbon2.enabled);
    assert(std::abs(parsed_rt.carbon2.boundary_conc - cfg.carbon2.boundary_conc) < 1e-12);
    assert(parsed_rt.carbon2.initial_conc.has_value());
    assert(std::abs(*parsed_rt.carbon2.initial_conc - *cfg.carbon2.initial_conc) < 1e-12);
    assert(std::abs(parsed_rt.carbon2.Km - cfg.carbon2.Km) < 1e-12);
    assert(std::abs(parsed_rt.carbon2.diffusivity - cfg.carbon2.diffusivity) < 1e-20);
    assert(parsed_rt.carbon2.epithelial_boundary == "robin");
    assert(std::abs(parsed_rt.initial_strains[0].can_utilize_carbon2 - 0.0) < 1e-12);
    assert(std::abs(parsed_rt.initial_strains[1].can_utilize_carbon2 - 1.0) < 1e-12);
    assert(std::abs(parsed_rt.initial_strains[2].can_utilize_carbon2 - 0.35) < 1e-12);
  }

  // Nested "carbon2": {...} object + default initial_conc -> boundary_conc
  {
    ScopedConfigFile f("nested", R"({
      "carbon2": {
        "enabled": true,
        "boundary_conc": 3.5,
        "Km": 0.008,
        "diffusivity": 6.0e-10,
        "epithelial_boundary": "flux",
        "epithelial_flux": 1.0e-7
      }
    })");
    const SimulationConfig cfg = InputParser::parse(f.path.string());
    assert(cfg.carbon2.enabled);
    assert(!cfg.carbon2.initial_conc.has_value());
    bool found_c2 = false;
    for (const auto& spec : cfg.chemicals) {
      if (spec.name == species::CARBON2) {
        found_c2 = true;
        assert(std::abs(spec.initial_conc - 3.5) < 1e-12);
        assert(std::abs(spec.boundary_conc - 3.5) < 1e-12);
        assert(spec.epithelial_boundary_mode == EpithelialBoundaryMode::Flux);
      }
    }
    assert(found_c2);
  }

  // Validation error cases
  assert_throws_config_error("bad_km_zero", R"({"carbon2.Km": 0.0})");
  assert_throws_config_error("bad_km_neg", R"({"carbon2.Km": -1.0e-3})");
  assert_throws_config_error("bad_bc_neg", R"({"carbon2.boundary_conc": -0.1})");
  assert_throws_config_error("bad_init_neg", R"({"carbon2.initial_conc": -0.1})");
  assert_throws_config_error("bad_diff_neg", R"({"carbon2.diffusivity": -1.0e-10})");
  assert_throws_config_error("bad_eb", R"({"carbon2.epithelial_boundary": "invalid"})");
  assert_throws_config_error("bad_robin_zero_k", R"({
    "carbon2.enabled": true,
    "carbon2.epithelial_boundary": "robin",
    "carbon2.epithelial_transfer_coeff": 0.0
  })");
  assert_throws_config_error("bad_u2_high", R"({
    "initial_strains": [{"type": 1, "count": 1, "mu_max": 5.0e-4, "can_utilize_carbon2": 1.5}]
  })");
  assert_throws_config_error("bad_u2_neg", R"({
    "initial_strains": [{"type": 1, "count": 1, "mu_max": 5.0e-4, "can_utilize_carbon2": -0.1}]
  })");

  std::cout << "  test_parser_defaults_and_validation: PASSED\n";
}

void test_default_off_bit_for_bit_parity() {
  // Bulk chemostat parity when carbon2.enabled == false (even if strain has u2=1)
  auto run_bulk = [](Real u2_val, Real c2_feed) {
    SimulationConfig cfg = make_chemostat_base(5.0, 0.05, false, c2_feed, c2_feed, 0.40 / 3600.0);
    SimulationConfig::InitialStrain s;
    s.type = 1;
    s.count = 40;
    s.mu_max = 5.5e-4;
    s.can_utilize_carbon2 = u2_val;
    cfg.initial_strains = {s};
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    assert(sim.chemical_field().find(species::CARBON2) < 0);
    for (int step = 0; step < 20; ++step) {
      sim.step(60.0);
    }
    const Int ic = sim.chemical_field().find(species::CARBON);
    Real total_biomass = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
        total_biomass += a.biomass;
      }
    }
    return std::tuple{sim.agents().size(), total_biomass,
                      sim.chemical_field().conc(ic, 0)};
  };

  const auto [n_a, m_a, c_a] = run_bulk(0.0, 0.0);
  const auto [n_b, m_b, c_b] = run_bulk(1.0, 5.0);
  assert(n_a == n_b);
  assert(m_a == m_b);
  assert(c_a == c_b);

  // Spatial 3D PDE parity when carbon2.enabled == false
  auto run_spatial = [](Real u2_val, Real c2_conc) {
    SimulationConfig cfg = make_spatial_base(0.05, false, c2_conc, "delivery");
    SimulationConfig::InitialStrain s;
    s.type = 1;
    s.count = 20;
    s.mu_max = 5.5e-4;
    s.can_utilize_carbon2 = u2_val;
    cfg.initial_strains = {s};
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    assert(sim.chemical_field().find(species::CARBON2) < 0);
    for (int step = 0; step < 10; ++step) {
      sim.step(30.0);
    }
    const Int ic = sim.chemical_field().find(species::CARBON);
    Real total_biomass = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
        total_biomass += a.biomass;
      }
    }
    return std::tuple{sim.agents().size(), total_biomass,
                      sim.chemical_field().conc(ic, 0)};
  };

  const auto [sn_a, sm_a, sc_a] = run_spatial(0.0, 0.0);
  const auto [sn_b, sm_b, sc_b] = run_spatial(1.0, 5.0);
  assert(sn_a == sn_b);
  assert(sm_a == sm_b);
  assert(sc_a == sc_b);

  std::cout << "  test_default_off_bit_for_bit_parity: PASSED\n";
}

void test_inheritance_on_division_and_immigration_pulse() {
  SimulationConfig cfg = make_chemostat_base(
      5.0, 5.0, true, 5.0, 5.0, 0.0);
  SimulationConfig::InitialStrain resident;
  resident.type = 1;
  resident.count = 10;
  resident.mu_max = 5.5e-4;
  resident.can_utilize_carbon2 = 0.0;

  SimulationConfig::InitialStrain invader;
  invader.type = 2;
  invader.count = 0;  // injected strictly via immigration pulse
  invader.mu_max = 5.5e-4;
  invader.can_utilize_carbon2 = 0.85;

  cfg.initial_strains = {resident, invader};
  cfg.immigration.enabled = true;
  cfg.immigration.schedule = "pulse";
  cfg.immigration.step = 1;
  cfg.immigration.placement = "z_slab";
  cfg.immigration.count = 6;
  cfg.immigration.strain_index = 1;
  cfg.immigration.z_min = 20.0e-6;
  cfg.immigration.z_max = 80.0e-6;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 10);

  // Run enough steps for pulse injection (at t=60s) AND multiple cell divisions
  // (doubling time ~1260s -> 3600s yields >= 2 doublings).
  for (int step = 0; step < 60; ++step) {
    sim.step(60.0);
  }

  Int res_count = 0;
  Int inv_count = 0;
  Int inv_daughters = 0;
  for (const Agent& a : sim.agents()) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.identity.type == 1) {
      ++res_count;
      assert(a.can_utilize_carbon2 == 0.0);
    } else if (a.identity.type == 2) {
      ++inv_count;
      assert(std::abs(a.can_utilize_carbon2 - 0.85) < 1e-15);
      if (a.genome.generation > 0) ++inv_daughters;
    }
  }
  assert(res_count > 10);
  assert(inv_count > 6);
  assert(inv_daughters > 0);

  std::cout << "  test_inheritance_on_division_and_immigration_pulse: PASSED"
            << " (res=" << res_count << ", inv=" << inv_count
            << ", inv_daughters=" << inv_daughters << ")\n";
}

void test_two_substrate_mass_conservation(Real dilution_rate_per_s,
                                          const char* label) {
  // Exact discrete mass balance across mixed population (u2=0, 0.5, 1.0)
  // including saturated (f1 + f2 > 1) and unsaturated regimes.
  SimulationConfig cfg = make_chemostat_base(
      2.0, 0.25, true, 1.5, 0.30, dilution_rate_per_s);
  cfg.fixes.metabolism.division_threshold = 1.0e9;  // no division noise on dM check
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;

  SimulationConfig::InitialStrain s1;
  s1.type = 1;
  s1.count = 80;
  s1.mu_max = 5.5e-4;
  s1.can_utilize_carbon2 = 0.0;

  SimulationConfig::InitialStrain s2;
  s2.type = 2;
  s2.count = 40;
  s2.mu_max = 5.5e-4;
  s2.can_utilize_carbon2 = 1.0;

  SimulationConfig::InitialStrain s3;
  s3.type = 3;
  s3.count = 30;
  s3.mu_max = 4.0e-4;
  s3.can_utilize_carbon2 = 0.5;

  cfg.initial_strains = {s1, s2, s3};
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const auto& chem = sim.chemical_field();
  const Int ic1 = chem.find(species::CARBON);
  const Int ic2 = chem.find(species::CARBON2);
  assert(ic1 >= 0 && ic2 >= 0);

  const Real V = sim.domain().cell_volume()
      * static_cast<Real>(sim.domain().ncells());
  const Real Y_C = cfg.fixes.metabolism.yield_carbon;

  auto total_biomass = [&]() {
    Real m = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD && !a.flags.is_ghost) m += a.biomass;
    }
    return m;
  };

  Real max_residual = 0.0;
  Real cum_u1 = 0.0;
  Real cum_u2 = 0.0;
  int exact_biomass_steps = 0;
  for (int step = 0; step < 25; ++step) {
    const Real c1_before = chem.conc(ic1, 0);
    const Real c2_before = chem.conc(ic2, 0);
    const Real m_before = total_biomass();
    const Int n_before = sim.agents().size();

    sim.step(60.0);

    const Real c1_after = chem.conc(ic1, 0);
    const Real c2_after = chem.conc(ic2, 0);
    const Real m_after = total_biomass();
    const Int n_after = sim.agents().size();
    const auto& flux = chem.flux_accounting();

    assert(c1_after >= 0.0);
    assert(c2_after >= 0.0);
    assert(flux.reaction_clip_for_step(ic1) == 0.0);
    assert(flux.reaction_clip_for_step(ic2) == 0.0);

    // Exact per-substrate conservation:
    // dC - boundary_in_mol / V + agent_uptake_mol / V == 0
    const Real b1_mol = flux.boundary_last_step[static_cast<size_t>(ic1)];
    const Real b2_mol = flux.boundary_last_step[static_cast<size_t>(ic2)];
    const Real u1_mol = flux.agent_uptake_for_step(ic1);
    const Real u2_mol = flux.agent_uptake_for_step(ic2);
    cum_u1 += u1_mol;
    cum_u2 += u2_mol;

    const Real res1 = std::abs((c1_after - c1_before) - b1_mol / V + u1_mol / V);
    const Real res2 = std::abs((c2_after - c2_before) - b2_mol / V + u2_mol / V);
    max_residual = std::max({max_residual, res1, res2});

    // When no cell was removed by dilution washout in this step (all steps
    // when D=0, and all non-washout steps when D>0), total biomass gain
    // closes exact stoichiometry against combined carbon uptake:
    // dC1 + dC2 - (b1 + b2)/V + Y_C * dM / V == 0
    if (n_after == n_before) {
      const Real dM = m_after - m_before;
      const Real res_tot = std::abs(
          (c1_after - c1_before) + (c2_after - c2_before)
          - (b1_mol + b2_mol) / V + Y_C * dM / V);
      max_residual = std::max(max_residual, res_tot);
      ++exact_biomass_steps;
    }
  }

  assert(cum_u1 > 0.0);
  assert(cum_u2 > 0.0);
  if (dilution_rate_per_s == 0.0) {
    assert(exact_biomass_steps == 25);
  } else {
    assert(exact_biomass_steps >= 5);
  }
  assert(max_residual < 1.0e-11);

  std::cout << "  test_two_substrate_mass_conservation (" << label
            << "): PASSED (max_residual=" << max_residual
            << ", cum_u1=" << cum_u1 << ", cum_u2=" << cum_u2 << ")\n";
}

void test_private_niche_selectivity_chemostat() {
  // Part 1: Resident-only (u2=0) leaves carbon2 strictly untouched.
  {
    SimulationConfig cfg = make_chemostat_base(
        0.01, 0.005, true, 5.0, 5.0, 0.40 / 3600.0);
    SimulationConfig::InitialStrain res;
    res.type = 1;
    res.count = 100;
    res.mu_max = 5.5e-4;
    res.can_utilize_carbon2 = 0.0;
    cfg.initial_strains = {res};
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    const Int ic2 = sim.chemical_field().find(species::CARBON2);
    assert(ic2 >= 0);
    for (int step = 0; step < 20; ++step) {
      sim.step(60.0);
      assert(sim.chemical_field().flux_accounting().agent_uptake_for_step(ic2) == 0.0);
    }
    assert(std::abs(sim.chemical_field().conc(ic2, 0) - 5.0) < 1.0e-12);
  }

  // Part 2: Depleted C1 + abundant C2 -> invader (u2=1) vastly outgrows
  // resident (u2=0) and consumes C2.
  {
    SimulationConfig cfg = make_chemostat_base(
        1.0e-4, 1.0e-4, true, 5.0, 5.0, 0.0);
    cfg.fixes.metabolism.division_threshold = 1.0e9;

    SimulationConfig::InitialStrain res;
    res.type = 1;
    res.count = 50;
    res.mu_max = 5.5e-4;
    res.can_utilize_carbon2 = 0.0;

    SimulationConfig::InitialStrain inv;
    inv.type = 2;
    inv.count = 50;
    inv.mu_max = 5.5e-4;
    inv.can_utilize_carbon2 = 1.0;

    cfg.initial_strains = {res, inv};
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    const Int ic2 = sim.chemical_field().find(species::CARBON2);
    Real m_res_0 = 0.0, m_inv_0 = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.identity.type == 1) m_res_0 += a.biomass;
      if (a.identity.type == 2) m_inv_0 += a.biomass;
    }

    for (int step = 0; step < 30; ++step) {
      sim.step(60.0);
    }

    Real m_res_1 = 0.0, m_inv_1 = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.identity.type == 1) m_res_1 += a.biomass;
      if (a.identity.type == 2) m_inv_1 += a.biomass;
    }
    const Real res_ratio = m_res_1 / m_res_0;
    const Real inv_ratio = m_inv_1 / m_inv_0;
    const Real c2_final = sim.chemical_field().conc(ic2, 0);
    assert(inv_ratio > 2.0 * res_ratio);
    assert(c2_final < 5.0);
    assert(sim.chemical_field().flux_accounting().reaction_clip_for_step(ic2) == 0.0);

    std::cout << "  test_private_niche_selectivity_chemostat: PASSED"
              << " (res_ratio=" << res_ratio << ", inv_ratio=" << inv_ratio
              << ", c2_final=" << c2_final << ")\n";
  }
}

void test_spatial_3d_pde_selectivity_and_stoichiometry(
    const std::string& uptake_limit) {
  const Real c1_init = (uptake_limit == "delivery") ? 1.0e-4 : 5.0e-4;
  const Real dt_step = (uptake_limit == "delivery") ? 30.0 : 10.0;
  const int n_steps = (uptake_limit == "delivery") ? 20 : 60;
  SimulationConfig cfg = make_spatial_base(c1_init, true, 5.0, uptake_limit);
  cfg.fixes.metabolism.division_threshold = 1.0e9;

  SimulationConfig::InitialStrain res;
  res.type = 1;
  res.count = 20;
  res.mu_max = 5.5e-4;
  res.can_utilize_carbon2 = 0.0;

  SimulationConfig::InitialStrain inv;
  inv.type = 2;
  inv.count = 20;
  inv.mu_max = 5.5e-4;
  inv.can_utilize_carbon2 = 1.0;

  cfg.initial_strains = {res, inv};
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const auto& chem = sim.chemical_field();
  const Int ic1 = chem.find(species::CARBON);
  const Int ic2 = chem.find(species::CARBON2);
  assert(ic1 >= 0 && ic2 >= 0);
  assert(!chem.spec(ic2).bulk_chemostat_mode);
  assert(chem.spec(ic2).diffuses());

  Real m_res_0 = 0.0, m_inv_0 = 0.0;
  for (const Agent& a : sim.agents()) {
    if (a.identity.type == 1) m_res_0 += a.biomass;
    if (a.identity.type == 2) m_inv_0 += a.biomass;
  }

  Real cum_u1 = 0.0;
  Real cum_u2 = 0.0;
  for (int step = 0; step < n_steps; ++step) {
    sim.step(dt_step);
    assert(chem.flux_accounting().reaction_clip_for_step(ic1) == 0.0);
    assert(chem.flux_accounting().reaction_clip_for_step(ic2) == 0.0);
    cum_u1 += chem.flux_accounting().agent_uptake_for_step(ic1);
    cum_u2 += chem.flux_accounting().agent_uptake_for_step(ic2);
  }

  Real m_res_1 = 0.0, m_inv_1 = 0.0;
  for (const Agent& a : sim.agents()) {
    if (a.identity.type == 1) m_res_1 += a.biomass;
    if (a.identity.type == 2) m_inv_1 += a.biomass;
  }

  const Real res_ratio = m_res_1 / m_res_0;
  const Real inv_ratio = m_inv_1 / m_inv_0;
  const Real dM_tot = (m_res_1 - m_res_0) + (m_inv_1 - m_inv_0);
  const Real expected_carbon_mol = cfg.fixes.metabolism.yield_carbon * dM_tot;
  const Real actual_carbon_mol = cum_u1 + cum_u2;
  const Real rel_stoich_err =
      std::abs(actual_carbon_mol - expected_carbon_mol)
      / std::max(expected_carbon_mol, 1.0e-30);

  assert(inv_ratio > 1.3 * res_ratio);
  const Real min_u2_u1_ratio = (uptake_limit == "delivery") ? 10.0 : 4.0;
  assert(cum_u2 > min_u2_u1_ratio * cum_u1);
  assert(rel_stoich_err < 1.0e-10);

  std::cout << "  test_spatial_3d_pde_selectivity_and_stoichiometry ("
            << uptake_limit << "): PASSED (res_ratio=" << res_ratio
            << ", inv_ratio=" << inv_ratio
            << ", rel_stoich_err=" << rel_stoich_err << ")\n";
}


#ifdef GUTIBM_HDF5
void test_hdf5_checkpoint_round_trip() {
  struct ScopedH5File {
    std::filesystem::path path;
    explicit ScopedH5File(const std::string& name)
        : path(std::filesystem::current_path() / name) {
      std::error_code ec;
      std::filesystem::remove(path, ec);
    }
    ~ScopedH5File() {
      std::error_code ec;
      std::filesystem::remove(path, ec);
    }
    ScopedH5File(const ScopedH5File&) = delete;
    ScopedH5File& operator=(const ScopedH5File&) = delete;
  };

  ScopedH5File h5("gutibm_test_secondary_carbon_ckpt.h5");
  SimulationConfig cfg = make_chemostat_base(5.0, 5.0e-3, true, 5.0, 5.0,
                                             0.40 / 3600.0);
  cfg.species_subset = "full";
  cfg.hdf5.enabled = false;
  cfg.time.total_time = 120.0;
  cfg.time.bio_dt = 60.0;

  SimulationConfig::InitialStrain res;
  res.type = 1;
  res.count = 15;
  res.mu_max = 5.0e-4;
  res.can_utilize_carbon2 = 0.0;

  SimulationConfig::InitialStrain inv;
  inv.type = 2;
  inv.count = 10;
  inv.mu_max = 5.0e-4;
  inv.can_utilize_carbon2 = 0.75;

  cfg.initial_strains = {res, inv};
  InputParser::finalize_config(cfg);

  Real c2_before = 0.0;
  {
    Simulation sim_write;
    sim_write.init(cfg);
    sim_write.step(60.0);
    sim_write.step(60.0);
    const Int ic2 = sim_write.chemical_field().find(species::CARBON2);
    assert(ic2 >= 0);
    c2_before = sim_write.chemical_field().conc(ic2, 0);
    assert(c2_before > 0.0 && c2_before < 5.0);
    assert(HDF5Writer::write_closed_restart(
        sim_write, h5.path.string(), sim_write.step_count(),
        sim_write.time(), cfg.time.bio_dt));
  }

  Simulation sim_read;
  sim_read.init_from_checkpoint(cfg, h5.path.string());

  int n_res = 0, n_inv = 0;
  for (const Agent& a : sim_read.agents()) {
    if (a.identity.type == 1) {
      assert(std::abs(a.can_utilize_carbon2 - 0.0) < 1e-12);
      ++n_res;
    } else if (a.identity.type == 2) {
      assert(std::abs(a.can_utilize_carbon2 - 0.75) < 1e-12);
      ++n_inv;
    }
  }
  assert(n_res > 0 && n_inv > 0);
  const Int ic2 = sim_read.chemical_field().find(species::CARBON2);
  assert(ic2 >= 0);
  assert(std::abs(sim_read.chemical_field().conc(ic2, 0) - c2_before) < 1e-12);
  std::cout << "  test_hdf5_checkpoint_round_trip: PASSED (n_res=" << n_res
            << ", n_inv=" << n_inv << ", c2=" << c2_before << ")\n";
}
#endif

}  // namespace

int main() {
  std::cout << "=== Track D / PR-D3 Secondary Private Carbon Tests ===\n";
  test_parser_defaults_and_validation();
  test_default_off_bit_for_bit_parity();
  test_inheritance_on_division_and_immigration_pulse();
  test_two_substrate_mass_conservation(0.40 / 3600.0, "chemostat D=0.40/h");
  test_two_substrate_mass_conservation(0.0, "closed batch D=0");
  test_private_niche_selectivity_chemostat();
  test_spatial_3d_pde_selectivity_and_stoichiometry("delivery");
  test_spatial_3d_pde_selectivity_and_stoichiometry("sherwood");
#ifdef GUTIBM_HDF5
  test_hdf5_checkpoint_round_trip();
#endif
  std::cout << "All secondary private carbon tests passed.\n";
  return 0;
}
