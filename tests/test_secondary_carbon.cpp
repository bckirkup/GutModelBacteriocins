/* -----------------------------------------------------------------------
   GutIBM – Unit tests for Track D / PR-D3:
     Opt-in secondary private carbon substrate (carbon2) with per-strain
     utilization capability (initial_strains[].can_utilize_carbon2),
     sharing locked metabolism.yield_carbon in both bulk chemostat mode
     and 3D spatial PDE mode, with 100% backward compatibility when off.
   ----------------------------------------------------------------------- */

#include "config_json.h"
#include "config_test_helpers.h"
#include "error.h"
#include "fix_metabolism.h"
#include "hdf5_writer.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace gutibm;
using gutibm::test::ScopedConfigFile;

namespace {

struct Carbon2BaseOptions {
  Real c1_feed = 5.0;
  Real c1_init = 5.0;
  bool c2_enabled = false;
  Real c2_feed = 0.0;
  Real c2_init = 0.0;
  bool bulk_chemostat = true;
  Real dilution_rate_per_s = 0.0;
  std::string_view uptake_limit = "delivery";
};

SimulationConfig make_carbon2_base(const Carbon2BaseOptions& opt) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;  // 4x4x4 = 64 cells, V = 1e-12 m^3
  cfg.species_subset = "carbon_only";
  cfg.carbon_boundary_conc = opt.c1_feed;
  cfg.carbon_initial_conc = opt.c1_init;
  cfg.carbon_bulk_chemostat_mode = opt.bulk_chemostat;
  cfg.culture_dilution_rate = opt.dilution_rate_per_s;
  for (auto& spec : cfg.chemicals) {
    if (spec.name == species::CARBON) {
      spec.z_gradient_enabled = false;
      spec.boundary_conc = opt.c1_feed;
      spec.initial_conc = opt.c1_init;
      spec.bulk_chemostat_mode = opt.bulk_chemostat;
    }
  }
  cfg.carbon2.enabled = opt.c2_enabled;
  cfg.carbon2.boundary_conc = opt.c2_feed;
  cfg.carbon2.initial_conc = opt.c2_init;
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
  cfg.fixes.metabolism.uptake_limit = std::string(opt.uptake_limit);
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.closure.enforce_reaction_clip = true;
  cfg.closure.reaction_clip_tolerance_fraction = 0.0;
  cfg.closure.enforce_delivery_realization = opt.bulk_chemostat;
  cfg.dysbiosis_threshold = 0.0;
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {"metabolism"};
  cfg.initial_population.placement = "z_slab";
  cfg.initial_population.z_min = opt.bulk_chemostat ? 5.0e-6 : 40.0e-6;
  cfg.initial_population.z_max = opt.bulk_chemostat ? 95.0e-6 : 60.0e-6;
  cfg.initial_population.async_cell_cycle = false;
  cfg.time.bio_dt = opt.bulk_chemostat ? 60.0 : 30.0;
  cfg.time.total_time = opt.bulk_chemostat ? 3600.0 : 600.0;
  cfg.time.output_interval = cfg.time.total_time;
  cfg.seed = opt.bulk_chemostat ? 20260403 : 20260404;
  return cfg;
}

SimulationConfig::InitialStrain make_strain(
    Int type, Int count, Real mu_max, Real u2) {
  SimulationConfig::InitialStrain s;
  s.type = type;
  s.count = count;
  s.mu_max = mu_max;
  s.can_utilize_carbon2 = u2;
  return s;
}

Real live_owned_biomass(const Simulation& sim) {
  Real total = 0.0;
  for (const Agent& a : sim.agents()) {
    if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
      total += a.biomass;
    }
  }
  return total;
}

std::pair<Real, Real> strain_biomass_pair(const Simulation& sim) {
  Real m_res = 0.0;
  Real m_inv = 0.0;
  for (const Agent& a : sim.agents()) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.identity.type == 1) m_res += a.biomass;
    if (a.identity.type == 2) m_inv += a.biomass;
  }
  return {m_res, m_inv};
}

std::tuple<Int, Real, Real> run_default_off_case(
    SimulationConfig cfg, Int strain_count, Real u2_val,
    int n_steps, Real dt_step) {
  cfg.initial_strains = {make_strain(1, strain_count, 5.5e-4, u2_val)};
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  assert(sim.chemical_field().find(species::CARBON2) < 0);
  for (int step = 0; step < n_steps; ++step) {
    sim.step(dt_step);
  }
  const Int ic = sim.chemical_field().find(species::CARBON);
  return {sim.agents().size(), live_owned_biomass(sim),
          sim.chemical_field().conc(ic, 0)};
}

void assert_throws_config_error(std::string_view tag, const std::string& json) {
  ScopedConfigFile f("gutibm_test_secondary_carbon_" + std::string(tag) + ".json",
                     json);
  bool threw = false;
  try {
    (void)InputParser::parse(f.path());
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
    ScopedConfigFile f("gutibm_test_secondary_carbon_flat.json", R"({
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
    const SimulationConfig cfg = InputParser::parse(f.path());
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

    const auto unexec = unexecuted_mechanism_params(cfg);
    assert(std::ranges::find(unexec, "carbon2.enabled") != unexec.end());

    const std::string serialized = ConfigJson::serialize_document(cfg);
    ScopedConfigFile rt("gutibm_test_secondary_carbon_roundtrip.json",
                        serialized);
    const SimulationConfig parsed_rt = InputParser::parse(rt.path());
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
    ScopedConfigFile f("gutibm_test_secondary_carbon_nested.json", R"({
      "carbon2": {
        "enabled": true,
        "boundary_conc": 3.5,
        "Km": 0.008,
        "diffusivity": 6.0e-10,
        "epithelial_boundary": "flux",
        "epithelial_flux": 1.0e-7
      }
    })");
    const SimulationConfig cfg = InputParser::parse(f.path());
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
  assert_throws_config_error("bad_diff_zero_spatial", R"({
    "carbon2.enabled": true,
    "carbon2.diffusivity": 0.0
  })");
  {
    ScopedConfigFile f("gutibm_test_secondary_carbon_zero_diff_bulk.json", R"({
      "carbon_bulk_chemostat_mode": true,
      "carbon_z_gradient": false,
      "carbon2.enabled": true,
      "carbon2.diffusivity": 0.0
    })");
    const SimulationConfig cfg = InputParser::parse(f.path());
    assert(cfg.carbon2.enabled);
    assert(cfg.carbon2.diffusivity == 0.0);
  }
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
  const auto bulk_a = run_default_off_case(
      make_carbon2_base({.c1_feed = 5.0, .c1_init = 0.05, .c2_enabled = false,
                         .c2_feed = 0.0, .c2_init = 0.0, .bulk_chemostat = true,
                         .dilution_rate_per_s = 0.40 / 3600.0}),
      40, 0.0, 20, 60.0);
  const auto bulk_b = run_default_off_case(
      make_carbon2_base({.c1_feed = 5.0, .c1_init = 0.05, .c2_enabled = false,
                         .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = true,
                         .dilution_rate_per_s = 0.40 / 3600.0}),
      40, 1.0, 20, 60.0);
  assert(bulk_a == bulk_b);

  const auto spatial_a = run_default_off_case(
      make_carbon2_base({.c1_feed = 0.05, .c1_init = 0.05, .c2_enabled = false,
                         .c2_feed = 0.0, .c2_init = 0.0, .bulk_chemostat = false}),
      20, 0.0, 10, 30.0);
  const auto spatial_b = run_default_off_case(
      make_carbon2_base({.c1_feed = 0.05, .c1_init = 0.05, .c2_enabled = false,
                         .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = false}),
      20, 1.0, 10, 30.0);
  assert(spatial_a == spatial_b);

  std::cout << "  test_default_off_bit_for_bit_parity: PASSED\n";
}

void test_inheritance_on_division_and_immigration_pulse() {
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = 5.0, .c1_init = 5.0, .c2_enabled = true,
       .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = true});
  cfg.initial_strains = {
      make_strain(1, 10, 5.5e-4, 0.0),
      make_strain(2, 0, 5.5e-4, 0.85),  // injected strictly via immigration pulse
  };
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
                                          std::string_view label) {
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = 2.0, .c1_init = 0.25, .c2_enabled = true,
       .c2_feed = 1.5, .c2_init = 0.30, .bulk_chemostat = true,
       .dilution_rate_per_s = dilution_rate_per_s});
  cfg.fixes.metabolism.division_threshold = 1.0e9;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.initial_strains = {
      make_strain(1, 80, 5.5e-4, 0.0),
      make_strain(2, 40, 5.5e-4, 1.0),
      make_strain(3, 30, 4.0e-4, 0.5),
  };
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

  Real max_residual = 0.0;
  Real cum_u1 = 0.0;
  Real cum_u2 = 0.0;
  int exact_biomass_steps = 0;
  for (int step = 0; step < 25; ++step) {
    const Real c1_before = chem.conc(ic1, 0);
    const Real c2_before = chem.conc(ic2, 0);
    const Real m_before = live_owned_biomass(sim);
    const Int n_before = sim.agents().size();

    sim.step(60.0);

    const Real c1_after = chem.conc(ic1, 0);
    const Real c2_after = chem.conc(ic2, 0);
    const Real m_after = live_owned_biomass(sim);
    const Int n_after = sim.agents().size();
    const auto& flux = chem.flux_accounting();

    assert(c1_after >= 0.0);
    assert(c2_after >= 0.0);
    assert(flux.reaction_clip_for_step(ic1) == 0.0);
    assert(flux.reaction_clip_for_step(ic2) == 0.0);

    const Real b1_mol = flux.boundary_last_step[static_cast<size_t>(ic1)];
    const Real b2_mol = flux.boundary_last_step[static_cast<size_t>(ic2)];
    const Real u1_mol = flux.agent_uptake_for_step(ic1);
    const Real u2_mol = flux.agent_uptake_for_step(ic2);
    cum_u1 += u1_mol;
    cum_u2 += u2_mol;

    const Real res1 = std::abs((c1_after - c1_before) - b1_mol / V + u1_mol / V);
    const Real res2 = std::abs((c2_after - c2_before) - b2_mol / V + u2_mol / V);
    max_residual = std::max({max_residual, res1, res2});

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
  assert(dilution_rate_per_s == 0.0 ? exact_biomass_steps == 25
                                    : exact_biomass_steps >= 5);
  assert(max_residual < 1.0e-11);

  std::cout << "  test_two_substrate_mass_conservation (" << label
            << "): PASSED (max_residual=" << max_residual
            << ", cum_u1=" << cum_u1 << ", cum_u2=" << cum_u2 << ")\n";
}

void test_private_niche_selectivity_chemostat() {
  // Part 1: Resident-only (u2=0) leaves carbon2 strictly untouched.
  {
    SimulationConfig cfg = make_carbon2_base(
        {.c1_feed = 0.01, .c1_init = 0.005, .c2_enabled = true,
         .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = true,
         .dilution_rate_per_s = 0.40 / 3600.0});
    cfg.initial_strains = {make_strain(1, 100, 5.5e-4, 0.0)};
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
    SimulationConfig cfg = make_carbon2_base(
        {.c1_feed = 1.0e-4, .c1_init = 1.0e-4, .c2_enabled = true,
         .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = true});
    cfg.fixes.metabolism.division_threshold = 1.0e9;
    cfg.initial_strains = {
        make_strain(1, 50, 5.5e-4, 0.0),
        make_strain(2, 50, 5.5e-4, 1.0),
    };
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    const Int ic2 = sim.chemical_field().find(species::CARBON2);
    const auto [m_res_0, m_inv_0] = strain_biomass_pair(sim);

    for (int step = 0; step < 30; ++step) {
      sim.step(60.0);
    }

    const auto [m_res_1, m_inv_1] = strain_biomass_pair(sim);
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
    std::string_view uptake_limit) {
  const Real c1_init = (uptake_limit == "delivery") ? 1.0e-4 : 5.0e-4;
  const Real dt_step = (uptake_limit == "delivery") ? 30.0 : 10.0;
  const int n_steps = (uptake_limit == "delivery") ? 20 : 60;
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = c1_init, .c1_init = c1_init, .c2_enabled = true,
       .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = false,
       .uptake_limit = uptake_limit});
  cfg.fixes.metabolism.division_threshold = 1.0e9;
  cfg.initial_strains = {
      make_strain(1, 20, 5.5e-4, 0.0),
      make_strain(2, 20, 5.5e-4, 1.0),
  };
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const auto& chem = sim.chemical_field();
  const Int ic1 = chem.find(species::CARBON);
  const Int ic2 = chem.find(species::CARBON2);
  assert(ic1 >= 0 && ic2 >= 0);
  assert(!chem.spec(ic2).bulk_chemostat_mode);
  assert(chem.spec(ic2).diffuses());

  const auto [m_res_0, m_inv_0] = strain_biomass_pair(sim);

  Real cum_u1 = 0.0;
  Real cum_u2 = 0.0;
  for (int step = 0; step < n_steps; ++step) {
    sim.step(dt_step);
    assert(chem.flux_accounting().reaction_clip_for_step(ic1) == 0.0);
    assert(chem.flux_accounting().reaction_clip_for_step(ic2) == 0.0);
    cum_u1 += chem.flux_accounting().agent_uptake_for_step(ic1);
    cum_u2 += chem.flux_accounting().agent_uptake_for_step(ic2);
  }

  const auto [m_res_1, m_inv_1] = strain_biomass_pair(sim);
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


void test_newborn_does_not_claim_neighbor_delivery() {
  constexpr Real dt = 30.0;
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = 5.0, .c1_init = 5.0, .c2_enabled = true,
       .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = false,
       .uptake_limit = "delivery"});
  cfg.domain.hi = {20.0e-6, 20.0e-6, 20.0e-6};
  cfg.domain.grid_dx = 5.0e-6;
  cfg.initial_population.z_min = 5.0e-6;
  cfg.initial_population.z_max = 15.0e-6;
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.initial_strains = {make_strain(2, 2, 5.5e-4, 1.0)};
  cfg.time.bio_dt = dt;
  cfg.time.total_time = dt;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 2);
  const Real initial_mass =
      sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
  Agent& parent = sim.agents()[0];
  Agent& neighbor = sim.agents()[1];
  parent.x = {7.5e-6, 7.5e-6, 7.5e-6};
  neighbor.x = {12.5e-6, 7.5e-6, 7.5e-6};
  parent.biomass = 2.1 * initial_mass;
  neighbor.biomass = 0.9 * initial_mass;
  const int64_t neighbor_tag = neighbor.identity.tag;
  for (Agent& agent : sim.agents()) {
    Int ix = 0;
    Int iy = 0;
    Int iz = 0;
    sim.domain().pos_to_grid(agent.x, ix, iy, iz);
    agent.grid_cell = sim.domain().cell_index(ix, iy, iz);
  }

  FixMetabolism fix(sim, sim.config().fixes.metabolism);
  fix.compute(dt);
  assert(sim.agents().size() == 3);

  Agent* daughter = nullptr;
  for (Agent& agent : sim.agents()) {
    if (agent.genome.generation == 1) daughter = &agent;
  }
  assert(daughter != nullptr);
  assert(daughter->pending_growth_carbon == 0.0);
  assert(daughter->pending_maintenance_carbon == 0.0);
  assert(daughter->pending_carbon_funding == 0.0);
  assert(daughter->pending_growth_carbon2 == 0.0);
  assert(daughter->pending_carbon2_funding == 0.0);
  assert(daughter->pending_biomass == 0.0);
  assert(daughter->mu_realized == 0.0);

  const Agent* neighbor_after = nullptr;
  for (const Agent& agent : sim.agents()) {
    if (agent.identity.tag == neighbor_tag) neighbor_after = &agent;
  }
  assert(neighbor_after != nullptr);
  const Real neighbor_requested = neighbor_after->pending_carbon2_funding;
  const Real neighbor_primary_requested = neighbor_after->pending_carbon_funding;
  assert(neighbor_requested > 0.0);
  assert(neighbor_primary_requested > 0.0);
  daughter->x = neighbor_after->x;
  daughter->grid_cell = neighbor_after->grid_cell;

  sim.chemical_field().apply_diffusion(sim.domain(), dt);
  fix.post_chemistry(dt);

  assert(daughter->pending_carbon_funding == 0.0);
  assert(daughter->pending_carbon2_funding == 0.0);
  assert(neighbor_after->pending_carbon_funding
         > 0.95 * neighbor_primary_requested);
  assert(neighbor_after->pending_carbon2_funding
         > 0.95 * neighbor_requested);
  std::cout << "  test_newborn_does_not_claim_neighbor_delivery: PASSED"
            << " (neighbor_fraction="
            << neighbor_after->pending_carbon2_funding / neighbor_requested << ")\n";
}

void test_carbon2_delivery_zero_realization_trips_closure_guard() {
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = 5.0, .c1_init = 5.0, .c2_enabled = true,
       .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = false,
       .uptake_limit = "delivery"});
  cfg.fixes.metabolism.division_threshold = 1.0e9;
  cfg.initial_strains = {make_strain(2, 8, 5.5e-4, 1.0)};
  cfg.closure.enforce_delivery_realization = true;
  cfg.closure.zero_realization_grace_steps = 1;
  cfg.time.total_time = 300.0;
  // Positive but denormal diffusivity underflows the delivery ceiling to
  // exactly zero. Primary carbon remains funded, so only the independent
  // carbon2 counter can trip the closure guard.
  cfg.carbon2.diffusivity = std::numeric_limits<Real>::denorm_min();
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const int status = sim.run();
  assert(status == 1);
  assert(sim.termination_cause() == TerminationCause::ClosureViolation);
  assert(sim.step_count() == 2);
  assert(sim.termination_detail().find("species=carbon2")
         != std::string::npos);
  std::cout << "  test_carbon2_delivery_zero_realization_trips_closure_guard: PASSED"
            << " (detail=" << sim.termination_detail() << ")\n";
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
  SimulationConfig cfg = make_carbon2_base(
      {.c1_feed = 5.0, .c1_init = 5.0e-3, .c2_enabled = true,
       .c2_feed = 5.0, .c2_init = 5.0, .bulk_chemostat = true,
       .dilution_rate_per_s = 0.40 / 3600.0});
  cfg.species_subset = "full";
  cfg.time.total_time = 120.0;
  cfg.time.bio_dt = 60.0;
  cfg.initial_strains = {
      make_strain(1, 15, 5.0e-4, 0.0),
      make_strain(2, 10, 5.0e-4, 0.75),
  };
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

  int n_res = 0;
  int n_inv = 0;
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
  test_newborn_does_not_claim_neighbor_delivery();
  test_carbon2_delivery_zero_realization_trips_closure_guard();
#ifdef GUTIBM_HDF5
  test_hdf5_checkpoint_round_trip();
#endif
  std::cout << "All secondary private carbon tests passed.\n";
  return 0;
}
