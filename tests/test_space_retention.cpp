/* -----------------------------------------------------------------------
   GutIBM – PR #636 mucosal retention / space-limited growth tests
   ----------------------------------------------------------------------- */

#include "agent.h"
#include "config_json.h"
#include "domain.h"
#include "error.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "segment.h"
#include "simulation.h"
#include "space_limited_growth.h"
#include "spatial_hash.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

bool nearly_equal(Real a, Real b, Real rel_tol = 1.0e-12,
                  Real abs_tol = 1.0e-30) {
  return std::abs(a - b)
      <= std::max(abs_tol, rel_tol * std::max(std::abs(a), std::abs(b)));
}

std::string rng_state(const Simulation& sim) {
  std::ostringstream out;
  out << sim.rng().engine();
  return out.str();
}

SimulationConfig small_simulation_config(Int initial_count) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {20.0e-6, 20.0e-6, 40.0e-6};
  cfg.domain.grid_dx = 2.0e-6;
  cfg.seed = 20262101;
  cfg.hdf5.enabled = false;
  cfg.restart.enabled = false;
  cfg.enabled_fixes = {"metabolism", "mechanics"};
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = initial_count;
  strain.mu_max = 5.0e-4;
  cfg.initial_strains.push_back(strain);
  return cfg;
}

void test_flat_and_nested_parser() {
  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      cfg, "mucosal_retention.enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "mucosal_retention.inward_velocity_m_per_s", "3e-8"));
  assert(InputParser::apply_flat_key(
      cfg, "mucosal_retention.depth_m", "30e-6"));
  assert(InputParser::apply_flat_key(
      cfg, "space_limited_growth.enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "space_limited_growth.probe_radius_m", "3e-6"));
  assert(InputParser::apply_flat_key(
      cfg, "space_limited_growth.arrest_volume_fraction", "0.25"));
  InputParser::finalize_config(cfg);
  assert(cfg.mucosal_retention.enabled);
  assert(nearly_equal(cfg.mucosal_retention.inward_velocity_m_per_s, 3.0e-8));
  assert(nearly_equal(cfg.mucosal_retention.depth_m, 30.0e-6));
  assert(cfg.space_limited_growth.enabled);
  assert(nearly_equal(cfg.space_limited_growth.probe_radius_m, 3.0e-6));
  assert(nearly_equal(cfg.space_limited_growth.arrest_volume_fraction, 0.25));

  SimulationConfig nested = InputParser::default_config();
  const std::string json = R"({
    "mucosal_retention": {
      "enabled": true,
      "inward_velocity_m_per_s": 1e-8,
      "depth_m": 15e-6
    },
    "space_limited_growth": {
      "enabled": true,
      "probe_radius_m": 5e-6,
      "arrest_volume_fraction": 0.5
    }
  })";
  assert(ConfigJson::parse_document(nested, json));
  InputParser::finalize_config(nested);
  assert(nested.mucosal_retention.enabled);
  assert(nearly_equal(nested.mucosal_retention.inward_velocity_m_per_s, 1.0e-8));
  assert(nearly_equal(nested.mucosal_retention.depth_m, 15.0e-6));
  assert(nested.space_limited_growth.enabled);
  assert(nearly_equal(nested.space_limited_growth.probe_radius_m, 5.0e-6));
  assert(nearly_equal(nested.space_limited_growth.arrest_volume_fraction, 0.5));
  std::cout << "  flat_and_nested_parser: PASSED\n";
}

void expect_finalize_rejects(SimulationConfig cfg, const std::string& needle) {
  bool rejected = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected = std::string(error.what()).find(needle) != std::string::npos;
  }
  assert(rejected);
}

void test_validation_and_gpu_fail_closed() {
  SimulationConfig negative_retention = InputParser::default_config();
  negative_retention.mucosal_retention.inward_velocity_m_per_s = -1.0e-8;
  expect_finalize_rejects(negative_retention, "inward_velocity");

  SimulationConfig zero_depth = InputParser::default_config();
  zero_depth.mucosal_retention.enabled = true;
  zero_depth.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
  zero_depth.mucosal_retention.depth_m = 0.0;
  expect_finalize_rejects(zero_depth, "depth_m");

  SimulationConfig bad_arrest = InputParser::default_config();
  bad_arrest.space_limited_growth.enabled = true;
  bad_arrest.space_limited_growth.probe_radius_m = 3.0e-6;
  bad_arrest.space_limited_growth.arrest_volume_fraction = 0.65;
  expect_finalize_rejects(bad_arrest, "arrest_volume_fraction");

  SimulationConfig wide_probe = InputParser::default_config();
  wide_probe.space_limited_growth.enabled = true;
  wide_probe.space_limited_growth.probe_radius_m = 15.0e-6;
  wide_probe.space_limited_growth.arrest_volume_fraction = 0.25;
  expect_finalize_rejects(wide_probe, "ghost_width");

  SimulationConfig halo_probe = InputParser::default_config();
  halo_probe.space_limited_growth.enabled = true;
  halo_probe.space_limited_growth.probe_radius_m =
      halo_probe.domain.ghost_width;
  halo_probe.space_limited_growth.arrest_volume_fraction = 0.25;
  InputParser::finalize_config(halo_probe);

  SimulationConfig gpu = InputParser::default_config();
  gpu.gpu.enabled = true;
  gpu.mucosal_retention.enabled = true;
  gpu.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
  gpu.mucosal_retention.depth_m = 30.0e-6;
  expect_finalize_rejects(gpu, "CPU-only");

  gpu = InputParser::default_config();
  gpu.gpu.enabled = true;
  gpu.space_limited_growth.enabled = true;
  gpu.space_limited_growth.probe_radius_m = 3.0e-6;
  gpu.space_limited_growth.arrest_volume_fraction = 0.25;
  expect_finalize_rejects(gpu, "CPU-only");
  std::cout << "  validation_and_gpu_fail_closed: PASSED\n";
}

void test_pure_tabulated_dead_key_rejection() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.mucosal_retention.enabled = true;
  cfg.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
  cfg.mucosal_retention.depth_m = 30.0e-6;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.probe_radius_m = 3.0e-6;
  cfg.space_limited_growth.arrest_volume_fraction = 0.25;
  const auto dead = unexecuted_mechanism_params(
      cfg, CapabilityContext::LegacyTabulatedLayer3);
  assert(std::ranges::find(dead, "mucosal_retention.enabled") != dead.end());
  assert(std::ranges::find(dead, "space_limited_growth.enabled") != dead.end());
  assert(std::ranges::find(dead, "mucosal_retention.depth_m") != dead.end());
  assert(std::ranges::find(dead, "space_limited_growth.probe_radius_m") != dead.end());

  SimulationConfig explicit_false = InputParser::default_config();
  const std::string false_json = R"({
    "mucosal_retention": {"enabled": false},
    "space_limited_growth": {"enabled": false}
  })";
  assert(ConfigJson::parse_document(explicit_false, false_json));
  InputParser::finalize_config(explicit_false);
  const auto dead_false = unexecuted_mechanism_params(
      explicit_false, CapabilityContext::LegacyTabulatedLayer3);
  assert(std::ranges::find(dead_false, "mucosal_retention") != dead_false.end());
  assert(std::ranges::find(dead_false, "space_limited_growth") != dead_false.end());

  std::cout << "  pure_tabulated_dead_key_rejection: PASSED\n";
}

void test_probe_geometry_and_occupancy() {
  const Real radius = 3.0e-6;
  const Real full = 4.0 * PI * radius * radius * radius / 3.0;
  assert(nearly_equal(
      space_limited_growth::accessible_probe_volume(
          20.0e-6, radius, 0.0, 40.0e-6),
      full, 1.0e-12));
  assert(nearly_equal(
      space_limited_growth::accessible_probe_volume(
          0.0, radius, 0.0, 40.0e-6),
      0.5 * full, 1.0e-12));

  DomainConfig dcfg;
  dcfg.lo = {0.0, 0.0, 0.0};
  dcfg.hi = {20.0e-6, 20.0e-6, 40.0e-6};
  dcfg.grid_dx = 2.0e-6;
  dcfg.hash_cell_size = 10.0e-6;
  Domain domain;
  domain.init(dcfg);

  AgentPool agents;
  Agent focal = Agent::create_default(1, 1, {1.0e-6, 10.0e-6, 20.0e-6}, 5.0e-4);
  Agent seam = Agent::create_default(2, 1, {19.0e-6, 10.0e-6, 20.0e-6}, 5.0e-4);
  seam.state = PhenoState::DEAD;
  agents.push_back(focal);
  agents.push_back(seam);
  Agent seam_ghost = seam;
  seam_ghost.flags.is_ghost = true;
  agents.push_back(seam_ghost);

  SpatialHash hash;
  hash.init(dcfg.lo, dcfg.hi, dcfg.hash_cell_size);
  for (Int i = 0; i < agents.size(); ++i) {
    hash.insert(i, agents[i].x);
  }
  const Real occupied = space_limited_growth::occupied_volume_fraction(
      agents[0], agents, hash, domain, radius);
  const Real expected = 2.0 * agents[0].biomass / CELL_DENSITY_DEFAULT / full;
  assert(nearly_equal(occupied, expected, 1.0e-12));

  const std::vector<Real> biomass_snapshot = {
      agents[0].biomass, agents[1].biomass, agents[2].biomass};
  agents[1].biomass *= 2.0;
  agents[2].biomass *= 2.0;
  const Real snapshot_occupied = space_limited_growth::occupied_volume_fraction(
      agents[0], agents, hash, domain, radius, &biomass_snapshot);
  const Real current_occupied = space_limited_growth::occupied_volume_fraction(
      agents[0], agents, hash, domain, radius);
  assert(nearly_equal(snapshot_occupied, occupied, 1.0e-12));
  assert(current_occupied > snapshot_occupied);
  agents[1].biomass *= 0.5;
  agents[2].biomass *= 0.5;

  agents[1].x = {10.0e-6, 10.0e-6, 20.0e-6};
  agents[2].x = agents[1].x;
  SpatialHash sparse_hash;
  sparse_hash.init(dcfg.lo, dcfg.hi, dcfg.hash_cell_size);
  for (Int i = 0; i < agents.size(); ++i) {
    sparse_hash.insert(i, agents[i].x);
  }
  const Real sparse_occupied = space_limited_growth::occupied_volume_fraction(
      agents[0], agents, sparse_hash, domain, radius);
  assert(sparse_occupied < occupied);
  assert(space_limited_growth::free_volume_factor(sparse_occupied, 0.25)
         > space_limited_growth::free_volume_factor(occupied, 0.25));

  assert(nearly_equal(space_limited_growth::free_volume_factor(0.0, 0.25), 1.0));
  assert(nearly_equal(space_limited_growth::free_volume_factor(0.125, 0.25), 0.5));
  assert(nearly_equal(space_limited_growth::free_volume_factor(0.25, 0.25), 0.0));
  assert(nearly_equal(space_limited_growth::free_volume_factor(0.5, 0.25), 0.0));
  std::cout << "  probe_geometry_and_occupancy: PASSED\n";
}

void test_periodic_seam_partial_cell_coverage() {
  // Domain x width 31 um with 10 um hash cells: the seam cell is a 1 um
  // sliver, which compresses the physical span per index step for wrap paths
  // crossing it. A neighbor 2 um across the seam sits at index distance 2
  // while ceil(radius / cell_size) is only 1, so a uniform-span query misses
  // it. The widened periodic span must recover it.
  SpatialHash hash;
  hash.init({0.0, 0.0, 0.0}, {31.0e-6, 31.0e-6, 10.0e-6}, 10.0e-6);
  const Vec3 focal = {29.5e-6, 15.0e-6, 5.0e-6};
  const Vec3 across_seam = {0.5e-6, 15.0e-6, 5.0e-6};
  hash.insert(0, across_seam);
  const std::vector<Int> hits =
      hash.query_radius_periodic_xy(focal, 5.0e-6, true, true);
  assert(std::ranges::find(hits, Int{0}) != hits.end());

  // The same geometry without periodicity must not wrap at all.
  const std::vector<Int> no_wrap =
      hash.query_radius_periodic_xy(focal, 5.0e-6, false, false);
  assert(std::ranges::find(no_wrap, Int{0}) == no_wrap.end());

  // Exact-multiple axes keep full coverage as well (31 um width in y uses the
  // same partial cell; use the x axis pair symmetrically here).
  SpatialHash even_hash;
  even_hash.init({0.0, 0.0, 0.0}, {30.0e-6, 30.0e-6, 10.0e-6}, 10.0e-6);
  even_hash.insert(0, {0.5e-6, 15.0e-6, 5.0e-6});
  const std::vector<Int> even_hits = even_hash.query_radius_periodic_xy(
      {29.5e-6, 15.0e-6, 5.0e-6}, 5.0e-6, true, true);
  assert(std::ranges::find(even_hits, Int{0}) != even_hits.end());
  std::cout << "  periodic_seam_partial_cell_coverage: PASSED\n";
}

void test_retention_direction_sensitivity_and_rng() {
  const Real dt = 60.0;
  const Real depth = 20.0e-6;
  const Vec3 x0 = {10.0e-6, 10.0e-6, 0.5 * depth};

  SimulationConfig off_cfg = small_simulation_config(1);
  Simulation off;
  off.init(off_cfg);
  off.agents()[0].x = x0;

  SimulationConfig low_cfg = small_simulation_config(1);
  low_cfg.mucosal_retention.enabled = true;
  low_cfg.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
  low_cfg.mucosal_retention.depth_m = depth;
  Simulation low;
  low.init(low_cfg);
  low.agents()[0].x = x0;

  SimulationConfig high_cfg = low_cfg;
  high_cfg.mucosal_retention.inward_velocity_m_per_s = 2.0e-8;
  Simulation high;
  high.init(high_cfg);
  high.agents()[0].x = x0;

  assert(rng_state(off) == rng_state(low));
  assert(rng_state(low) == rng_state(high));
  off.step(dt);
  low.step(dt);
  high.step(dt);
  assert(rng_state(off) == rng_state(low));
  assert(rng_state(low) == rng_state(high));
  assert(off.agents().size() == 1);
  assert(low.agents().size() == 1);
  assert(high.agents().size() == 1);

  const Real low_delta = off.agents()[0].x[2] - low.agents()[0].x[2];
  const Real high_delta = off.agents()[0].x[2] - high.agents()[0].x[2];
  const Real z_at_retention = off.agents()[0].x[2];
  assert(nearly_equal(
      low_delta,
      1.0e-8 * (1.0 - z_at_retention / depth) * dt, 1.0e-10, 1.0e-18));
  assert(nearly_equal(
      high_delta,
      2.0e-8 * (1.0 - z_at_retention / depth) * dt, 1.0e-10, 1.0e-18));
  assert(high_delta > low_delta);

  SimulationConfig graded_low_cfg = low_cfg;
  graded_low_cfg.mucosal_retention.inward_velocity_m_per_s = 3.0e-9;
  Simulation graded_low;
  graded_low.init(graded_low_cfg);
  graded_low.agents()[0].x = x0;
  SimulationConfig graded_high_cfg = low_cfg;
  graded_high_cfg.mucosal_retention.inward_velocity_m_per_s = 3.0e-8;
  Simulation graded_high;
  graded_high.init(graded_high_cfg);
  graded_high.agents()[0].x = x0;
  graded_low.step(dt);
  graded_high.step(dt);
  assert(off.agents()[0].x[2] > graded_low.agents()[0].x[2]);
  assert(graded_low.agents()[0].x[2] > low.agents()[0].x[2]);
  assert(low.agents()[0].x[2] > high.agents()[0].x[2]);
  assert(high.agents()[0].x[2] > graded_high.agents()[0].x[2]);

  SimulationConfig zero_cfg = low_cfg;
  zero_cfg.mucosal_retention.enabled = false;
  zero_cfg.mucosal_retention.inward_velocity_m_per_s = 0.0;
  Simulation zero;
  zero.init(zero_cfg);
  zero.agents()[0].x = x0;
  SimulationConfig disabled_cfg = small_simulation_config(1);
  Simulation disabled;
  disabled.init(disabled_cfg);
  disabled.agents()[0].x = x0;
  zero.step(dt);
  disabled.step(dt);
  assert(zero.agents()[0].x[0] == disabled.agents()[0].x[0]);
  assert(zero.agents()[0].x[1] == disabled.agents()[0].x[1]);
  assert(zero.agents()[0].x[2] == disabled.agents()[0].x[2]);
  assert(zero.agents()[0].biomass == disabled.agents()[0].biomass);
  assert(rng_state(zero) == rng_state(disabled));
  std::cout << "  retention_direction_sensitivity_and_rng: PASSED\n";
}

void test_f2b_live_inheritance_all_patch_types() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.restart.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = 1234;
  cfg.mucosal_retention.enabled = true;
  cfg.mucosal_retention.inward_velocity_m_per_s = 3.0e-8;
  cfg.mucosal_retention.depth_m = 30.0e-6;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.probe_radius_m = 3.0e-6;
  cfg.space_limited_growth.arrest_volume_fraction = 0.25;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 20;
  strain.mu_max = 5.0e-4;
  cfg.initial_strains.push_back(strain);

  auto& layer2 = cfg.layer2;
  layer2.enabled = true;
  layer2.n_patches = 30;
  layer2.patch_lateral_m = 60.0e-6;
  layer2.patch_depth_m = 60.0e-6;
  layer2.initial_patch_fraction = 1.0;
  layer2.initial_founder_cells = 20;
  layer2.crypt = {0.2, 0.0, 0.0, 2.0};
  layer2.exposed_proximal = {0.5, 0.0, 0.0, 1.0};
  layer2.exposed_distal = {0.3, 0.0, 0.0, 0.5};
  layer2.audit.patch_index = 0;
  layer2.audit.halt_on_exceed = false;

  MucusSegment segment;
  segment.init(cfg);
  std::array<bool, 3> seen{false, false, false};
  for (const Patch& patch : segment.patches()) {
    const SimulationConfig live = segment.live_config_for(patch);
    assert(live.mucosal_retention.enabled);
    assert(live.mucosal_retention.inward_velocity_m_per_s == 3.0e-8);
    assert(live.mucosal_retention.depth_m == 30.0e-6);
    assert(live.space_limited_growth.enabled);
    assert(live.space_limited_growth.probe_radius_m == 3.0e-6);
    assert(live.space_limited_growth.arrest_volume_fraction == 0.25);
    seen[static_cast<size_t>(to_underlying(patch.type))] = true;
  }
  assert(std::ranges::all_of(seen, [](bool value) { return value; }));
  std::cout << "  f2b_live_inheritance_all_patch_types: PASSED\n";
}

Real total_biomass(const Simulation& sim) {
  Real total = 0.0;
  for (const Agent& agent : sim.agents()) {
    total += agent.biomass;
  }
  return total;
}


void test_crowding_growth_sensitivity_and_rng() {
  const Real dt = 60.0;
  std::vector<Real> ratios;
  std::vector<Real> carbon_uptake;
  std::vector<std::string> final_rng;
  for (const Real arrest : {0.50, 0.25, 0.14}) {
    SimulationConfig cfg = small_simulation_config(150);
    cfg.space_limited_growth.enabled = true;
    cfg.space_limited_growth.probe_radius_m = 5.0e-6;
    cfg.space_limited_growth.arrest_volume_fraction = arrest;
    Simulation sim;
    sim.init(cfg);
    const Real initial = total_biomass(sim);
    sim.step(dt);
    ratios.push_back(total_biomass(sim) / initial);
    const Int carbon_species = sim.chemical_field().find("carbon");
    carbon_uptake.push_back(
        sim.chemical_field().flux_accounting().agent_uptake_for_step(carbon_species));
    final_rng.push_back(rng_state(sim));
  }
  assert(ratios[0] > ratios[1]);
  assert(ratios[1] > ratios[2]);
  std::cout << "  crowding carbon uptake: " << std::setprecision(15)
            << carbon_uptake[0] << "," << carbon_uptake[1] << ","
            << carbon_uptake[2] << "\n";
  assert(carbon_uptake[0] > carbon_uptake[1]);
  assert(carbon_uptake[1] > carbon_uptake[2]);
  assert(final_rng[0] == final_rng[1]);
  assert(final_rng[1] == final_rng[2]);
  std::cout << "  crowding_growth_sensitivity_and_rng: PASSED (ratios ";
  for (size_t i = 0; i < ratios.size(); ++i) {
    if (i > 0) std::cout << ",";
    std::cout << ratios[i];
  }
  std::cout << ")\n";
}


void test_crowding_uses_step_start_biomass_synchronously() {
  SimulationConfig cfg = small_simulation_config(2);
  cfg.chem_env.oxygen.enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.fixes.metabolism.uptake_limit = "none";
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.probe_radius_m = 5.0e-6;
  cfg.space_limited_growth.arrest_volume_fraction = 0.01;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == "carbon") {
      chemical.initial_conc = 1.0e3;
      chemical.boundary_conc = 1.0e3;
      chemical.z_gradient_enabled = false;
      chemical.diffusion_enabled = false;
    }
  }

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 2);
  const Vec3 x0 = {10.0e-6, 10.0e-6, 20.0e-6};
  const Real biomass = sim.agents()[0].biomass;
  const Real radius = sim.agents()[0].radius;
  for (Agent& agent : sim.agents()) {
    agent.x = x0;
    agent.biomass = biomass;
    agent.mass = biomass;
    agent.radius = radius;
  }
  sim.step(60.0);
  assert(sim.agents().size() == 2);
  assert(sim.agents()[0].mu_realized > 0.0);
  assert(sim.agents()[0].mu_realized == sim.agents()[1].mu_realized);
  std::cout << "  crowding_uses_step_start_biomass_synchronously: PASSED\n";
}

void test_crowding_growth_resumes_when_occupancy_falls() {
  const Real probe_radius = 5.0e-6;
  const Real z_center = 20.0e-6;
  const Agent probe_agent = Agent::create_default(
      1, 1, {10.0e-6, 10.0e-6, z_center}, 5.0e-4);
  const Real probe_volume = space_limited_growth::accessible_probe_volume(
      z_center, probe_radius, 0.0, 40.0e-6);
  const Real single_occupancy =
      probe_agent.biomass / CELL_DENSITY_DEFAULT / probe_volume;

  SimulationConfig cfg = small_simulation_config(2);
  cfg.chem_env.oxygen.enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.fixes.metabolism.uptake_limit = "none";
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.probe_radius_m = probe_radius;
  cfg.space_limited_growth.arrest_volume_fraction = 1.5 * single_occupancy;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == "carbon") {
      chemical.initial_conc = 1.0e3;
      chemical.boundary_conc = 1.0e3;
      chemical.z_gradient_enabled = false;
      chemical.diffusion_enabled = false;
    }
  }

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 2);
  const Vec3 crowded = {10.0e-6, 10.0e-6, z_center};
  for (Agent& agent : sim.agents()) {
    agent.x = crowded;
  }
  const Real initial_biomass = sim.agents()[0].biomass;
  sim.step(60.0);
  assert(sim.agents()[0].mu_realized == 0.0);
  assert(sim.agents()[0].biomass == initial_biomass);

  sim.agents()[0].x = {5.0e-6, 10.0e-6, z_center};
  sim.agents()[1].x = {15.0e-6, 10.0e-6, z_center};
  sim.step(60.0);
  assert(sim.agents()[0].mu_realized > 0.0);
  assert(sim.agents()[1].mu_realized > 0.0);
  assert(sim.agents()[0].biomass > initial_biomass);
  assert(sim.agents()[1].biomass > initial_biomass);
  std::cout << "  crowding_growth_resumes_when_occupancy_falls: PASSED\n";
}

void test_crowding_leaves_nonpositive_maintenance_path_unchanged() {
  const Real dt = 60.0;
  SimulationConfig off_cfg = small_simulation_config(100);
  off_cfg.carbon_initial_conc = 0.0;
  SimulationConfig on_cfg = off_cfg;
  on_cfg.space_limited_growth.enabled = true;
  on_cfg.space_limited_growth.probe_radius_m = 5.0e-6;
  on_cfg.space_limited_growth.arrest_volume_fraction = 0.14;

  Simulation off;
  off.init(off_cfg);
  Simulation on;
  on.init(on_cfg);
  assert(rng_state(off) == rng_state(on));
  off.step(dt);
  on.step(dt);
  assert(off.agents().size() == on.agents().size());
  for (Int i = 0; i < off.agents().size(); ++i) {
    assert(off.agents()[i].biomass == on.agents()[i].biomass);
  }
  assert(rng_state(off) == rng_state(on));
  std::cout << "  crowding_nonpositive_maintenance_unchanged: PASSED\n";
}

void test_successor_parser_validation_and_dead_keys() {
  SimulationConfig flat = InputParser::default_config();
  flat.mucus_dualzone.enabled = true;
  flat.mucus_dualzone.inner_thickness_m = 30.0e-6;
  assert(InputParser::apply_flat_key(flat, "mucosal_adhesion.enabled", "true"));
  assert(InputParser::apply_flat_key(flat, "mucosal_adhesion.site_density_per_m3", "1.35e13"));
  assert(InputParser::apply_flat_key(flat, "mucosal_adhesion.k_on_per_s", "1.667e-3"));
  assert(InputParser::apply_flat_key(flat, "mucosal_adhesion.k_off_per_s", "2.778e-5"));
  assert(InputParser::apply_flat_key(flat, "mucosal_adhesion.binding_zone_mode", "inner_mucus"));
  assert(InputParser::apply_flat_key(flat, "space_limited_growth.enabled", "true"));
  assert(InputParser::apply_flat_key(flat, "space_limited_growth.mode", "projected_2d"));
  assert(InputParser::apply_flat_key(flat, "space_limited_growth.probe_radius_m", "8e-6"));
  assert(InputParser::apply_flat_key(flat, "space_limited_growth.arrest_areal_fraction", "0.045"));
  assert(InputParser::apply_flat_key(flat, "space_limited_growth.slab_height_m", "0.0"));
  InputParser::finalize_config(flat);
  assert(flat.mucosal_adhesion.enabled);
  assert(nearly_equal(flat.mucosal_adhesion.resolved_binding_zone_depth_m, 30.0e-6));
  assert(flat.space_limited_growth.use_projected_2d());
  assert(nearly_equal(flat.space_limited_growth.arrest_areal_fraction, 0.045));

  SimulationConfig nested = InputParser::default_config();
  const std::string json = R"({
    "mucosal_adhesion": {
      "enabled": true,
      "site_density_per_m3": 1.35e13,
      "k_on_per_s": 1.667e-3,
      "k_off_per_s": 2.778e-5,
      "binding_zone_mode": "explicit_depth",
      "binding_zone_depth_m": 25e-6
    },
    "space_limited_growth": {
      "enabled": true,
      "mode": "projected_2d",
      "probe_radius_m": 8e-6,
      "arrest_areal_fraction": 0.045,
      "slab_height_m": 15e-6
    }
  })";
  assert(ConfigJson::parse_document(nested, json));
  InputParser::finalize_config(nested);
  assert(nearly_equal(nested.mucosal_adhesion.resolved_binding_zone_depth_m, 25.0e-6));
  assert(nearly_equal(nested.space_limited_growth.slab_height_m, 15.0e-6));

  // Mutual exclusion with legacy mucosal_retention
  SimulationConfig both = nested;
  both.mucosal_retention.enabled = true;
  both.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
  both.mucosal_retention.depth_m = 20.0e-6;
  expect_finalize_rejects(both, "mutually exclusive");

  // Standalone inner_mucus without mucus_dualzone fails closed
  SimulationConfig no_dz = InputParser::default_config();
  no_dz.mucosal_adhesion.enabled = true;
  no_dz.mucosal_adhesion.site_density_per_m3 = 1.35e13;
  no_dz.mucosal_adhesion.k_on_per_s = 1.667e-3;
  no_dz.mucosal_adhesion.k_off_per_s = 2.778e-5;
  no_dz.mucosal_adhesion.binding_zone_mode = "inner_mucus";
  expect_finalize_rejects(no_dz, "mucus_dualzone.enabled");

  // GPU fail-closed for mucosal_adhesion
  SimulationConfig gpu = nested;
  gpu.gpu.enabled = true;
  expect_finalize_rejects(gpu, "CPU-only");

  // Invalid areal fraction > hexagonal packing limit
  SimulationConfig bad_areal = InputParser::default_config();
  bad_areal.space_limited_growth.enabled = true;
  bad_areal.space_limited_growth.mode = "projected_2d";
  bad_areal.space_limited_growth.probe_radius_m = 8.0e-6;
  bad_areal.space_limited_growth.arrest_areal_fraction = 0.91;
  expect_finalize_rejects(bad_areal, "arrest_areal_fraction");

  // Mode mismatch: projected_2d with arrest_volume_fraction set
  SimulationConfig mixed_mode = InputParser::default_config();
  mixed_mode.space_limited_growth.enabled = true;
  mixed_mode.space_limited_growth.mode = "projected_2d";
  mixed_mode.space_limited_growth.probe_radius_m = 8.0e-6;
  mixed_mode.space_limited_growth.arrest_areal_fraction = 0.045;
  mixed_mode.space_limited_growth.arrest_volume_fraction = 0.25;
  expect_finalize_rejects(mixed_mode, "arrest_volume_fraction");

  // Pure-tabulated F2c dead-key rejection for mucosal_adhesion + projected_2d
  const auto dead = unexecuted_mechanism_params(
      nested, CapabilityContext::LegacyTabulatedLayer3);
  assert(std::ranges::find(dead, "mucosal_adhesion.enabled") != dead.end());
  assert(std::ranges::find(dead, "mucosal_adhesion.site_density_per_m3") != dead.end());
  assert(std::ranges::find(dead, "space_limited_growth.mode") != dead.end());
  assert(std::ranges::find(dead, "space_limited_growth.arrest_areal_fraction") != dead.end());
  assert(std::ranges::find(dead, "space_limited_growth.slab_height_m") != dead.end());
  std::cout << "  successor_parser_validation_and_dead_keys: PASSED\n";
}

void test_projected_2d_neighbor_only_slab_and_seam() {
  DomainConfig dcfg;
  dcfg.lo = {0.0, 0.0, 0.0};
  dcfg.hi = {31.0e-6, 31.0e-6, 150.0e-6};
  dcfg.grid_dx = 2.0e-6;
  dcfg.hash_cell_size = 10.0e-6;
  Domain domain;
  domain.init(dcfg);

  AgentPool agents;
  Agent focal = Agent::create_default(1, 1, {29.5e-6, 15.0e-6, 5.0e-6}, 5.0e-4);
  Agent seam_same_z = Agent::create_default(2, 1, {0.5e-6, 15.0e-6, 5.0e-6}, 5.0e-4);
  Agent inside_half_slab = Agent::create_default(3, 1, {29.5e-6, 15.0e-6, 9.0e-6}, 5.0e-4);
  Agent outside_half_slab = Agent::create_default(4, 1, {29.5e-6, 15.0e-6, 12.0e-6}, 5.0e-4);
  Agent high_z = Agent::create_default(5, 1, {29.5e-6, 15.0e-6, 120.0e-6}, 5.0e-4);
  Agent seam_ghost = seam_same_z;
  seam_ghost.flags.is_ghost = true;
  agents.push_back(focal);
  agents.push_back(seam_same_z);
  agents.push_back(inside_half_slab);
  agents.push_back(outside_half_slab);
  agents.push_back(high_z);
  agents.push_back(seam_ghost);

  SpatialHash hash;
  hash.init(dcfg.lo, dcfg.hi, dcfg.hash_cell_size);
  for (Int i = 0; i < agents.size(); ++i) {
    hash.insert(i, agents[i].x);
  }

  const Real probe = 8.0e-6;
  const Real probe_area = PI * probe * probe;
  const Real cell_area = space_limited_growth::projected_cell_area(focal.biomass);

  // Full column (slab_height_m == 0): counts all 4 distinct neighbors
  // (deduplicated against ghost), excludes focal (j != i).
  const Real full_col = space_limited_growth::projected_areal_occupancy_fraction(
      agents[0], agents, hash, domain, probe, 0.0);
  assert(nearly_equal(full_col, 4.0 * cell_area / probe_area, 1.0e-12));

  // Thin slab (slab_height_m == 10 um => symmetric +/-5 um half-slab):
  // counts seam_same_z (dz=0) and inside_half_slab (dz=4 um), excludes
  // outside_half_slab (dz=7 um, between half-height and full-height) and high_z.
  const Real thin_slab = space_limited_growth::projected_areal_occupancy_fraction(
      agents[0], agents, hash, domain, probe, 10.0e-6);
  assert(nearly_equal(thin_slab, 2.0 * cell_area / probe_area, 1.0e-12));

  // Isolated cell has strictly zero projected occupancy (j != i).
  AgentPool solo;
  solo.push_back(focal);
  SpatialHash solo_hash;
  solo_hash.init(dcfg.lo, dcfg.hi, dcfg.hash_cell_size);
  solo_hash.insert(0, solo[0].x);
  const Real solo_occ = space_limited_growth::projected_areal_occupancy_fraction(
      solo[0], solo, solo_hash, domain, probe, 0.0);
  assert(solo_occ == 0.0);
  std::cout << "  projected_2d_neighbor_only_slab_and_seam: PASSED\n";
}

void test_mucosal_adhesion_equilibrium_immobilization_and_division() {
  // 1. Immobilization & zero motility RNG draws while attached, plus mechanics push-out detachment
  SimulationConfig cfg = small_simulation_config(1);
  cfg.domain.hi = {40.0e-6, 40.0e-6, 150.0e-6};
  cfg.enabled_fixes = {"metabolism", "mechanics", "motility"};
  cfg.cell_bio.motility.enabled = true;
  cfg.advection.radial_turnover = 5400.0;
  cfg.mucosal_adhesion.enabled = true;
  cfg.mucosal_adhesion.site_density_per_m3 = 1.0e15;
  cfg.mucosal_adhesion.k_on_per_s = 1.0;       // near-certain binding in 60 s
  cfg.mucosal_adhesion.k_off_per_s = 1.0e-12;  // virtually zero unbinding
  cfg.mucosal_adhesion.binding_zone_mode = "explicit_depth";
  cfg.mucosal_adhesion.binding_zone_depth_m = 30.0e-6;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  const Vec3 start_pos = {20.0e-6, 20.0e-6, 10.0e-6};
  sim.agents()[0].x = start_pos;
  const std::string rng_before = rng_state(sim);
  sim.step(60.0);
  assert(sim.agents().size() == 1);
  assert(sim.agents()[0].flags.mucosal_attached);
  // Attached cell skips both advection and motility (no displacement and no motility RNG draw).
  assert(nearly_equal(sim.agents()[0].x[0], start_pos[0], 1.0e-12, 1.0e-18));
  assert(nearly_equal(sim.agents()[0].x[1], start_pos[1], 1.0e-12, 1.0e-18));
  assert(nearly_equal(sim.agents()[0].x[2], start_pos[2], 1.0e-12, 1.0e-18));
  assert(rng_state(sim) == rng_before);

  // If pushed past z_bind, post-mechanics check detaches the cell.
  sim.agents()[0].x[2] = 35.0e-6;
  sim.step(60.0);
  assert(sim.agents().size() == 1);
  assert(!sim.agents()[0].flags.mucosal_attached);

  // 2. Site saturation: N_sites = 10 -> when 10 cells are already attached, f_free = 0
  // so an 11th cell inside the binding zone cannot attach.
  SimulationConfig sat_cfg = small_simulation_config(11);
  sat_cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  sat_cfg.enabled_fixes = {};
  sat_cfg.advection.radial_turnover = 5400.0;
  sat_cfg.mucosal_adhesion.enabled = true;
  // Volume = 100 um * 100 um * 50 um = 5e-13 m^3 -> site_density = 2e13 => N_sites = 10.
  sat_cfg.mucosal_adhesion.site_density_per_m3 = 2.0e13;
  sat_cfg.mucosal_adhesion.k_on_per_s = 1.0;
  sat_cfg.mucosal_adhesion.k_off_per_s = 1.0e-12;
  sat_cfg.mucosal_adhesion.binding_zone_mode = "explicit_depth";
  sat_cfg.mucosal_adhesion.binding_zone_depth_m = 50.0e-6;
  InputParser::finalize_config(sat_cfg);

  Simulation sat_sim;
  sat_sim.init(sat_cfg);
  for (Int i = 0; i < 11; ++i) {
    sat_sim.agents()[i].x = {10.0e-6 + i * 5.0e-6, 20.0e-6, 10.0e-6};
    sat_sim.agents()[i].flags.mucosal_attached = (i < 10);
  }
  sat_sim.step(60.0);
  Int attached_count = 0;
  for (const Agent& a : sat_sim.agents()) {
    if (a.flags.mucosal_attached) ++attached_count;
  }
  assert(sat_sim.agents().size() == 11);
  assert(attached_count == 10);
  assert(!sat_sim.agents()[10].flags.mucosal_attached);

  // 3. Division: bound parent stays attached, newborn daughter is born detached.
  SimulationConfig div_cfg = small_simulation_config(1);
  div_cfg.domain.hi = {40.0e-6, 40.0e-6, 100.0e-6};
  div_cfg.enabled_fixes = {"metabolism"};
  div_cfg.advection.radial_turnover = 5400.0;
  div_cfg.fixes.metabolism.maintenance_rate = 0.0;
  div_cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  div_cfg.fixes.metabolism.uptake_limit = "none";
  div_cfg.mucosal_adhesion.enabled = true;
  div_cfg.mucosal_adhesion.site_density_per_m3 = 1.0e15;
  div_cfg.mucosal_adhesion.k_on_per_s = 1.0;
  div_cfg.mucosal_adhesion.k_off_per_s = 1.0e-12;
  div_cfg.mucosal_adhesion.binding_zone_mode = "explicit_depth";
  div_cfg.mucosal_adhesion.binding_zone_depth_m = 40.0e-6;
  InputParser::finalize_config(div_cfg);

  Simulation div_sim;
  div_sim.init(div_cfg);
  div_sim.agents()[0].x = {20.0e-6, 20.0e-6, 10.0e-6};
  div_sim.agents()[0].flags.mucosal_attached = true;
  div_sim.agents()[0].biomass =
      2.1 * sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
  div_sim.step(60.0);
  assert(div_sim.agents().size() == 2);
  assert(div_sim.agents()[0].flags.mucosal_attached);
  assert(!div_sim.agents()[1].flags.mucosal_attached);
  std::cout << "  mucosal_adhesion_equilibrium_immobilization_and_division: PASSED\n";
}

void test_f2b_live_inheritance_successor_mechanisms() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.restart.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = 20262501;
  cfg.mucosal_adhesion.enabled = true;
  cfg.mucosal_adhesion.site_density_per_m3 = 1.35e13;
  cfg.mucosal_adhesion.k_on_per_s = 1.667e-3;
  cfg.mucosal_adhesion.k_off_per_s = 2.778e-5;
  cfg.mucosal_adhesion.binding_zone_mode = "inner_mucus";
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.mode = "projected_2d";
  cfg.space_limited_growth.probe_radius_m = 8.0e-6;
  cfg.space_limited_growth.arrest_areal_fraction = 0.045;
  cfg.space_limited_growth.slab_height_m = 0.0;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 20;
  strain.mu_max = 5.0e-4;
  cfg.initial_strains.push_back(strain);

  auto& layer2 = cfg.layer2;
  layer2.enabled = true;
  layer2.n_patches = 30;
  layer2.patch_lateral_m = 60.0e-6;
  layer2.patch_depth_m = 150.0e-6;
  layer2.use_dualzone_150um_stratum = true;
  layer2.initial_patch_fraction = 1.0;
  layer2.initial_founder_cells = 20;
  layer2.crypt = {0.2, 0.0, 0.0, 2.0};
  layer2.exposed_proximal = {0.5, 0.0, 0.0, 1.0};
  layer2.exposed_distal = {0.3, 0.0, 0.0, 0.5};
  layer2.audit.patch_index = 0;
  layer2.audit.halt_on_exceed = false;
  InputParser::finalize_config(cfg);

  MucusSegment segment;
  segment.init(cfg);
  std::array<bool, 3> seen{false, false, false};
  std::array<bool, 3> sim_checked{false, false, false};
  for (const Patch& patch : segment.patches()) {
    const SimulationConfig live = segment.live_config_for(patch);
    assert(live.mucosal_adhesion.enabled);
    assert(live.space_limited_growth.enabled);
    assert(live.space_limited_growth.use_projected_2d());
    assert(nearly_equal(live.space_limited_growth.arrest_areal_fraction, 0.045));
    const Real expected_depth =
        patch.type == PatchType::Crypt ? 30.0e-6 : 100.0e-6;
    assert(nearly_equal(live.mucosal_adhesion.resolved_binding_zone_depth_m,
                        expected_depth));
    const size_t type_idx = static_cast<size_t>(to_underlying(patch.type));
    seen[type_idx] = true;
    // Verify Simulation::init(live) preserves the stratum-resolved depth and
    // executes active mucosal adhesion inside the live patch.
    if (!sim_checked[type_idx]) {
      SimulationConfig live_run = live;
      live_run.mucosal_adhesion.k_on_per_s = 1.0;
      live_run.mucosal_adhesion.k_off_per_s = 1.0e-12;
      live_run.mucosal_adhesion.site_density_per_m3 = 1.0e15;
      Simulation live_sim;
      live_sim.init(live_run);
      assert(nearly_equal(
          live_sim.config().mucosal_adhesion.resolved_binding_zone_depth_m,
          expected_depth));
      assert(live_sim.agents().size() > 0);
      live_sim.agents()[0].x = {20.0e-6, 20.0e-6, 10.0e-6};
      live_sim.agents()[0].flags.mucosal_attached = false;
      live_sim.step(60.0);
      assert(live_sim.agents()[0].flags.mucosal_attached);
      sim_checked[type_idx] = true;
    }
  }
  assert(std::ranges::all_of(seen, [](bool value) { return value; }));
  assert(std::ranges::all_of(sim_checked, [](bool value) { return value; }));
  std::cout << "  f2b_live_inheritance_successor_mechanisms: PASSED\n";
}

}  // namespace

int main() {
  std::cout << "=== Space/Retention Mechanism Tests ===\n";
  test_flat_and_nested_parser();
  test_validation_and_gpu_fail_closed();
  test_pure_tabulated_dead_key_rejection();
  test_probe_geometry_and_occupancy();
  test_f2b_live_inheritance_all_patch_types();
  test_retention_direction_sensitivity_and_rng();
  test_periodic_seam_partial_cell_coverage();
  test_crowding_growth_sensitivity_and_rng();
  test_crowding_uses_step_start_biomass_synchronously();
  test_crowding_growth_resumes_when_occupancy_falls();
  test_crowding_leaves_nonpositive_maintenance_path_unchanged();
  test_successor_parser_validation_and_dead_keys();
  test_projected_2d_neighbor_only_slab_and_seam();
  test_mucosal_adhesion_equilibrium_immobilization_and_division();
  test_f2b_live_inheritance_successor_mechanisms();
  std::cout << "All space/retention mechanism tests passed.\n";
  return 0;
}
