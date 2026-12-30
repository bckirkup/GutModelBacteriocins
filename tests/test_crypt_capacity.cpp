/* -----------------------------------------------------------------------
   Crypt carrying-capacity and confinement regression tests.
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "input_parser.h"
#include "hdf5_writer.h"
#include "path_utils.h"
#include "sim_fingerprint.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <vector>

using namespace gutibm;

namespace {

namespace fs = std::filesystem;

Real initial_cell_mass() {
  return sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
}

void make_division_ready(Agent& agent) {
  const Real biomass = 3.0 * initial_cell_mass();
  agent.biomass = biomass;
  agent.mass = biomass;
  const Real volume = biomass / CELL_DENSITY_DEFAULT;
  agent.radius = std::cbrt(3.0 * volume / (4.0 * PI));
}

SimulationConfig base_crypt_config(Int capacity, uint64_t seed = 20261230) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = seed;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {50.0e-6, 50.0e-6, 30.0e-6};
  cfg.domain.grid_dx = 5.0e-6;
  cfg.domain.hash_cell_size = 10.0e-6;
  cfg.time.total_time = 60.0;
  cfg.time.bio_dt = 60.0;
  cfg.time.output_interval = 60.0;
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {"metabolism"};
  cfg.cell_bio.motility.enabled = false;
  cfg.advection.crypts_enabled = true;
  cfg.advection.crypt_depth = 10.0e-6;
  cfg.advection.crypt_exit_rate = 0.0;
  cfg.advection.crypt_entry_rate = 0.0;
  cfg.advection.crypt_carrying_capacity = capacity;
  cfg.advection.mucus_thickness = 30.0e-6;
  cfg.advection.distal_length = 50.0e-6;
  cfg.qssa.toxin_cutoff = 15.0e-6;
  cfg.qssa.nutrient_cutoff = 10.0e-6;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 2;
  strain.mu_max = 5.0e-4;
  strain.plasmids = {};
  strain.conjugative = false;
  cfg.initial_strains.push_back(strain);
  return cfg;
}

void place_two_residents(Simulation& sim) {
  assert(sim.agents().size() == 2);
  for (Int i = 0; i < sim.agents().size(); ++i) {
    Agent& agent = sim.agents()[i];
    agent.x = {(10.0 + 10.0 * static_cast<Real>(i)) * 1.0e-6,
               25.0e-6, 5.0e-6};
    agent.flags.in_crypt = true;
    agent.flags.mucosal_attached = false;
    make_division_ready(agent);
  }
}

Int count_crypt_residents(const Simulation& sim) {
  Int count = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.state != PhenoState::DEAD && agent.flags.in_crypt) ++count;
  }
  return count;
}

std::vector<int> crypt_flags(const Simulation& sim) {
  std::vector<int> flags;
  flags.reserve(static_cast<size_t>(sim.agents().size()));
  for (const Agent& agent : sim.agents()) {
    if (agent.state != PhenoState::DEAD) {
      flags.push_back(agent.flags.in_crypt ? 1 : 0);
    }
  }
  return flags;
}

void test_division_at_capacity_extrudes_daughters() {
  Simulation sim;
  sim.init(base_crypt_config(2));
  place_two_residents(sim);

  sim.step(60.0);

  assert(sim.agents().size() == 4);
  assert(count_crypt_residents(sim) == 2);
  const Real boundary = 10.0e-6;
  Int extruded = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.state == PhenoState::DEAD) continue;
    if (agent.flags.in_crypt) {
      assert(agent.x[2] < boundary);
    } else {
      ++extruded;
      assert(agent.x[2] >= boundary);
      assert(agent.x[2] < 11.0e-6);
    }
  }
  assert(extruded == 2);
  std::cout << "  division_at_capacity_extrudes_daughters: PASSED\n";
}

void test_division_below_capacity_retains_daughters_in_crypt() {
  Simulation sim;
  sim.init(base_crypt_config(4));
  place_two_residents(sim);

  sim.step(60.0);

  assert(sim.agents().size() == 4);
  assert(count_crypt_residents(sim) == 4);
  for (const Agent& agent : sim.agents()) {
    assert(agent.flags.in_crypt);
    assert(agent.x[2] < 10.0e-6);
  }
  std::cout << "  division_below_capacity_retains_daughters: PASSED\n";
}

void test_crypt_motility_cannot_cross_boundary_with_immunity() {
  SimulationConfig cfg = base_crypt_config(2);
  cfg.enabled_fixes = {"motility"};
  cfg.cell_bio.motility.enabled = true;
  cfg.cell_bio.motility.swim_speed = 20.0e-6;
  cfg.cell_bio.motility.run_mean_duration = 100.0;
  cfg.cell_bio.motility.stop_probability = 0.0;
  cfg.cell_bio.motility.aerotaxis_enabled = false;
  cfg.cell_bio.motility.chemotaxis_enabled = false;
  cfg.cell_bio.motility.energy_taxis_enabled = false;
  cfg.initial_strains[0].count = 1;

  Simulation sim;
  sim.init(cfg);
  assert(sim.agents().size() == 1);
  Agent& agent = sim.agents()[0];
  agent.x = {25.0e-6, 25.0e-6, 9.9e-6};
  agent.flags.in_crypt = true;
  agent.motility.swim_direction = {0.0, 0.0, 1.0};
  agent.motility.is_stopped = false;
  agent.motility.run_timer = 100.0;

  sim.step(1.0);

  const Agent& after = sim.agents()[0];
  assert(after.flags.in_crypt);
  assert(after.x[2] < 10.0e-6);
  assert(after.x[2] <= 9.9e-6 + 1.0e-12);
  std::cout << "  crypt_motility_cannot_cross_boundary_with_immunity: PASSED\n";
}

void test_capacity_division_is_deterministic() {
  Simulation first;
  first.init(base_crypt_config(2, 777001));
  place_two_residents(first);
  first.step(60.0);

  Simulation second;
  second.init(base_crypt_config(2, 777001));
  place_two_residents(second);
  second.step(60.0);

  assert(test_util::simulation_fingerprint(first)
         == test_util::simulation_fingerprint(second));
  assert(crypt_flags(first) == crypt_flags(second));
  std::cout << "  capacity_division_is_deterministic: PASSED\n";
}

#ifdef GUTIBM_HDF5
void test_capacity_checkpoint_restart_parity() {
  const std::string out = resolve_test_h5_path(
      "GUTIBM_TEST_CRYPT_CAPACITY_H5", "crypt_capacity_restart");
  const fs::path scratch = fs::path(out).parent_path()
      / "crypt_capacity_restart_artifacts";
  fs::remove_all(scratch);
  fs::create_directories(scratch);

  SimulationConfig cfg = base_crypt_config(2, 777002);
  cfg.time.total_time = 120.0;
  cfg.restart.enabled = true;
  cfg.restart.directory = scratch.string();
  cfg.restart.interval_steps = 1;

  Simulation continued;
  continued.init(cfg);
  place_two_residents(continued);
  continued.step(60.0);
  const fs::path checkpoint = scratch / "step_000001.h5";
  assert(HDF5Writer::write_closed_restart(
      continued, checkpoint.string(), continued.step_count(),
      continued.time(), cfg.time.bio_dt));
  assert(fs::exists(checkpoint));

  for (Agent& agent : continued.agents()) make_division_ready(agent);
  continued.step(60.0);

  SimulationConfig resume_cfg = base_crypt_config(2, 777002);
  resume_cfg.time.total_time = 120.0;
  resume_cfg.checkpoint.file = checkpoint.string();
  Simulation resumed;
  resumed.init_from_checkpoint(resume_cfg, checkpoint.string(), "");
  assert(resumed.step_count() == 1);
  for (Agent& agent : resumed.agents()) make_division_ready(agent);
  resumed.step(60.0);

  assert(test_util::simulation_fingerprint(continued)
         == test_util::simulation_fingerprint(resumed));
  assert(crypt_flags(continued) == crypt_flags(resumed));
  assert(count_crypt_residents(resumed) == 2);
  std::cout << "  capacity_checkpoint_restart_parity: PASSED\n";
}
#endif

}  // namespace

int main() {
  test_division_at_capacity_extrudes_daughters();
  test_division_below_capacity_retains_daughters_in_crypt();
  test_crypt_motility_cannot_cross_boundary_with_immunity();
  test_capacity_division_is_deterministic();
#ifdef GUTIBM_HDF5
  test_capacity_checkpoint_restart_parity();
#endif
  std::cout << "PASS: crypt capacity regression tests\n";
  return 0;
}
