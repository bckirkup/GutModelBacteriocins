/* -----------------------------------------------------------------------
   GutIBM – Four-rank MPI integration tests (issue #154)
   Run with: mpirun -np 4 test_mpi_four_rank
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "space_limited_growth.h"
#include "input_parser.h"
#include "mpi_test_helpers.h"
#include "plasmid.h"
#include "species_names.h"

#include <array>
#include <cassert>
#include <cmath>
#include <iostream>

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

using namespace gutibm;
using gutibm::test::assert_unique_tags;
using gutibm::test::gather_live_tags_flat;
using gutibm::test::make_mpi_config;
using gutibm::test::require_mpi_ranks;

namespace {

#ifdef GUTIBM_MPI

void test_four_rank_slab_decomposition() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  DomainConfig cfg;
  cfg.lo = {0, 0, 0};
  cfg.hi = {100e-6, 100e-6, 50e-6};
  cfg.mpi_decomp_axis = 0;
  cfg.ghost_width = 10e-6;
  cfg.periodic = {false, true, false};

  Domain dom;
  dom.init(cfg);

  gutibm::test::assert_cell_aligned_slab_contract(dom);

  const Real mid_x = 0.5 * (dom.local_lo_x() + dom.local_hi_x());
  assert(dom.is_local({mid_x, 25e-6, 25e-6}));
  assert(dom.owner_rank({mid_x, 25e-6, 25e-6}) == rank);

  if (rank == 0) {
    assert(dom.rank_lo() == -1);
    assert(dom.rank_hi() == 1);
  } else if (rank == 3) {
    assert(dom.rank_lo() == 2);
    assert(dom.rank_hi() == -1);
  } else {
    assert(dom.rank_lo() == rank - 1);
    assert(dom.rank_hi() == rank + 1);
  }

  if (rank == 0) {
    std::cout << "  test_four_rank_slab_decomposition: PASSED\n";
  }
}


void test_space_limited_growth_rank_boundary_ownership() {
  require_mpi_ranks(4);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(20262130, 0);
  cfg.enabled_fixes = {"metabolism"};
  cfg.chem_env.oxygen.enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.fixes.metabolism.uptake_limit = "none";
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.probe_radius_m = 3.0e-6;
  cfg.space_limited_growth.arrest_volume_fraction = 0.02;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == species::CARBON) {
      chemical.initial_conc = 1.0e3;
      chemical.boundary_conc = 1.0e3;
      chemical.z_gradient_enabled = false;
      chemical.diffusion_enabled = false;
    }
  }

  Simulation sim;
  sim.init(cfg);
  const Vec3 left_pos = {24.0e-6, 25.0e-6, 25.0e-6};
  const Vec3 right_pos = {26.0e-6, 25.0e-6, 25.0e-6};
  Real reference_biomass = 0.0;
  Real reference_km_carbon = 0.0;
  if (rank == sim.domain().owner_rank(left_pos)) {
    sim.agents().push_back(Agent::create_default(101, 1, left_pos, 5.0e-4));
    reference_biomass = sim.agents()[sim.agents().size() - 1].biomass;
    reference_km_carbon = sim.agents()[sim.agents().size() - 1].km.km_carbon;
  }
  if (rank == sim.domain().owner_rank(right_pos)) {
    sim.agents().push_back(Agent::create_default(102, 1, right_pos, 5.0e-4));
    reference_biomass = sim.agents()[sim.agents().size() - 1].biomass;
    reference_km_carbon = sim.agents()[sim.agents().size() - 1].km.km_carbon;
  }
  MPI_Allreduce(MPI_IN_PLACE, &reference_biomass, 1, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &reference_km_carbon, 1, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
  assert(reference_biomass > 0.0);
  assert(reference_km_carbon > 0.0);

  sim.step(60.0);

  std::array<double, 4> local{-1.0, 0.0, -1.0, 0.0};
  int slot = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.flags.is_ghost || slot >= 2) continue;
    local[static_cast<size_t>(2 * slot)] = static_cast<double>(agent.identity.tag);
    local[static_cast<size_t>(2 * slot + 1)] = agent.mu_realized;
    ++slot;
  }
  std::vector<double> gathered(16, 0.0);
  MPI_Allgather(local.data(), 4, MPI_DOUBLE, gathered.data(), 4, MPI_DOUBLE,
                MPI_COMM_WORLD);

  const Real probe = cfg.space_limited_growth.probe_radius_m;
  const Real accessible = space_limited_growth::accessible_probe_volume(
      25.0e-6, probe, 0.0, 50.0e-6);
  const Real occupied =
      2.0 * reference_biomass / CELL_DENSITY_DEFAULT / accessible;
  const Real expected_factor = space_limited_growth::free_volume_factor(
      occupied, cfg.space_limited_growth.arrest_volume_fraction);
  const Real monod = 1.0e3 / (reference_km_carbon + 1.0e3);
  int found = 0;
  for (size_t i = 0; i < gathered.size(); i += 2) {
    const double tag = gathered[i];
    if (tag != 101.0 && tag != 102.0) continue;
    ++found;
    const Real inferred_factor =
        gathered[i + 1] / (5.0e-4 * monod);
    assert(std::abs(inferred_factor - expected_factor) < 2.0e-12);
  }
  assert(found == 2);

  if (rank == 0) {
    std::cout << "  test_space_limited_growth_rank_boundary_ownership: PASSED\n";
  }
}

void test_projected_2d_and_mucosal_adhesion_four_ranks() {
  require_mpi_ranks(4);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(20262135, 0);
  cfg.enabled_fixes = {"metabolism"};
  cfg.chem_env.oxygen.enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.fixes.metabolism.uptake_limit = "none";
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.advection.radial_turnover = 5400.0;
  cfg.space_limited_growth.enabled = true;
  cfg.space_limited_growth.mode = "projected_2d";
  cfg.space_limited_growth.probe_radius_m = 8.0e-6;
  cfg.space_limited_growth.arrest_areal_fraction = 0.045;
  cfg.space_limited_growth.slab_height_m = 0.0;
  cfg.mucosal_adhesion.enabled = true;
  // Domain 100x100x50 um, binding zone 25 um => V_bind = 2.5e-13 m^3.
  // site_density = 4.0e12 => N_sites = 1.0 (1 attached cell saturates all ranks).
  cfg.mucosal_adhesion.site_density_per_m3 = 4.0e12;
  cfg.mucosal_adhesion.k_on_per_s = 1.0;
  cfg.mucosal_adhesion.k_off_per_s = 1.0e-12;
  cfg.mucosal_adhesion.binding_zone_mode = "explicit_depth";
  cfg.mucosal_adhesion.binding_zone_depth_m = 25.0e-6;
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == species::CARBON) {
      chemical.initial_conc = 1.0e3;
      chemical.boundary_conc = 1.0e3;
      chemical.z_gradient_enabled = false;
      chemical.diffusion_enabled = false;
    }
  }

  Simulation sim;
  sim.init(cfg);
  // Two cells straddling the rank 0/1 boundary at x=25 um, separated in z by 20 um.
  // Full-column projected_2d must see the cross-rank neighbor despite dz = 20 um.
  // Cell 201 starts already attached on rank 0 -> global N_att = 1 == N_sites,
  // so cell 202 on rank 1 sees f_free = 0 and must remain detached.
  const Vec3 left_pos = {24.0e-6, 25.0e-6, 10.0e-6};
  const Vec3 right_pos = {26.0e-6, 25.0e-6, 20.0e-6};
  Real reference_biomass = 0.0;
  Real reference_km_carbon = 0.0;
  if (rank == sim.domain().owner_rank(left_pos)) {
    Agent a = Agent::create_default(201, 1, left_pos, 5.0e-4);
    a.flags.mucosal_attached = true;
    sim.agents().push_back(a);
    reference_biomass = a.biomass;
    reference_km_carbon = a.km.km_carbon;
  }
  if (rank == sim.domain().owner_rank(right_pos)) {
    Agent b = Agent::create_default(202, 1, right_pos, 5.0e-4);
    b.flags.mucosal_attached = false;
    sim.agents().push_back(b);
    reference_biomass = b.biomass;
    reference_km_carbon = b.km.km_carbon;
  }
  MPI_Allreduce(MPI_IN_PLACE, &reference_biomass, 1, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &reference_km_carbon, 1, MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);

  sim.step(60.0);

  // Gather (tag, mu_realized, attached) across ranks
  std::array<double, 6> local{-1.0, 0.0, 0.0, -1.0, 0.0, 0.0};
  int slot = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.flags.is_ghost || slot >= 2) continue;
    local[static_cast<size_t>(3 * slot)] = static_cast<double>(agent.identity.tag);
    local[static_cast<size_t>(3 * slot + 1)] = agent.mu_realized;
    local[static_cast<size_t>(3 * slot + 2)] = agent.flags.mucosal_attached ? 1.0 : 0.0;
    ++slot;
  }
  std::vector<double> gathered(24, 0.0);
  MPI_Allgather(local.data(), 6, MPI_DOUBLE, gathered.data(), 6, MPI_DOUBLE,
                MPI_COMM_WORLD);

  const Real probe = cfg.space_limited_growth.probe_radius_m;
  const Real occupied =
      space_limited_growth::projected_cell_area(reference_biomass)
      / (PI * probe * probe);
  const Real expected_factor = space_limited_growth::free_volume_factor(
      occupied, cfg.space_limited_growth.arrest_areal_fraction);
  const Real monod = 1.0e3 / (reference_km_carbon + 1.0e3);
  int found = 0;
  for (size_t i = 0; i < gathered.size(); i += 3) {
    const double tag = gathered[i];
    if (tag != 201.0 && tag != 202.0) continue;
    ++found;
    const Real inferred_factor = gathered[i + 1] / (5.0e-4 * monod);
    assert(std::abs(inferred_factor - expected_factor) < 2.0e-12);
    if (tag == 201.0) assert(gathered[i + 2] == 1.0);
    if (tag == 202.0) assert(gathered[i + 2] == 0.0);
  }
  assert(found == 2);

  if (rank == 0) {
    std::cout << "  test_projected_2d_and_mucosal_adhesion_four_ranks: PASSED\n";
  }
}

void test_reaction_sum_four_ranks() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  DomainConfig domain_cfg;
  domain_cfg.lo = {0.0, 0.0, 0.0};
  domain_cfg.hi = {20e-6, 15e-6, 15e-6};
  domain_cfg.grid_dx = 5e-6;
  domain_cfg.periodic = {true, true, false};
  Domain domain;
  domain.init(domain_cfg);

  ChemicalSpec oxygen;
  oxygen.name = "oxygen";
  oxygen.diff_coeff = 2.1e-9;
  oxygen.retardation = 1.0;
  oxygen.initial_conc = 0.0;
  oxygen.boundary_conc = 1.0;
  oxygen.diffusion_enabled = true;
  ChemicalField chem;
  chem.init(domain, {oxygen});

  const Int reaction_cell = domain.cell_index(1, 1, 1);
  chem.reac(0, reaction_cell) = static_cast<Real>(rank + 1);
  chem.sum_reactions_across_ranks();
  assert(std::abs(chem.reac(0, reaction_cell) - 10.0) < 1e-15);

  chem.conc(0, reaction_cell) += chem.reac(0, reaction_cell);
  chem.apply_diffusion(domain, 60.0);

  Real checksum = 0.0;
  for (Int cell = 0; cell < chem.ncells(); ++cell) {
    checksum += chem.conc(0, cell) * static_cast<Real>(cell + 1);
  }
  Real minimum = 0.0;
  Real maximum = 0.0;
  MPI_Allreduce(&checksum, &minimum, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&checksum, &maximum, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  assert(std::abs(maximum - minimum) < 1e-12);

  if (rank == 0) {
    std::cout << "  test_reaction_sum_four_ranks: PASSED\n";
  }
}

void test_bulk_chemostat_seed_uses_global_owned_mean() {
  require_mpi_ranks(4);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(918273, 0);
  cfg.chemistry_decomposition = "slab";
  cfg.domain.grid_halo_width = 2;
  cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
  cfg.fixes.metabolism.uptake_limit = "none";
  cfg.carbon_bulk_chemostat_mode = true;
  cfg.carbon_initial_conc = 5.0;
  cfg.carbon_boundary_conc = 5.0;
  cfg.culture_dilution_rate = 0.0;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.carbon_maintenance_rate = 0.0;
  cfg.vbf.mucin_liberation = 0.0;
  cfg.vbf.carbon_sink_vmax = 0.0;
  cfg.vbf.agent_carbon_coupling = 0.0;
  cfg.vbf.nutrient_sink = 0.0;
  cfg.enabled_fixes = {"metabolism"};
  for (auto& chemical : cfg.chemicals) {
    if (chemical.name == species::CARBON) {
      chemical.z_gradient_enabled = false;
      chemical.initial_conc = 5.0;
      chemical.boundary_conc = 5.0;
      chemical.bulk_chemostat_mode = true;
    }
  }
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  ChemicalField& chem = sim.chemical_field();
  const Int carbon = chem.find(species::CARBON);
  assert(carbon >= 0);
  assert(chem.slab_mode());

  auto& carbon_values = chem.mutable_species_concentration(carbon);
  for (Int iz = 0; iz < chem.global_nz(); ++iz) {
    for (Int iy = 0; iy < chem.global_ny(); ++iy) {
      for (Int ix = chem.owned_storage_x_begin();
           ix < chem.owned_storage_x_end(); ++ix) {
        const Int cell = (iz * chem.global_ny() + iy) * chem.storage_nx() + ix;
        carbon_values[static_cast<size_t>(cell)] = static_cast<Real>(rank + 1);
      }
    }
  }

  sim.step(60.0);

  // Four equal x-slabs start at 1, 2, 3, and 4 mol/m^3. The first bulk
  // step must count each owned cell once and seed the vessel at mean 2.5.
  for (Int cell = 0; cell < chem.ncells(); ++cell) {
    assert(std::abs(chem.conc(carbon, cell) - 2.5) < 1e-14);
  }

  if (rank == 0) {
    std::cout << "  test_bulk_chemostat_seed_uses_global_owned_mean: PASSED\n";
  }
}

void test_flux_delivery_four_ranks() {
  require_mpi_ranks(4);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  DomainConfig cfg;
  cfg.lo = {0.0, 0.0, 0.0};
  cfg.hi = {80e-6, 20e-6, 20e-6};
  cfg.grid_dx = 5e-6;
  cfg.grid_halo_width = 2;
  Domain domain;
  domain.init(cfg);

  ChemicalSpec spec;
  spec.name = "carbon";
  spec.diff_coeff = 2.1e-9;
  spec.boundary_conc = 1.0;
  spec.diffusion_enabled = true;
  spec.epithelial_boundary_mode = EpithelialBoundaryMode::Flux;
  spec.epithelial_flux = 1.0e-10;
  ChemicalField chem;
  chem.init(domain, {spec}, "slab");
  chem.apply_diffusion(domain, 2.0);
  chem.flux_accounting().commit_boundary_and_reaction_step();
  chem.flux_accounting().close_interval();

  const Real local_exchange =
      chem.flux_accounting().boundary_cumulative.front();
  Real global_exchange = 0.0;
  MPI_Allreduce(&local_exchange, &global_exchange, 1, MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  const Real expected = spec.epithelial_flux * domain.nx() * domain.ny()
      * domain.dx_x() * domain.dx_y() * 2.0;
  assert(std::abs(global_exchange - expected) < 1.0e-24);
  if (rank == 0) {
    std::cout << "  test_flux_delivery_four_ranks: PASSED\n";
  }
}

void test_init_population_partitioned_four_ranks() {
  require_mpi_ranks(4);

  SimulationConfig cfg = make_mpi_config(4404, 80);
  Simulation sim;
  sim.init(cfg);

  assert(sim.global_agent_count() == 80);

  for (const Agent& a : sim.agents()) {
    assert(sim.domain().is_local(a.x));
    assert(a.identity.owner_rank == sim.domain().rank());
  }

  auto tags = gather_live_tags_flat(sim);
  assert(static_cast<Int>(tags.size()) == sim.global_agent_count());
  assert_unique_tags(tags);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    std::cout << "  test_init_population_partitioned_four_ranks: PASSED\n";
  }
}

void test_migration_across_four_ranks() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(4404, 80);
  cfg.advection.distal_transit_time = 1e12;
  Simulation sim;
  sim.init(cfg);

  assert(sim.global_agent_count() == 80);

  Real moved_x = 0.0;
  if (rank == 0) {
    for (Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD) {
        moved_x = sim.domain().local_hi_x() + 10e-6;
        a.x[0] = moved_x;
        a.x[1] = 50e-6;
        a.x[2] = 25e-6;
        a.mu_realized = a.mu_max;
        break;
      }
    }
  }
  MPI_Bcast(&moved_x, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  assert(moved_x > 0.0);

  sim.step(cfg.time.bio_dt);
  assert_unique_tags(gather_live_tags_flat(sim));

  int found_on_rank1 = 0;
  if (rank == 1) {
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD &&
          std::abs(a.x[0] - moved_x) < 2e-6) {
        found_on_rank1 = 1;
        break;
      }
    }
  }
  int global_found = 0;
  MPI_Allreduce(&found_on_rank1, &global_found, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  assert(global_found == 1);

  if (rank == 0) {
    std::cout << "  test_migration_across_four_ranks: PASSED\n";
  }
}

void test_multirank_simulation_steps_four_ranks() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(4404, 80);
  cfg.time.total_time = 120.0;
  Simulation sim;
  sim.init(cfg);

  const Int initial_global = sim.global_agent_count();
  sim.run();

  assert(sim.global_agent_count() > 0);
  assert(sim.global_agent_count() <= initial_global);
  assert_unique_tags(gather_live_tags_flat(sim));

  if (rank == 0) {
    std::cout << "  test_multirank_simulation_steps_four_ranks: PASSED"
              << " (global_agents=" << sim.global_agent_count() << ")\n";
  }
}

// Production configs default to periodic x. With np>2 that forms a neighbor
// ring; sequential Sendrecv(lo)/Sendrecv(hi) deadlocks. This test guards the
// non-blocking exchange path used by gut_ibm campaign runs.
void test_periodic_x_ring_four_ranks() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(4404, 80);
  cfg.domain.periodic = {true, true, false};
  cfg.time.total_time = 120.0;
  cfg.advection.distal_transit_time = 1e12;
  Simulation sim;
  sim.init(cfg);

  assert(!sim.domain().neighbors_collapsed());
  assert(sim.domain().rank_lo() == (rank + 3) % 4);
  assert(sim.domain().rank_hi() == (rank + 1) % 4);

  const Int initial_global = sim.global_agent_count();
  sim.run();

  assert(sim.global_agent_count() > 0);
  assert(sim.global_agent_count() <= initial_global);
  assert_unique_tags(gather_live_tags_flat(sim));

  if (rank == 0) {
    std::cout << "  test_periodic_x_ring_four_ranks: PASSED"
              << " (global_agents=" << sim.global_agent_count() << ")\n";
  }
}

void test_cross_boundary_conjugation_four_ranks() {
  require_mpi_ranks(4);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  SimulationConfig cfg = make_mpi_config(4404, 0);
  cfg.enabled_fixes = {"conjugation"};
  cfg.advection.distal_transit_time = 1e12;
  cfg.fixes.conjugation.pili_heterogeneity = false;
  cfg.fixes.conjugation.pili_length = 4.0e-6;
  cfg.fixes.conjugation.base_transfer_rate = 1.0e6;

  Simulation sim;
  sim.init(cfg);

  const std::array<std::pair<Real, Real>, 4> pairs = {{
      {24e-6, 26e-6},
      {49e-6, 51e-6},
      {74e-6, 76e-6},
      {10e-6, 12e-6},
  }};
  for (const auto& [donor_x, recipient_x] : pairs) {
    if (const Vec3 donor_pos = {donor_x, 50e-6, 25e-6};
        sim.domain().is_local(donor_pos)) {
      Agent donor = Agent::create_default(
          sim.agents().next_tag(), 1, donor_pos, 5e-4);
      Int ix;
      Int iy;
      Int iz;
      sim.domain().pos_to_grid(donor.x, ix, iy, iz);
      donor.grid_cell = sim.domain().cell_index(ix, iy, iz);
      donor.identity.owner_rank = sim.domain().rank();
      donor.genome.bi_loci.push_back(PlasmidLibrary::colicin_B());
      donor.genome.has_conjugative_plasmid = true;
      sim.agents().push_back(std::move(donor));
    }

    const Vec3 recipient_pos = {recipient_x, 50e-6, 25e-6};
    if (sim.domain().is_local(recipient_pos)) {
      Agent recipient = Agent::create_default(
          sim.agents().next_tag(), 2, recipient_pos, 5e-4);
      Int ix;
      Int iy;
      Int iz;
      sim.domain().pos_to_grid(recipient.x, ix, iy, iz);
      recipient.grid_cell = sim.domain().cell_index(ix, iy, iz);
      recipient.identity.owner_rank = sim.domain().rank();
      sim.agents().push_back(std::move(recipient));
    }
  }

  sim.step(cfg.time.bio_dt);

  const Int local_transfers = sim.step_events().conjugation_transfers;
  Int global_transfers = 0;
  MPI_Allreduce(&local_transfers, &global_transfers, 1, MPI_INT,
                MPI_SUM, MPI_COMM_WORLD);

  Int local_acquisitions = 0;
  for (const Agent& agent : sim.agents()) {
    if (agent.flags.is_ghost || agent.state == PhenoState::DEAD) continue;
    if (agent.identity.type == 2 && !agent.genome.bi_loci.empty()) {
      ++local_acquisitions;
    }
  }
  Int global_acquisitions = 0;
  MPI_Allreduce(&local_acquisitions, &global_acquisitions, 1, MPI_INT,
                MPI_SUM, MPI_COMM_WORLD);

  Int local_hgt_events = 0;
  for (const LineageEvent& event : sim.lineage_tracker().events()) {
    if (event.type == LineageEvent::Type::HGT) ++local_hgt_events;
  }
  Int global_hgt_events = 0;
  MPI_Allreduce(&local_hgt_events, &global_hgt_events, 1, MPI_INT,
                MPI_SUM, MPI_COMM_WORLD);

  if (rank == 0) {
    std::cout << "  test_cross_boundary_conjugation_four_ranks: observed"
              << " (transfers=" << global_transfers
              << ", acquisitions=" << global_acquisitions
              << ", hgt_events=" << global_hgt_events << ")\n";
  }

  assert((global_transfers == 4)
         && "cross-boundary conjugation transfer count mismatch");
  assert((global_acquisitions == 4)
         && "cross-boundary conjugation acquisition count mismatch");
  assert((global_hgt_events == 4)
         && "cross-boundary conjugation HGT event count mismatch");

  if (rank == 0) {
    std::cout << "  test_cross_boundary_conjugation_four_ranks: PASSED"
              << " (transfers=" << global_transfers
              << ", acquisitions=" << global_acquisitions
              << ", hgt_events=" << global_hgt_events << ")\n";
  }
}

#endif  // GUTIBM_MPI

}  // namespace

int main(int argc, char** argv) {
#ifdef GUTIBM_MPI
  MPI_Init(&argc, &argv);

  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    std::cout << "=== MPI Four-Rank Tests (np=4) ===\n";
  }

  test_four_rank_slab_decomposition();
  test_space_limited_growth_rank_boundary_ownership();
  test_projected_2d_and_mucosal_adhesion_four_ranks();
  test_reaction_sum_four_ranks();
  test_bulk_chemostat_seed_uses_global_owned_mean();
  test_flux_delivery_four_ranks();
  test_init_population_partitioned_four_ranks();
  test_migration_across_four_ranks();
  test_multirank_simulation_steps_four_ranks();
  test_periodic_x_ring_four_ranks();
  test_cross_boundary_conjugation_four_ranks();

  if (rank == 0) {
    std::cout << "All MPI four-rank tests passed.\n";
  }

  MPI_Finalize();
#else
  (void)argc;
  (void)argv;
  std::cout << "MPI disabled at build time — skipping four-rank tests.\n";
#endif
  return 0;
}
