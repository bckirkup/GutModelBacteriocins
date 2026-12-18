/* -----------------------------------------------------------------------
   GutIBM – PR-A1 Layer-1 O2 positivity, continuum parity, dual-zone mucus
   steric barrier, and Track D anoxic carbon zero-regression tests.
   ----------------------------------------------------------------------- */

#include "chemical_field.h"
#include "config_json.h"
#include "domain.h"
#include "fix_motility.h"
#include "input_parser.h"
#include "oxygen_presets.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

constexpr Real kMmHgPerMolM3 = 42.0 / oxygen_presets::tissue_conc;

void require(bool condition, const char* message) {
  if (condition) return;
  std::cerr << "FAIL: " << message << "\n";
  std::exit(1);
}

Real total_species_mass(const ChemicalField& chem, const Domain& domain,
                        Int spec) {
  Real mass = 0.0;
  const Real cell_volume = domain.cell_volume();
  for (Int cell = 0; cell < chem.global_ncells(); ++cell) {
    if (!chem.owns_global_cell(cell)) continue;
    mass += chem.conc_global(spec, cell) * cell_volume;
  }
  return mass;
}

Real min_species_conc(const ChemicalField& chem, Int spec) {
  Real min_val = std::numeric_limits<Real>::infinity();
  for (Int cell = 0; cell < chem.global_ncells(); ++cell) {
    if (!chem.owns_global_cell(cell)) continue;
    min_val = std::min(min_val, chem.conc_global(spec, cell));
  }
  return min_val;
}

Real mean_z_plane_conc(const ChemicalField& chem, const Domain& domain,
                       Int spec, Int iz) {
  Real sum = 0.0;
  Int count = 0;
  for (Int iy = 0; iy < domain.ny(); ++iy) {
    for (Int ix = 0; ix < domain.nx(); ++ix) {
      sum += chem.conc_global(spec, domain.cell_index(ix, iy, iz));
      ++count;
    }
  }
  return count > 0 ? sum / static_cast<Real>(count) : 0.0;
}

struct SpeciesBalanceSummary {
  Real boundary = 0.0;
  Real uptake = 0.0;
  Real maintenance = 0.0;
  Real vbf_sink = 0.0;
  Real clip = 0.0;
  Real neg_events = 0.0;
  Real residual = 0.0;
  Real scale = 0.0;
};

SpeciesBalanceSummary compute_species_balance(
    const Simulation& sim, Int spec, Real init_mass) {
  const auto& flux = sim.chemical_field().flux_accounting();
  const auto idx = static_cast<size_t>(spec);
  const Real final_mass =
      total_species_mass(sim.chemical_field(), sim.domain(), spec);
  SpeciesBalanceSummary s;
  s.boundary = flux.boundary_cumulative[idx] + flux.boundary_interval[idx];
  s.uptake = flux.agent_uptake_cumulative[idx] + flux.agent_uptake_interval[idx];
  s.maintenance = flux.maintenance_cumulative[idx] + flux.maintenance_interval[idx];
  s.vbf_sink = flux.vbf_sink_cumulative[idx] + flux.vbf_sink_interval[idx];
  s.clip = flux.reaction_clip_cumulative[idx] + flux.reaction_clip_interval[idx];
  s.neg_events = flux.negative_delivery_events_cumulative[idx]
      + flux.negative_delivery_events_interval[idx];
  s.residual = (final_mass - init_mass)
      - (s.boundary - s.uptake - s.maintenance - s.vbf_sink + s.clip);
  s.scale = std::abs(init_mass) + std::abs(final_mass) + std::abs(s.boundary)
      + std::abs(s.uptake) + std::abs(s.maintenance) + std::abs(s.vbf_sink)
      + 1.0e-30;
  return s;
}

SimulationConfig make_common_config(Real lx, Real ly, Real lz, Real dx,
                                    uint64_t seed) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {lx, ly, lz};
  cfg.domain.grid_dx = dx;
  cfg.domain.hash_cell_size = std::max(dx, 10.0e-6);
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 1800.0;
  cfg.time.output_interval = 1800.0;
  cfg.seed = seed;
  cfg.hdf5.enabled = false;
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.distal_length = 1.0e-3;
  cfg.advection.mucus_thickness = lz;
  cfg.advection.peristaltic_enabled = false;
  cfg.vbf.mucin_liberation = 0.0;
  cfg.vbf.carbon_sink_vmax = 0.0;
  cfg.vbf.nutrient_sink = 0.0;
  cfg.mucus_dualzone.enabled = false;
  cfg.enabled_fixes = {"metabolism"};
  cfg.cell_bio.motility.enabled = false;
  cfg.initial_strains.clear();
  require(InputParser::apply_flat_key(cfg, "uptake_limit", "delivery"),
          "failed to apply uptake_limit=delivery");
  require(InputParser::apply_flat_key(cfg, "delivery_far_field_radius", "0.0"),
          "failed to set delivery_far_field_radius");
  require(InputParser::apply_flat_key(cfg, "carbon_z_gradient", "false"),
          "failed to disable carbon_z_gradient");
  return cfg;
}

void set_species_initial_conc(SimulationConfig& cfg, std::string_view name,
                              Real conc) {
  for (ChemicalSpec& sp : cfg.chemicals) {
    if (sp.name == name) sp.initial_conc = conc;
  }
}

SimulationConfig make_base_stiff_o2_config(Real lx, Real ly, Real lz, Real dx,
                                           uint64_t seed) {
  SimulationConfig cfg = make_common_config(lx, ly, lz, dx, seed);
  require(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                      "tissue_robin_healthy_150um"),
          "failed to apply tissue_robin_healthy_150um preset");
  require(InputParser::apply_flat_key(cfg, "carbon_epithelial_boundary", "flux"),
          "failed to set carbon_epithelial_boundary");
  require(InputParser::apply_flat_key(cfg, "carbon_epithelial_flux", "2.0e-6"),
          "failed to set carbon_epithelial_flux");
  InputParser::finalize_config(cfg);
  set_species_initial_conc(cfg, species::CARBON, 1.0e-2);
  set_species_initial_conc(cfg, species::OXYGEN, 0.0);
  return cfg;
}

Agent make_test_agent(AgentPool& agents, Vec3 pos, uint64_t lineage) {
  Agent agent = Agent::create_default(agents.next_tag(), 0, pos, 5.0e-4);
  agent.genome.lineage_id = lineage;
  return agent;
}

void run_overlapping_agents_case(const char* label, Real lz, Real dx) {
  SimulationConfig cfg =
      make_base_stiff_o2_config(20.0e-6, 20.0e-6, lz, dx, 20260101ULL);
  Simulation sim;
  sim.init(cfg);

  for (int i = 0; i < 2; ++i) {
    sim.agents().push_back(make_test_agent(
        sim.agents(), {10.0e-6, 10.0e-6, 0.5 * dx},
        static_cast<uint64_t>(i + 1)));
  }

  const Int i_o2 = sim.chemical_field().find(species::OXYGEN);
  require(i_o2 >= 0, "oxygen species missing");
  const Real init_o2 =
      total_species_mass(sim.chemical_field(), sim.domain(), i_o2);

  for (int step = 0; step < 30; ++step) {
    sim.step(cfg.time.bio_dt);
    require(min_species_conc(sim.chemical_field(), i_o2) >= 0.0,
            "negative oxygen concentration detected after step");
  }

  const SpeciesBalanceSummary bal = compute_species_balance(sim, i_o2, init_o2);
  std::cout << "  [" << label << "] neg_o2_excursions="
            << sim.negative_o2_excursions()
            << " min_o2=" << min_species_conc(sim.chemical_field(), i_o2)
            << " uptake+maint=" << (bal.uptake + bal.maintenance)
            << " rel_residual=" << (std::abs(bal.residual) / bal.scale) << "\n";

  require(sim.negative_o2_excursions() == 0,
          "negative_o2_excursions must be 0");
  require(bal.neg_events == 0.0, "negative_delivery_events must be 0");
  require(bal.clip == 0.0, "oxygen reaction_clip must be 0");
  require((bal.uptake + bal.maintenance) > 0.0,
          "overlapping agents must consume positive O2");
  require(std::abs(bal.residual) <= 1.0e-10 * bal.scale,
          "oxygen global mass balance closure exceeded tolerance");
}

void test_zero_negative_o2_excursions_2um_and_4um() {
  std::cout << "Running ZeroNegativeO2Excursions_2um_and_4um...\n";
  run_overlapping_agents_case("60um_dx2um", 60.0e-6, 2.0e-6);
  run_overlapping_agents_case("60um_dx4um", 60.0e-6, 4.0e-6);
  run_overlapping_agents_case("150um_dx4um", 150.0e-6, 4.0e-6);
  std::cout << "PASS: ZeroNegativeO2Excursions_2um_and_4um\n";
}

void test_continuum_apical_po2_parity_150um() {
  std::cout << "Running ContinuumApicalPO2Parity_150um...\n";
  SimulationConfig cfg =
      make_base_stiff_o2_config(12.0e-6, 12.0e-6, 150.0e-6, 4.0e-6, 20260102ULL);
  Simulation sim;
  sim.init(cfg);

  const Int i_o2 = sim.chemical_field().find(species::OXYGEN);
  require(i_o2 >= 0, "oxygen species missing");
  for (int step = 0; step < 60; ++step) {
    sim.step(cfg.time.bio_dt);
  }

  const Real po2_apical =
      mean_z_plane_conc(sim.chemical_field(), sim.domain(), i_o2, 0)
      * kMmHgPerMolM3;
  const Real po2_top =
      mean_z_plane_conc(sim.chemical_field(), sim.domain(), i_o2,
                        sim.domain().nz() - 1)
      * kMmHgPerMolM3;

  std::cout << "  150um parity: pO2(z=0)=" << po2_apical
            << " mmHg (target 14.61), pO2(z=150um)=" << po2_top
            << " mmHg (target 9.22), neg_o2_excursions="
            << sim.negative_o2_excursions() << "\n";

  require(sim.negative_o2_excursions() == 0,
          "continuum parity must have 0 negative O2 excursions");
  require(std::abs(po2_apical - 14.61) < 0.35,
          "apical pO2 at z=0 deviated from continuum 14.61 mmHg by >= 0.35");
  require(std::abs(po2_top - 9.22) < 0.35,
          "top pO2 at z=150um deviated from continuum 9.22 mmHg by >= 0.35");
  std::cout << "PASS: ContinuumApicalPO2Parity_150um\n";
}

struct DualZoneMetrics {
  Int n_inner = 0;
  Int n_outer = 0;
  Real outer_to_inner_density_ratio = 0.0;
  uint64_t negative_o2_excursions = 0;
};

DualZoneMetrics run_dualzone_arm(Real inner_penetration, uint64_t seed) {
  const std::string json = std::format(
      R"({{
    "domain_x": 32.0e-6,
    "domain_y": 32.0e-6,
    "domain_z": 150.0e-6,
    "grid_dx": 4.0e-6,
    "hash_cell_size": 10.0e-6,
    "bio_dt": 60.0,
    "total_time": 86400.0,
    "output_interval": 86400.0,
    "seed": {},
    "hdf5_enabled": false,
    "radial_turnover": 43200.0,
    "distal_transit": 1.0e20,
    "distal_length": 1.0e-3,
    "mucus_thickness": 150.0e-6,
    "peristaltic_enabled": false,
    "vbf_mucin_liberation": 0.0,
    "vbf_carbon_sink_vmax": 0.0,
    "vbf_nutrient_sink": 0.0,
    "oxygen.preset": "tissue_robin_healthy_150um",
    "carbon_z_gradient": false,
    "carbon_epithelial_boundary": "flux",
    "carbon_epithelial_flux": 5.0e-9,
    "uptake_limit": "delivery",
    "delivery_far_field_radius": 0.0,
    "mucus_dualzone": {{
      "enabled": true,
      "inner_thickness_m": 100.0e-6,
      "inner_penetration": {},
      "outer_radial_turnover_per_s": 4.6296296296e-5,
      "lumen_top_carbon_robin": true,
      "lumen_top_carbon_conc_mol_m3": 5.0e-2,
      "lumen_top_carbon_transfer_m_per_s": 2.0e-6
    }},
    "motility.enabled": true,
    "motility.swim_speed": 2.0e-6,
    "motility.run_mean_duration": 1.0,
    "motility.chemotaxis_enabled": false,
    "fixes": ["metabolism", "mechanics", "motility"]
  }})",
      seed, inner_penetration);

  SimulationConfig cfg = InputParser::default_config();
  require(ConfigJson::parse_document(cfg, json),
          "ConfigJson::parse_document failed for dual-zone arm");
  cfg.initial_strains.clear();
  InputParser::finalize_config(cfg);
  set_species_initial_conc(cfg, species::CARBON, 1.0e-2);
  set_species_initial_conc(cfg, species::OXYGEN, 1.0e-2);

  Simulation sim;
  sim.init(cfg);

  RNG seed_rng(seed ^ 0x5A5A5A5AULL);
  for (int i = 0; i < 24; ++i) {
    const Real x = 4.0e-6 + 6.0e-6 * static_cast<Real>(i % 4);
    const Real y = 4.0e-6 + 5.0e-6 * static_cast<Real>((i / 4) % 6);
    const Real z = 104.0e-6 + 1.6e-6 * static_cast<Real>(i);
    Agent a = make_test_agent(sim.agents(), {x, y, z},
                              static_cast<uint64_t>(i + 1));
    FixMotility::init_agent_motility(a, cfg.cell_bio.motility, seed_rng);
    sim.agents().push_back(std::move(a));
  }

  for (int step = 0; step < 1440; ++step) {
    sim.step(cfg.time.bio_dt);
  }

  const Real z_barrier =
      cfg.domain.lo[2] + cfg.mucus_dualzone.inner_thickness_m;
  DualZoneMetrics m;
  m.negative_o2_excursions = sim.negative_o2_excursions();
  for (const Agent& a : sim.agents()) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.x[2] < z_barrier) {
      ++m.n_inner;
    } else {
      ++m.n_outer;
    }
  }
  const Real inner_um = cfg.mucus_dualzone.inner_thickness_m * 1.0e6;
  const Real outer_um = (cfg.domain.hi[2] - z_barrier) * 1.0e6;
  const Real rho_inner = static_cast<Real>(m.n_inner) / inner_um;
  const Real rho_outer = static_cast<Real>(m.n_outer) / outer_um;
  m.outer_to_inner_density_ratio = rho_inner > 0.0 ? rho_outer / rho_inner : 0.0;
  return m;
}

void test_dualzone_150um_steric_survival() {
  std::cout << "Running DualZone150umStericSurvival...\n";
  const DualZoneMetrics wt = run_dualzone_arm(0.05, 20260201ULL);
  const DualZoneMetrics def = run_dualzone_arm(0.80, 20260201ULL);

  std::cout << "  WT (alpha_in=0.05): n_outer=" << wt.n_outer
            << " n_inner=" << wt.n_inner
            << " outer/inner_vol_ratio=" << wt.outer_to_inner_density_ratio
            << " neg_o2=" << wt.negative_o2_excursions << "\n";
  std::cout << "  Defective (alpha_in=0.80): n_outer=" << def.n_outer
            << " n_inner=" << def.n_inner
            << " outer/inner_vol_ratio=" << def.outer_to_inner_density_ratio
            << " neg_o2=" << def.negative_o2_excursions << "\n";

  require(wt.negative_o2_excursions == 0,
          "WT dual-zone must have 0 negative O2 excursions");
  require(def.negative_o2_excursions == 0,
          "barrier-defective dual-zone must have 0 negative O2 excursions");
  require(wt.n_outer > 0 && wt.n_inner > 0,
          "WT dual-zone must populate both outer and inner strata");
  require(def.n_outer > 0 && def.n_inner > 0,
          "barrier-defective dual-zone must populate both strata");
  require(wt.outer_to_inner_density_ratio
              > def.outer_to_inner_density_ratio * 1.15,
          "WT steric barrier must maintain higher outer/inner density ratio "
          "than barrier-defective");
  std::cout << "PASS: DualZone150umStericSurvival\n";
}

void run_track_d_anoxic_case(const char* label, const char* carbon_mode_name) {
  SimulationConfig cfg =
      make_common_config(24.0e-6, 24.0e-6, 60.0e-6, 4.0e-6, 20260301ULL);
  require(InputParser::apply_flat_key(cfg, "oxygen.preset", "o2_off"),
          "failed to set o2_off");
  require(InputParser::apply_flat_key(cfg, "carbon_epithelial_boundary",
                                      carbon_mode_name),
          "failed to set carbon_epithelial_boundary");
  if (std::string_view(carbon_mode_name) == "flux") {
    require(InputParser::apply_flat_key(cfg, "carbon_epithelial_flux", "1.0e-6"),
            "failed to set carbon_epithelial_flux");
  } else {
    require(InputParser::apply_flat_key(cfg, "carbon_boundary_conc", "5.0e-3"),
            "failed to set carbon_boundary_conc");
    require(InputParser::apply_flat_key(cfg, "carbon_epithelial_transfer_coeff",
                                        "2.0e-6"),
            "failed to set carbon_epithelial_transfer_coeff");
  }
  require(InputParser::apply_flat_key(cfg, "carbon_maintenance_rate", "0.0"),
          "failed to set carbon_maintenance_rate");

  InputParser::finalize_config(cfg);
  set_species_initial_conc(cfg, species::CARBON, 5.0e-3);

  Simulation sim;
  sim.init(cfg);
  for (int i = 0; i < 4; ++i) {
    sim.agents().push_back(make_test_agent(
        sim.agents(), {6.0e-6 + 4.0e-6 * static_cast<Real>(i), 12.0e-6, 12.0e-6},
        static_cast<uint64_t>(i + 1)));
  }

  auto sum_biomass = [&]() {
    Real total = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
        total += a.biomass;
      }
    }
    return total;
  };

  const Int i_carbon = sim.chemical_field().find(species::CARBON);
  require(i_carbon >= 0, "carbon species missing");
  const Real init_carbon =
      total_species_mass(sim.chemical_field(), sim.domain(), i_carbon);
  const Real init_biomass = sum_biomass();

  for (int step = 0; step < 30; ++step) {
    sim.step(cfg.time.bio_dt);
  }

  const SpeciesBalanceSummary bal =
      compute_species_balance(sim, i_carbon, init_carbon);
  const Real delta_biomass = sum_biomass() - init_biomass;
  const Real expected_carbon = delta_biomass * cfg.fixes.metabolism.yield_carbon;
  const Real stoich_rel_err = expected_carbon > 0.0
      ? std::abs(bal.uptake - expected_carbon) / expected_carbon : 0.0;

  std::cout << "  [" << label << "] clip=" << bal.clip
            << " rel_residual=" << (std::abs(bal.residual) / bal.scale)
            << " stoich_rel_err=" << stoich_rel_err
            << " delta_biomass=" << delta_biomass << "\n";

  require(sim.negative_o2_excursions() == 0,
          "anoxic Track D run must have 0 negative O2 excursions");
  require(bal.clip == 0.0, "Track D anoxic carbon reaction_clip_mass must be 0.0");
  require(delta_biomass > 0.0 && bal.uptake > 0.0,
          "Track D anoxic agents must grow and consume carbon");
  require(std::abs(bal.residual) <= 1.0e-10 * bal.scale,
          "Track D anoxic carbon mass balance closure failed");
  require(stoich_rel_err <= 1.0e-6,
          "Track D anoxic carbon stoichiometry deviated from yield_carbon");
}

void test_track_d_anoxic_carbon_zero_regression() {
  std::cout << "Running TrackD_AnoxicCarbonZeroRegression...\n";
  run_track_d_anoxic_case("anoxic_flux", "flux");
  run_track_d_anoxic_case("anoxic_robin", "robin");
  std::cout << "PASS: TrackD_AnoxicCarbonZeroRegression\n";
}

}  // namespace

int main() {
  test_zero_negative_o2_excursions_2um_and_4um();
  test_continuum_apical_po2_parity_150um();
  test_dualzone_150um_steric_survival();
  test_track_d_anoxic_carbon_zero_regression();
  std::cout << "ALL PR-A1 LAYER-1 O2 POSITIVITY & DUAL-ZONE TESTS PASSED\n";
  return 0;
}
