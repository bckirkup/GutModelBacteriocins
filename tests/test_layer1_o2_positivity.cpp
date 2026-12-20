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

SimulationConfig make_preset_stiff_o2_config(const char* preset_name, Real lx,
                                             Real ly, Real lz, Real dx,
                                             uint64_t seed) {
  SimulationConfig cfg = make_common_config(lx, ly, lz, dx, seed);
  require(InputParser::apply_flat_key(cfg, "oxygen.preset", preset_name),
          "failed to apply oxygen preset");
  require(InputParser::apply_flat_key(cfg, "carbon_epithelial_boundary", "flux"),
          "failed to set carbon_epithelial_boundary");
  require(InputParser::apply_flat_key(cfg, "carbon_epithelial_flux", "2.0e-6"),
          "failed to set carbon_epithelial_flux");
  InputParser::finalize_config(cfg);
  set_species_initial_conc(cfg, species::CARBON, 1.0e-2);
  set_species_initial_conc(cfg, species::OXYGEN, 0.0);
  return cfg;
}

SimulationConfig make_base_stiff_o2_config(Real lx, Real ly, Real lz, Real dx,
                                           uint64_t seed) {
  return make_preset_stiff_o2_config("tissue_robin_healthy_150um", lx, ly, lz,
                                     dx, seed);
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

struct DtnParityCase {
  const char* label;
  Real dx;
  Int expected_nz;
  bool face_extrapolated;
  Real target_apical_mmhg;
  Real target_top_mmhg;
};

void run_dtn_parity_case(const DtnParityCase& tc) {
  SimulationConfig cfg = make_preset_stiff_o2_config(
      "tissue_robin_healthy_dtn", 3.0 * tc.dx, 3.0 * tc.dx, 150.0e-6, tc.dx,
      20260102ULL);
  require(InputParser::apply_flat_key(
              cfg, "oxygen.robin_face_extrapolated",
              tc.face_extrapolated ? "true" : "false"),
          "failed to set oxygen.robin_face_extrapolated");
  InputParser::finalize_config(cfg);
  set_species_initial_conc(cfg, species::OXYGEN, 0.0);

  Simulation sim;
  sim.init(cfg);
  require(sim.domain().nz() == tc.expected_nz,
          "Domain::init nz did not match expected discretization");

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

  std::cout << "  [" << tc.label << "] nz=" << sim.domain().nz()
            << " pO2(cell[0])=" << po2_apical
            << " mmHg (target " << tc.target_apical_mmhg
            << "), pO2(cell[nz-1])=" << po2_top
            << " mmHg (target " << tc.target_top_mmhg
            << "), neg_o2=" << sim.negative_o2_excursions() << "\n";

  require(sim.negative_o2_excursions() == 0,
          "continuum parity must have 0 negative O2 excursions");
  require(std::abs(po2_apical - tc.target_apical_mmhg) <= 0.25,
          "apical pO2 cell[0] deviated from DtN reference by > 0.25 mmHg");
  require(std::abs(po2_top - tc.target_top_mmhg) <= 0.10,
          "top pO2 cell[nz-1] deviated from DtN reference by > 0.10 mmHg");
  require(po2_top <= 1.0,
          "top pO2 cell[nz-1] must be <= 1.0 mmHg under healthy DtN preset");
}

void test_continuum_apical_po2_parity_150um() {
  std::cout << "Running ContinuumApicalPO2Parity_150um...\n";
  run_dtn_parity_case({"dx4um_face_extrap", 4.0e-6, 38, true, 7.0070, 0.9088});
  run_dtn_parity_case({"dx4um_cell_center", 4.0e-6, 38, false, 7.0378, 0.9009});
  run_dtn_parity_case({"dx5um_face_extrap", 5.0e-6, 30, true, 6.9585, 0.9407});
  run_dtn_parity_case({"dx5um_cell_center", 5.0e-6, 30, false, 6.9966, 0.9307});
  std::cout << "PASS: ContinuumApicalPO2Parity_150um\n";
}

std::vector<Real> run_dtn_z_profile_mmhg(const char* preset_name, Real lz,
                                         Real dx, int steps) {
  SimulationConfig cfg = make_preset_stiff_o2_config(
      preset_name, 3.0 * dx, 3.0 * dx, lz, dx, 20260103ULL);
  Simulation sim;
  sim.init(cfg);
  const Int i_o2 = sim.chemical_field().find(species::OXYGEN);
  require(i_o2 >= 0, "oxygen species missing");
  for (int step = 0; step < steps; ++step) {
    sim.step(cfg.time.bio_dt);
  }
  require(sim.negative_o2_excursions() == 0,
          "DtN profile run must have 0 negative O2 excursions");
  std::vector<Real> profile(static_cast<size_t>(sim.domain().nz()), 0.0);
  for (Int iz = 0; iz < sim.domain().nz(); ++iz) {
    profile[static_cast<size_t>(iz)] =
        mean_z_plane_conc(sim.chemical_field(), sim.domain(), i_o2, iz)
        * kMmHgPerMolM3;
  }
  return profile;
}

void test_domain_height_invariance_dtn_60_150_500um() {
  std::cout << "Running DomainHeightInvariance_DtN_60_150_500um...\n";
  constexpr Real dx = 5.0e-6;
  const std::vector<Real> p60 =
      run_dtn_z_profile_mmhg("tissue_robin_healthy_dtn", 60.0e-6, dx, 60);
  const std::vector<Real> p150 =
      run_dtn_z_profile_mmhg("tissue_robin_healthy_dtn", 150.0e-6, dx, 60);
  const std::vector<Real> p500 =
      run_dtn_z_profile_mmhg("tissue_robin_healthy_dtn", 500.0e-6, dx, 60);
  require(p60.size() == 12 && p150.size() == 30 && p500.size() == 100,
          "expected exact integer nz = 12, 30, 100 at dx = 5 um");

  auto max_rel_err = [](const std::vector<Real>& a,
                        const std::vector<Real>& b) {
    const size_t n = std::min(a.size(), b.size());
    Real worst = 0.0;
    for (size_t i = 0; i < n; ++i) {
      const Real denom = std::max(std::abs(b[i]), 1.0e-12);
      worst = std::max(worst, std::abs(a[i] - b[i]) / denom);
    }
    return worst;
  };
  const Real err_60_150 = max_rel_err(p60, p150);
  const Real err_60_500 = max_rel_err(p60, p500);
  const Real err_150_500 = max_rel_err(p150, p500);
  // Cell centers around z = 200 um: iz=39 (197.5 um) and iz=40 (202.5 um).
  const Real po2_200um = 0.5 * (p500[39] + p500[40]);

  std::cout << "  max_rel_err(60 vs 150)=" << (err_60_150 * 100.0)
            << "%, (60 vs 500)=" << (err_60_500 * 100.0)
            << "%, (150 vs 500)=" << (err_150_500 * 100.0)
            << "%, pO2(200um)=" << po2_200um << " mmHg\n";

  require(err_60_150 <= 0.02,
          "DtN 60um vs 150um overlapping z-plane relative error > 2.0%");
  require(err_60_500 <= 0.02,
          "DtN 60um vs 500um overlapping z-plane relative error > 2.0%");
  require(err_150_500 <= 0.02,
          "DtN 150um vs 500um overlapping z-plane relative error > 2.0%");
  require(po2_200um < 1.0,
          "pO2(200 um) on 500 um healthy DtN domain must be < 1.0 mmHg");
  std::cout << "PASS: DomainHeightInvariance_DtN_60_150_500um\n";
}

void test_dysbiosis_outer_mucus_elevation_dtn() {
  std::cout << "Running DysbiosisOuterMucusElevation_DtN...\n";
  constexpr Real dx = 5.0e-6;
  const std::vector<Real> healthy =
      run_dtn_z_profile_mmhg("tissue_robin_healthy_dtn", 150.0e-6, dx, 60);
  const std::vector<Real> antibiotic =
      run_dtn_z_profile_mmhg("tissue_robin_antibiotic_dtn", 150.0e-6, dx, 60);
  const std::vector<Real> inflamed =
      run_dtn_z_profile_mmhg("tissue_robin_inflamed_dtn", 150.0e-6, dx, 60);

  auto mean_outer = [](const std::vector<Real>& prof) {
    // 100..150 um at dx = 5 um corresponds to iz = 20..29 (10 cells).
    Real sum = 0.0;
    for (size_t iz = 20; iz < 30; ++iz) {
      sum += prof[iz];
    }
    return sum / 10.0;
  };
  const Real mean_h = mean_outer(healthy);
  const Real mean_abx = mean_outer(antibiotic);
  const Real mean_inf = mean_outer(inflamed);
  const Real ratio_abx = mean_abx / mean_h;
  const Real ratio_inf = mean_inf / mean_h;

  std::cout << "  outer[100..150um] healthy=" << mean_h
            << " mmHg, antibiotic=" << mean_abx << " (" << ratio_abx
            << "x), inflamed=" << mean_inf << " (" << ratio_inf << "x)\n";

  require(mean_h > 0.0, "healthy outer-mucus pO2 must be positive");
  require(ratio_abx >= 3.0,
          "antibiotic DtN outer-mucus pO2 elevation must be >= 3.0x");
  require(ratio_inf >= 3.0,
          "inflamed DtN outer-mucus pO2 elevation must be >= 3.0x");
  std::cout << "PASS: DysbiosisOuterMucusElevation_DtN\n";
}

void test_luminal_dtn_auto_validation() {
  std::cout << "Running LuminalDtnAuto_Validation...\n";
  // 1. Exact sqrt(D_O2_eff * vbf_sink) computation for custom vbf_sink.
  {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260104ULL);
    require(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                        "tissue_robin_healthy_dtn"),
            "failed to apply healthy_dtn preset");
    require(InputParser::apply_flat_key(cfg, "oxygen.vbf_sink", "0.09"),
            "failed to override vbf_sink");
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    const Int i_o2 = sim.chemical_field().find(species::OXYGEN);
    require(i_o2 >= 0, "oxygen species missing");
    const ChemicalSpec& spec = sim.chemical_field().spec(i_o2);
    const Real expected_k =
        std::sqrt((spec.diff_coeff / spec.retardation) * 0.09);
    require(spec.luminal_robin_enabled, "luminal_robin_enabled must be true");
    require(spec.robin_face_extrapolated,
            "robin_face_extrapolated must be true on DtN preset");
    require(std::abs(spec.luminal_transfer_coeff - expected_k) <= 1.0e-15,
            "luminal_dtn_auto did not compute exact sqrt(D_O2_eff * vbf_sink)");
  }

  // 2. Fail closed when vbf_sink <= 0 with luminal_dtn_auto = true.
  for (const char* bad_vbf : {"0.0", "-0.05"}) {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260105ULL);
    require(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                        "tissue_robin_healthy_dtn"),
            "failed to apply healthy_dtn preset");
    require(InputParser::apply_flat_key(cfg, "oxygen.vbf_sink", bad_vbf),
            "failed to set bad vbf_sink");
    bool threw = false;
    try {
      InputParser::finalize_config(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    require(threw,
            "luminal_dtn_auto=true with vbf_sink <= 0 must throw ConfigError");
  }

  // 3. Fail closed when explicit luminal_transfer_coeff conflicts (> 1e-9 rel).
  {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260106ULL);
    require(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                        "tissue_robin_healthy_dtn"),
            "failed to apply healthy_dtn preset");
    require(InputParser::apply_flat_key(cfg, "oxygen.luminal_transfer_coeff",
                                        "1.0e-5"),
            "failed to set conflicting luminal_transfer_coeff");
    bool threw = false;
    try {
      InputParser::finalize_config(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    require(threw,
            "luminal_dtn_auto=true with conflicting explicit "
            "luminal_transfer_coeff must throw ConfigError");
  }

  // 4. Matching explicit luminal_transfer_coeff (within 1e-9) is accepted.
  {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260107ULL);
    require(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                        "tissue_robin_healthy_dtn"),
            "failed to apply healthy_dtn preset");
    require(InputParser::apply_flat_key(cfg, "oxygen.luminal_transfer_coeff",
                                        "2.898275349237888e-5"),
            "failed to set matching luminal_transfer_coeff");
    InputParser::finalize_config(cfg);
  }

  // 5. Negative luminal_boundary_conc or luminal_transfer_coeff fails closed.
  for (const char* neg_key :
       {"oxygen.luminal_boundary_conc", "oxygen.luminal_transfer_coeff"}) {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260108ULL);
    require(InputParser::apply_flat_key(cfg, neg_key, "-1.0e-6"),
            "failed to set negative luminal key");
    bool threw = false;
    try {
      InputParser::finalize_config(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    require(threw, "negative oxygen luminal parameter must throw ConfigError");
  }

  // 6. Enabling luminal_robin_enabled without a preset disables z_gradient_enabled
  // so finish_replicated_diffusion does not overwrite the top Robin cell.
  {
    SimulationConfig cfg =
        make_common_config(15.0e-6, 15.0e-6, 150.0e-6, 5.0e-6, 20260109ULL);
    require(InputParser::apply_flat_key(cfg, "oxygen.enabled", "true"),
            "failed to enable oxygen");
    require(InputParser::apply_flat_key(cfg, "oxygen.luminal_robin_enabled",
                                        "true"),
            "failed to enable oxygen.luminal_robin_enabled");
    require(InputParser::apply_flat_key(cfg, "oxygen.luminal_transfer_coeff",
                                        "2.898275349237888e-5"),
            "failed to set oxygen.luminal_transfer_coeff");
    InputParser::finalize_config(cfg);
    require(!cfg.oxygen_z_gradient_enabled,
            "oxygen_z_gradient_enabled must be disabled when luminal_robin_enabled=true");
    Simulation sim;
    sim.init(cfg);
    const Int i_o2 = sim.chemical_field().find(species::OXYGEN);
    require(i_o2 >= 0, "oxygen species missing");
    require(!sim.chemical_field().spec(i_o2).z_gradient_enabled,
            "O2 ChemicalSpec::z_gradient_enabled must be false with luminal Robin");
  }
  std::cout << "PASS: LuminalDtnAuto_Validation\n";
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
  constexpr std::array<uint64_t, 3> kSeeds = {
      20260201ULL, 20260202ULL, 20260203ULL};
  DualZoneMetrics wt;
  DualZoneMetrics def;
  for (const uint64_t seed : kSeeds) {
    const DualZoneMetrics wt_i = run_dualzone_arm(0.05, seed);
    const DualZoneMetrics def_i = run_dualzone_arm(0.80, seed);
    require(wt_i.negative_o2_excursions == 0,
            "WT dual-zone must have 0 negative O2 excursions");
    require(def_i.negative_o2_excursions == 0,
            "barrier-defective dual-zone must have 0 negative O2 excursions");
    wt.n_inner += wt_i.n_inner;
    wt.n_outer += wt_i.n_outer;
    wt.negative_o2_excursions += wt_i.negative_o2_excursions;
    def.n_inner += def_i.n_inner;
    def.n_outer += def_i.n_outer;
    def.negative_o2_excursions += def_i.negative_o2_excursions;
  }
  constexpr Real kInnerUm = 100.0;
  constexpr Real kOuterUm = 50.0;
  wt.outer_to_inner_density_ratio = wt.n_inner > 0
      ? (static_cast<Real>(wt.n_outer) / kOuterUm)
          / (static_cast<Real>(wt.n_inner) / kInnerUm)
      : 0.0;
  def.outer_to_inner_density_ratio = def.n_inner > 0
      ? (static_cast<Real>(def.n_outer) / kOuterUm)
          / (static_cast<Real>(def.n_inner) / kInnerUm)
      : 0.0;

  std::cout << "  WT (alpha_in=0.05, 3-seed sum): n_outer=" << wt.n_outer
            << " n_inner=" << wt.n_inner
            << " outer/inner_vol_ratio=" << wt.outer_to_inner_density_ratio
            << " neg_o2=" << wt.negative_o2_excursions << "\n";
  std::cout << "  Defective (alpha_in=0.80, 3-seed sum): n_outer="
            << def.n_outer << " n_inner=" << def.n_inner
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
  test_domain_height_invariance_dtn_60_150_500um();
  test_dysbiosis_outer_mucus_elevation_dtn();
  test_luminal_dtn_auto_validation();
  test_dualzone_150um_steric_survival();
  test_track_d_anoxic_carbon_zero_regression();
  std::cout << "ALL PR-A1 / PR-S0-2 LAYER-1 O2 POSITIVITY & DTN TESTS PASSED\n";
  return 0;
}
