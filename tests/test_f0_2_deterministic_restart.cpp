/* -----------------------------------------------------------------------
   GutIBM – F0-2 1-rank deterministic CPU checkpoint-restart isolation test
   Verifies bit/1e-12 parity across a closed restart on a compact vivo_core
   Layer-1 scenario (delivery carbon + Robin BC, DtN O2, siderophores,
   prophage, ColE2 bacteriocin, motility, VBF, FMM) with carbon delivery
   rationing actively firing.
   ----------------------------------------------------------------------- */

#include "hdf5_reader.h"
#include "hdf5_writer.h"
#include "input_parser.h"
#include "path_utils.h"
#include "simulation.h"
#include "uptake_limit.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef GUTIBM_OPENMP
#include <omp.h>
#endif

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

using namespace gutibm;

namespace {

namespace fs = std::filesystem;

void require(bool cond, const std::string& msg) {
  if (!cond) {
    throw std::runtime_error(msg);
  }
}

constexpr Real kRelL2Tol = 1.0e-12;
constexpr Real kBioDt = 60.0;
constexpr Int kTotalSteps = 24;
constexpr Int kSummaryHalfSteps = 12;
constexpr Int kMidWindowStep = 10;

struct TempDirGuard {
  fs::path path;
  explicit TempDirGuard(const std::string& prefix)
      : path(secure_temp_dir(prefix)) {}
  ~TempDirGuard() {
    std::error_code ec;
    fs::remove_all(path, ec);
  }
  TempDirGuard(const TempDirGuard&) = delete;
  TempDirGuard& operator=(const TempDirGuard&) = delete;
};

struct ParitySummary {
  Real max_grid_rel_l2 = 0.0;
  std::string worst_grid_name = "none";
  Real max_flux_rel_l2 = 0.0;
  std::string worst_flux_name = "none";
  Real max_event_rel_l2 = 0.0;
  std::string worst_event_name = "none";
  Real max_agent_rel_l2 = 0.0;
  std::string worst_agent_name = "none";
  Int int_diffs = 0;
  std::string first_int_diff = "none";

  void record_grid(const std::string& name, Real rel_l2) {
    if (rel_l2 > max_grid_rel_l2) {
      max_grid_rel_l2 = rel_l2;
      worst_grid_name = name;
    }
  }
  void record_flux(const std::string& name, Real rel_l2) {
    if (rel_l2 > max_flux_rel_l2) {
      max_flux_rel_l2 = rel_l2;
      worst_flux_name = name;
    }
  }
  void record_event(const std::string& name, Real rel_l2) {
    if (rel_l2 > max_event_rel_l2) {
      max_event_rel_l2 = rel_l2;
      worst_event_name = name;
    }
  }
  void record_agent(const std::string& name, Real rel_l2) {
    if (rel_l2 > max_agent_rel_l2) {
      max_agent_rel_l2 = rel_l2;
      worst_agent_name = name;
    }
  }
  void record_int_diff(const std::string& desc) {
    if (int_diffs == 0) {
      first_int_diff = desc;
    }
    ++int_diffs;
  }
  Real overall_max_rel_l2() const {
    return std::max({max_grid_rel_l2, max_flux_rel_l2,
                     max_event_rel_l2, max_agent_rel_l2});
  }
};

Real scalar_rel_l2(Real ref, Real test) {
  const Real diff = std::abs(test - ref);
  const Real denom = std::abs(ref);
  if (denom == 0.0) {
    return diff;
  }
  return diff / denom;
}

Real vector_rel_l2(const std::vector<Real>& ref,
                   const std::vector<Real>& test) {
  if (ref.size() != test.size()) return 1.0;
  Real num_sq = 0.0;
  Real den_sq = 0.0;
  for (size_t i = 0; i < ref.size(); ++i) {
    const Real d = test[i] - ref[i];
    num_sq += d * d;
    den_sq += ref[i] * ref[i];
  }
  const Real num = std::sqrt(num_sq);
  const Real den = std::sqrt(den_sq);
  return den > 0.0 ? (num / den) : num;
}

std::string build_compact_vivo_core_json(Int total_steps,
                                         bool enable_hdf5,
                                         const std::string& h5_file,
                                         bool enable_restart,
                                         const std::string& restart_dir,
                                         Int restart_interval) {
  std::ostringstream os;
  os << "{\n"
     << "  \"seed\": 20261201,\n"
     << "  \"gpu_enabled\": false,\n"
     << "  \"domain_x\": 6e-05,\n"
     << "  \"domain_y\": 6e-05,\n"
     << "  \"domain_z\": 0.00015,\n"
     << "  \"mucus_thickness\": 0.00015,\n"
     << "  \"grid_dx\": 5e-06,\n"
     << "  \"bio_dt\": " << kBioDt << ",\n"
     << "  \"total_time\": " << (static_cast<Real>(total_steps) * kBioDt) << ",\n"
     << "  \"output_interval\": 3600.0,\n"
     << "  \"distal_transit\": 43200,\n"
     << "  \"radial_turnover\": 5400,\n"
     << "  \"crypts_enabled\": true,\n"
     << "  \"peristaltic_enabled\": true,\n"
     << "  \"peristaltic_amplitude\": 0.5,\n"
     << "  \"peristaltic_period\": 20.0,\n"
     << "  \"peristaltic_wavelength\": 0.001,\n"
     << "  \"motility.enabled\": true,\n"
     << "  \"dysbiosis_threshold\": 10000000000.0,\n"
     << "  \"b12_initial_conc\": 0.001,\n"
     << "  \"receptor.btuB_competitor_conc\": 0.001,\n"
     << "  \"carbon.initial_conc\": 5e-05,\n"
     << "  \"carbon.boundary_conc\": 0.0005,\n"
     << "  \"carbon.epithelial_boundary\": \"robin\",\n"
     << "  \"carbon.epithelial_transfer_coeff\": 8.55102e-07,\n"
     << "  \"carbon_z_gradient\": false,\n"
     << "  \"metabolism.uptake_limit\": \"delivery\",\n"
     << "  \"metabolism.yield_carbon\": 3.18,\n"
     << "  \"metabolism.b12_growth_essential\": false,\n"
     << "  \"metabolism.acid_inhibition_enabled\": false,\n"
     << "  \"oxygen.preset\": \"tissue_robin_healthy_dtn\",\n"
     << "  \"oxygen.luminal_robin_enabled\": true,\n"
     << "  \"oxygen.luminal_dtn_auto\": true,\n"
     << "  \"oxygen.robin_face_extrapolated\": true,\n"
     << "  \"oxygen.k_ROS\": 0.0,\n"
     << "  \"siderophore.enabled\": true,\n"
     << "  \"vbf_density\": 100000000000.0,\n"
     << "  \"vbf_carbon_sink_vmax\": 5.5e-05,\n"
     << "  \"vbf_mucin_liberation\": 2e-06,\n"
     << "  \"vbf_viscosity\": 0.01,\n"
     << "  \"closure.enforce_reaction_clip\": true,\n"
     << "  \"closure.reaction_clip_tolerance_fraction\": 0.0,\n"
     << "  \"closure.all_species_clip_to_flux_max\": 0.0001,\n"
     << "  \"qssa.use_fmm\": true,\n"
     << "  \"qssa.fmm_expansion_order\": 2,\n"
     << "  \"qssa.fmm_near_cutoff\": 2e-05,\n"
     << "  \"qssa.fmm_theta\": 0.3,\n"
     << "  \"qssa.drift_envelope_policy\": \"auto\",\n"
     << "  \"fixes\": [\"metabolism\", \"bacteriocin\", \"receptor\", \"prophage\", \"mechanics\"],\n"
     << "  \"prophage\": {\n"
     << "    \"enabled\": true,\n"
     << "    \"D_virion\": 4e-12,\n"
     << "    \"K_damage\": 1e-06,\n"
     << "    \"active_inducible_fraction\": 0.375,\n"
     << "    \"adsorption_receptor\": \"none\",\n"
     << "    \"damage_stimulus\": 0.0,\n"
     << "    \"hill_n\": 2.0,\n"
     << "    \"k_adsorb\": 1e-15,\n"
     << "    \"k_max_damage\": 0.001,\n"
     << "    \"k_spont\": 1.2e-07,\n"
     << "    \"k_virion_decay\": 0.0001,\n"
     << "    \"lysis_delay_s\": 0.0,\n"
     << "    \"lysogen_prevalence_init\": 0.8,\n"
     << "    \"nuclease_damage_weight\": 1.0,\n"
     << "    \"p_lysogeny\": 0.19,\n"
     << "    \"ros_hazard_scale\": 1.0,\n"
     << "    \"virion_burst_size\": 12.1,\n"
     << "    \"virion_retardation\": 1.0,\n"
     << "    \"virion_washout_scale\": 1.0\n"
     << "  },\n"
     << "  \"initial_population.placement\": \"z_slab\",\n"
     << "  \"initial_population.z_min\": 0.0,\n"
     << "  \"initial_population.z_max\": 1e-05,\n"
     << "  \"initial_strains\": [\n"
     << "    {\"type\": 1, \"count\": 300, \"mu_max\": 0.00055, \"plasmids\": [\"ColE2\"], \"conjugative\": false, \"lysogen_prevalence\": 0.0, \"active_inducible_fraction\": 0.0},\n"
     << "    {\"type\": 2, \"count\": 300, \"mu_max\": 0.00055, \"plasmids\": [], \"conjugative\": false, \"lysogen_prevalence\": 0.0, \"active_inducible_fraction\": 0.0},\n"
     << "    {\"type\": 3, \"count\": 300, \"mu_max\": 0.0005, \"plasmids\": [], \"conjugative\": false, \"lysogen_prevalence\": 0.8, \"active_inducible_fraction\": 0.375}\n"
     << "  ],\n"
     << "  \"hdf5\": {\n"
     << "    \"enabled\": " << (enable_hdf5 ? "true" : "false") << ",\n";
  if (!h5_file.empty()) {
    os << "    \"file\": \"" << h5_file << "\",\n";
  }
  os << "    \"schedule\": {\n"
     << "      \"summary\": " << kSummaryHalfSteps << ",\n"
     << "      \"grid\": " << kTotalSteps << ",\n"
     << "      \"grid_species\": [\"all\"],\n"
     << "      \"agents\": " << kTotalSteps << ",\n"
     << "      \"lineage\": 0,\n"
     << "      \"genome\": 0,\n"
     << "      \"provenance\": 0\n"
     << "    }\n"
     << "  },\n"
     << "  \"restart\": {\n"
     << "    \"enabled\": " << (enable_restart ? "true" : "false") << ",\n";
  if (!restart_dir.empty()) {
    os << "    \"directory\": \"" << restart_dir << "\",\n";
  }
  os << "    \"interval_steps\": " << restart_interval << "\n"
     << "  }\n"
     << "}\n";
  return os.str();
}

SimulationConfig load_compact_config(const fs::path& dir,
                                     const std::string& tag,
                                     Int total_steps,
                                     bool enable_hdf5,
                                     const std::string& h5_file,
                                     bool enable_restart,
                                     const std::string& restart_dir,
                                     Int restart_interval) {
  const fs::path cfg_path = dir / (tag + ".json");
  {
    std::ofstream out(cfg_path);
    require(out.is_open(), "failed to open temp config JSON for writing");
    out << build_compact_vivo_core_json(
        total_steps, enable_hdf5, h5_file, enable_restart, restart_dir,
        restart_interval);
  }
  SimulationConfig cfg = InputParser::parse(cfg_path.string());
  cfg.gpu.enabled = false;
  return cfg;
}

void compare_grids(const Simulation& ctrl, const Simulation& res,
                   const std::string& label, ParitySummary& summary) {
  const auto& c_chem = ctrl.chemical_field();
  const auto& r_chem = res.chemical_field();
  require(c_chem.num_species() == r_chem.num_species(), "species count mismatch");
  for (Int s = 0; s < c_chem.num_species(); ++s) {
    const std::string& name = c_chem.spec(s).name;
    const auto& cv = c_chem.raw_species_concentration(s);
    const auto& rv = r_chem.raw_species_concentration(s);
    const Real rel = vector_rel_l2(cv, rv);
    summary.record_grid(name, rel);
    if (rel > kRelL2Tol) {
      std::cout << "  [DRIFT " << label << "] grid/" << name
                << " rel_l2=" << std::scientific << std::setprecision(4) << rel
                << "\n";
    }
  }
}

void compare_flux_accounting(const Simulation& ctrl, const Simulation& res,
                             const std::string& label, bool check_interval,
                             ParitySummary& summary) {
  const auto& cf = ctrl.chemical_field().flux_accounting();
  const auto& rf = res.chemical_field().flux_accounting();
  const auto check_vec = [&](const std::string& field,
                             const std::vector<Real>& a,
                             const std::vector<Real>& b) {
    const Real rel = vector_rel_l2(a, b);
    summary.record_flux(field, rel);
    if (rel > kRelL2Tol) {
      std::cout << "  [DRIFT " << label << "] nutrient_flux/" << field
                << " rel_l2=" << std::scientific << std::setprecision(4) << rel
                << "\n";
    }
  };
  check_vec("agent_uptake_cumulative", cf.agent_uptake_cumulative,
            rf.agent_uptake_cumulative);
  check_vec("uptake_demand_cumulative", cf.uptake_demand_cumulative,
            rf.uptake_demand_cumulative);
  check_vec("uptake_shortfall_cumulative", cf.uptake_shortfall_cumulative,
            rf.uptake_shortfall_cumulative);
  check_vec("uptake_limited_cumulative", cf.uptake_limited_cumulative,
            rf.uptake_limited_cumulative);
  check_vec("maintenance_cumulative", cf.maintenance_cumulative,
            rf.maintenance_cumulative);
  check_vec("maintenance_shortfall_cumulative",
            cf.maintenance_shortfall_cumulative,
            rf.maintenance_shortfall_cumulative);
  check_vec("maintenance_limited_agents_cumulative",
            cf.maintenance_limited_agents_cumulative,
            rf.maintenance_limited_agents_cumulative);
  check_vec("delivery_reduction_cumulative", cf.delivery_reduction_cumulative,
            rf.delivery_reduction_cumulative);
  check_vec("delivery_retry_events_cumulative",
            cf.delivery_retry_events_cumulative,
            rf.delivery_retry_events_cumulative);
  check_vec("delivery_rationing_factor_cumulative",
            cf.delivery_rationing_factor_cumulative,
            rf.delivery_rationing_factor_cumulative);
  check_vec("boundary_cumulative", cf.boundary_cumulative,
            rf.boundary_cumulative);
  check_vec("vbf_sink_cumulative", cf.vbf_sink_cumulative,
            rf.vbf_sink_cumulative);
  check_vec("vbf_source_cumulative", cf.vbf_source_cumulative,
            rf.vbf_source_cumulative);
  check_vec("nutrient_blocking_fraction", cf.nutrient_blocking_fraction,
            rf.nutrient_blocking_fraction);

  if (check_interval) {
    check_vec("agent_uptake_interval", cf.agent_uptake_interval,
              rf.agent_uptake_interval);
    check_vec("uptake_demand_interval", cf.uptake_demand_interval,
              rf.uptake_demand_interval);
    check_vec("uptake_shortfall_interval", cf.uptake_shortfall_interval,
              rf.uptake_shortfall_interval);
    check_vec("uptake_limited_interval", cf.uptake_limited_interval,
              rf.uptake_limited_interval);
    check_vec("maintenance_interval", cf.maintenance_interval,
              rf.maintenance_interval);
    check_vec("maintenance_shortfall_interval",
              cf.maintenance_shortfall_interval,
              rf.maintenance_shortfall_interval);
    check_vec("maintenance_limited_agents_interval",
              cf.maintenance_limited_agents_interval,
              rf.maintenance_limited_agents_interval);
    check_vec("delivery_reduction_interval", cf.delivery_reduction_interval,
              rf.delivery_reduction_interval);
    check_vec("delivery_retry_events_interval",
              cf.delivery_retry_events_interval,
              rf.delivery_retry_events_interval);
    check_vec("delivery_rationing_factor_interval",
              cf.delivery_rationing_factor_interval,
              rf.delivery_rationing_factor_interval);
    check_vec("boundary_interval", cf.boundary_interval, rf.boundary_interval);
    check_vec("vbf_sink_interval", cf.vbf_sink_interval, rf.vbf_sink_interval);
  }
}

void compare_step_events(const StepEvents& ce, const StepEvents& re,
                         const std::string& prefix, ParitySummary& summary) {
  const auto check_int = [&](const char* name, Int a, Int b) {
    if (a != b) {
      std::ostringstream d;
      d << prefix << "." << name << " ctrl=" << a << " res=" << b;
      summary.record_int_diff(d.str());
      std::cout << "  [INT DIFF] " << d.str() << "\n";
    }
  };
  const auto check_real = [&](const char* name, Real a, Real b) {
    const Real rel = scalar_rel_l2(a, b);
    summary.record_event(prefix + "." + name, rel);
    if (rel > kRelL2Tol) {
      std::cout << "  [DRIFT] " << prefix << "." << name
                << " rel_l2=" << std::scientific << std::setprecision(4) << rel
                << " ctrl=" << a << " res=" << b << "\n";
    }
  };
  check_int("sos_inductions", ce.sos_inductions, re.sos_inductions);
  check_int("phage_inductions", ce.phage_inductions, re.phage_inductions);
  check_int("mortality_colicin", ce.mortality_colicin, re.mortality_colicin);
  check_int("mortality_cdi", ce.mortality_cdi, re.mortality_cdi);
  check_int("outflow_washout", ce.outflow_washout, re.outflow_washout);
  check_int("outflow_boundary", ce.outflow_boundary, re.outflow_boundary);
  check_int("outflow_dilution", ce.outflow_dilution, re.outflow_dilution);
  check_int("mortality_lysis", ce.mortality_lysis, re.mortality_lysis);
  check_int("divisions", ce.divisions, re.divisions);
  for (size_t t = 0; t < ce.divisions_by_type.size(); ++t) {
    const std::string key = "divisions_by_type[" + std::to_string(t) + "]";
    check_int(key.c_str(), ce.divisions_by_type[t], re.divisions_by_type[t]);
  }
  check_int("prophage_inductions", ce.prophage_inductions,
            re.prophage_inductions);
  check_int("prophage_lytic_kills", ce.prophage_lytic_kills,
            re.prophage_lytic_kills);
  check_int("prophage_lysogen_conversions", ce.prophage_lysogen_conversions,
            re.prophage_lysogen_conversions);

  check_real("virions_released", ce.virions_released, re.virions_released);
  check_real("virions_adsorbed", ce.virions_adsorbed, re.virions_adsorbed);
  check_real("virions_decayed", ce.virions_decayed, re.virions_decayed);
  check_real("sos_nuclease_cross_expected_events",
             ce.sos_nuclease_cross_expected_events,
             re.sos_nuclease_cross_expected_events);
  check_real("sos_basal_expected_events", ce.sos_basal_expected_events,
             re.sos_basal_expected_events);
  check_real("prophage_nuclease_expected_events",
             ce.prophage_nuclease_expected_events,
             re.prophage_nuclease_expected_events);
  check_real("prophage_spontaneous_expected_events",
             ce.prophage_spontaneous_expected_events,
             re.prophage_spontaneous_expected_events);
}

void compare_agents(const Simulation& ctrl, const Simulation& res,
                    const std::string& label, ParitySummary& summary) {
  const auto& ca = ctrl.agents();
  const auto& ra = res.agents();
  if (ca.size() != ra.size()) {
    std::ostringstream d;
    d << label << ".agent_count ctrl=" << ca.size() << " res=" << ra.size();
    summary.record_int_diff(d.str());
    std::cout << "  [INT DIFF] " << d.str() << "\n";
    return;
  }
  std::vector<Real> c_pos, r_pos, c_bm, r_bm, c_mu, r_mu, c_ferm, r_ferm,
      c_o2, r_o2, c_pend, r_pend, c_rec, r_rec, c_age, r_age, c_mot, r_mot;
  c_pos.reserve(static_cast<size_t>(ca.size()) * 3);
  r_pos.reserve(static_cast<size_t>(ra.size()) * 3);
  for (Int i = 0; i < ca.size(); ++i) {
    const Agent& a = ca[i];
    const Agent& b = ra[i];
    if (a.identity.tag != b.identity.tag || a.identity.type != b.identity.type
        || a.state != b.state || a.flags.in_crypt != b.flags.in_crypt
        || a.flags.has_inducible_prophage != b.flags.has_inducible_prophage
        || a.flags.prophage_induced != b.flags.prophage_induced) {
      std::ostringstream d;
      d << label << ".agent[" << i << "] discrete mismatch (tag "
        << a.identity.tag << " vs " << b.identity.tag << ")";
      summary.record_int_diff(d.str());
      if (summary.int_diffs <= 5) {
        std::cout << "  [INT DIFF] " << d.str() << "\n";
      }
    }
    for (int k = 0; k < 3; ++k) {
      c_pos.push_back(a.x[k]);
      r_pos.push_back(b.x[k]);
      c_mot.push_back(a.motility.swim_direction[k]);
      r_mot.push_back(b.motility.swim_direction[k]);
    }
    c_bm.push_back(a.biomass);
    r_bm.push_back(b.biomass);
    c_mu.push_back(a.mu_realized);
    r_mu.push_back(b.mu_realized);
    c_ferm.push_back(a.realized_fermentation_fraction);
    r_ferm.push_back(b.realized_fermentation_fraction);
    c_o2.push_back(a.respired_oxygen_rate);
    r_o2.push_back(b.respired_oxygen_rate);
    c_pend.push_back(a.pending_growth_chemistry_biomass);
    r_pend.push_back(b.pending_growth_chemistry_biomass);
    c_age.push_back(a.timers.age);
    r_age.push_back(b.timers.age);
    for (Int r = 0; r < NUM_RECEPTORS; ++r) {
      c_rec.push_back(a.receptor_expr[r]);
      r_rec.push_back(b.receptor_expr[r]);
    }
  }
  const auto check_a = [&](const std::string& field,
                           const std::vector<Real>& a,
                           const std::vector<Real>& b) {
    const Real rel = vector_rel_l2(a, b);
    summary.record_agent(field, rel);
    if (rel > kRelL2Tol) {
      std::cout << "  [DRIFT " << label << "] agent/" << field
                << " rel_l2=" << std::scientific << std::setprecision(4) << rel
                << "\n";
    }
  };
  check_a("position", c_pos, r_pos);
  check_a("biomass", c_bm, r_bm);
  check_a("mu_realized", c_mu, r_mu);
  check_a("fermentation_fraction", c_ferm, r_ferm);
  check_a("respired_oxygen_rate", c_o2, r_o2);
  check_a("pending_growth_chemistry_biomass", c_pend, r_pend);
  check_a("receptor_expr", c_rec, r_rec);
  check_a("age", c_age, r_age);
  check_a("motility_dir", c_mot, r_mot);
}

void print_summary(const std::string& label, const ParitySummary& s) {
  std::cout << "[" << label << "] "
            << "max_grid_rel_l2=" << std::scientific << std::setprecision(4)
            << s.max_grid_rel_l2 << " (" << s.worst_grid_name << ") "
            << "max_flux_rel_l2=" << s.max_flux_rel_l2 << " ("
            << s.worst_flux_name << ") "
            << "max_event_rel_l2=" << s.max_event_rel_l2 << " ("
            << s.worst_event_name << ") "
            << "max_agent_rel_l2=" << s.max_agent_rel_l2 << " ("
            << s.worst_agent_name << ") "
            << "int_diffs=" << s.int_diffs << "\n";
}

#ifdef GUTIBM_HDF5
void run_summary_boundary_restart_test(const fs::path& root) {
  std::cout << "=== F0-2 Scenario A: 1-rank CPU summary-boundary restart "
            << "(step " << kSummaryHalfSteps << " -> " << kTotalSteps
            << ") ===\n";

  const SimulationConfig cfg = load_compact_config(
      root, "scenario_a", kTotalSteps, false, "", false, "", 0);

  Simulation ctrl;
  ctrl.init(cfg);

  Simulation phase1;
  phase1.init(cfg);

  for (Int s = 1; s <= kSummaryHalfSteps; ++s) {
    ctrl.step(kBioDt);
    phase1.step(kBioDt);
  }

  // Write closed restart at step N/2 (exact summary boundary: preserve=true).
  const fs::path ckpt_path = root / "scenario_a_step12.h5";
  const bool wrote = HDF5Writer::write_closed_restart(
      phase1, ckpt_path.string(), kSummaryHalfSteps, phase1.time(), kBioDt,
      true, 1ULL << 20);
  require(wrote, "HDF5Writer::write_closed_restart returned false");

  // Commit reporting window on control at step N/2 to mirror HDF5 summary
  // boundary closure (which write_closed_restart + init_from_checkpoint perform).
  ctrl.prepare_step_events_for_summary();
  ctrl.commit_step_events_after_summary(kSummaryHalfSteps, ctrl.time());
  ctrl.chemical_field().flux_accounting().close_interval();

  Simulation resumed;
  resumed.init_from_checkpoint(cfg, ckpt_path.string(), "");

  // Step (N/2)+1: first step after resume.
  ctrl.step(kBioDt);
  resumed.step(kBioDt);

  ParitySummary step13_summary;
  compare_grids(ctrl, resumed, "step13", step13_summary);
  compare_flux_accounting(ctrl, resumed, "step13", true, step13_summary);
  compare_step_events(ctrl.cumulative_events(), resumed.cumulative_events(),
                      "step13.cumulative_events", step13_summary);
  compare_step_events(ctrl.step_events(), resumed.step_events(),
                      "step13.step_events", step13_summary);
  compare_agents(ctrl, resumed, "step13", step13_summary);
  print_summary("ScenarioA_step13", step13_summary);

  // Continue through step N.
  for (Int s = kSummaryHalfSteps + 2; s <= kTotalSteps; ++s) {
    ctrl.step(kBioDt);
    resumed.step(kBioDt);
  }

  // Verify carbon delivery rationing actually fired during the scenario.
  const Int carbon_idx = ctrl.chemical_field().find("carbon");
  require(carbon_idx >= 0, "carbon species not found");
  const auto& cf = ctrl.chemical_field().flux_accounting();
  const Real min_carbon_rationing = std::min(
      cf.delivery_rationing_factor_cumulative[static_cast<size_t>(carbon_idx)],
      cf.delivery_rationing_factor_interval[static_cast<size_t>(carbon_idx)]);
  const Real pre_carbon_retries =
      cf.delivery_retry_events_cumulative[static_cast<size_t>(carbon_idx)];
  const Real post_carbon_retries =
      cf.delivery_retry_events_interval[static_cast<size_t>(carbon_idx)];
  const Real total_carbon_retries = pre_carbon_retries + post_carbon_retries;
  const Real total_carbon_uptake_limited =
      cf.uptake_limited_cumulative[static_cast<size_t>(carbon_idx)]
      + cf.uptake_limited_interval[static_cast<size_t>(carbon_idx)];
  std::cout << "[ScenarioA_rationing] min_carbon_rationing_factor="
            << std::fixed << std::setprecision(6) << min_carbon_rationing
            << " pre_retries=" << pre_carbon_retries
            << " post_retries=" << post_carbon_retries
            << " carbon_uptake_limited_agents=" << total_carbon_uptake_limited
            << " final_agents=" << ctrl.agents().size() << "\n";

  ParitySummary step24_summary;
  compare_grids(ctrl, resumed, "step24", step24_summary);
  compare_flux_accounting(ctrl, resumed, "step24", true, step24_summary);
  compare_step_events(ctrl.cumulative_events(), resumed.cumulative_events(),
                      "step24.cumulative_events", step24_summary);
  compare_step_events(ctrl.step_events(), resumed.step_events(),
                      "step24.step_events", step24_summary);
  compare_agents(ctrl, resumed, "step24", step24_summary);
  print_summary("ScenarioA_step24", step24_summary);

  require(min_carbon_rationing < 1.0, "carbon delivery rationing did not fire (min_carbon_rationing_factor=" + std::to_string(min_carbon_rationing) + ")");
  require(total_carbon_retries > 0.0, "carbon delivery retries did not fire (total_carbon_retries=" + std::to_string(total_carbon_retries) + ")");
  require(post_carbon_retries > 0.0, "post-restart carbon delivery retries did not fire (post_retries=" + std::to_string(post_carbon_retries) + ")");
  require(total_carbon_uptake_limited > 0.0, "carbon uptake_limited_agents did not fire (total=" + std::to_string(total_carbon_uptake_limited) + ")");
  require(step13_summary.int_diffs == 0, "ScenarioA step13 integer diff: " + step13_summary.first_int_diff);
  require(step13_summary.overall_max_rel_l2() <= kRelL2Tol, "ScenarioA step13 rel_l2 exceeded 1e-12");
  require(step24_summary.int_diffs == 0, "ScenarioA step24 integer diff: " + step24_summary.first_int_diff);
  require(step24_summary.overall_max_rel_l2() <= kRelL2Tol, "ScenarioA step24 rel_l2 exceeded 1e-12");
}

void run_mid_window_sigterm_restart_test(const fs::path& root) {
  std::cout << "=== F0-2 Scenario B: 1-rank CPU mid-window restart via "
            << "Simulation::run() (step " << kMidWindowStep << " -> "
            << kTotalSteps << ") ===\n";

  const fs::path ctrl_h5 = root / "scenario_b_ctrl.h5";
  const fs::path p1_h5 = root / "scenario_b_phase1.h5";
  const fs::path res_h5 = root / "scenario_b_resumed.h5";
  const fs::path ckpt_dir = root / "scenario_b_ckpt";
  fs::create_directories(ckpt_dir);

  const SimulationConfig ctrl_cfg = load_compact_config(
      root, "scenario_b_ctrl", kTotalSteps, true, ctrl_h5.string(),
      false, "", 0);
  Simulation ctrl;
  ctrl.init(ctrl_cfg);
  ctrl.run();

  const SimulationConfig p1_cfg = load_compact_config(
      root, "scenario_b_p1", kMidWindowStep, true, p1_h5.string(),
      true, ckpt_dir.string(), kMidWindowStep);
  Simulation phase1;
  phase1.init(p1_cfg);
  phase1.run();

  const fs::path ckpt_step10 = ckpt_dir / "step_000010.h5";
  require(fs::exists(ckpt_step10), "expected ScenarioB checkpoint step_000010.h5 not found");

  const SimulationConfig res_cfg = load_compact_config(
      root, "scenario_b_res", kTotalSteps, true, res_h5.string(),
      false, "", 0);
  Simulation resumed;
  resumed.init_from_checkpoint(res_cfg, ckpt_step10.string(), "");
  resumed.run();

  // At step 24 (after post-resume summary boundary step 12 and step 24),
  // grids, agents, cumulative counters, and final window [13..24] must match.
  ParitySummary summary;
  compare_grids(ctrl, resumed, "run_step24", summary);
  compare_flux_accounting(ctrl, resumed, "run_step24", true, summary);
  compare_step_events(ctrl.cumulative_events(), resumed.cumulative_events(),
                      "run_step24.cumulative_events", summary);
  compare_agents(ctrl, resumed, "run_step24", summary);
  print_summary("ScenarioB_run_step24", summary);

  require(summary.int_diffs == 0, "ScenarioB run_step24 integer diff: " + summary.first_int_diff);
  require(summary.overall_max_rel_l2() <= kRelL2Tol, "ScenarioB run_step24 rel_l2 exceeded 1e-12");
}

#ifdef GUTIBM_OPENMP
void run_openmp_multithread_restart_diagnostic(const fs::path& root) {
  std::cout << "=== F0-2 Scenario C: OpenMP multi-thread (4T) parity & "
            << "restart diagnostic (step " << kSummaryHalfSteps << " -> "
            << kTotalSteps << ") ===\n";

  const SimulationConfig cfg = load_compact_config(
      root, "scenario_c", kTotalSteps, false, "", false, "", 0);

  // 1-thread reference run.
  omp_set_num_threads(1);
  Simulation ref_1t;
  ref_1t.init(cfg);
  for (Int s = 1; s <= kTotalSteps; ++s) {
    ref_1t.step(kBioDt);
    if (s == kSummaryHalfSteps) {
      ref_1t.prepare_step_events_for_summary();
      ref_1t.commit_step_events_after_summary(kSummaryHalfSteps, ref_1t.time());
      ref_1t.chemical_field().flux_accounting().close_interval();
    }
  }

  // 4-thread uninterrupted control and 4-thread checkpoint-resumed run.
  omp_set_num_threads(4);
  Simulation ctrl_4t;
  ctrl_4t.init(cfg);
  Simulation phase1_4t;
  phase1_4t.init(cfg);
  for (Int s = 1; s <= kSummaryHalfSteps; ++s) {
    ctrl_4t.step(kBioDt);
    phase1_4t.step(kBioDt);
  }
  const fs::path ckpt_path = root / "scenario_c_4t_step12.h5";
  const bool wrote = HDF5Writer::write_closed_restart(
      phase1_4t, ckpt_path.string(), kSummaryHalfSteps, phase1_4t.time(),
      kBioDt, true, 1ULL << 20);
  require(wrote, "ScenarioC HDF5Writer::write_closed_restart returned false");

  ctrl_4t.prepare_step_events_for_summary();
  ctrl_4t.commit_step_events_after_summary(kSummaryHalfSteps, ctrl_4t.time());
  ctrl_4t.chemical_field().flux_accounting().close_interval();

  Simulation resumed_4t;
  resumed_4t.init_from_checkpoint(cfg, ckpt_path.string(), "");
  for (Int s = kSummaryHalfSteps + 1; s <= kTotalSteps; ++s) {
    ctrl_4t.step(kBioDt);
    resumed_4t.step(kBioDt);
  }
  omp_set_num_threads(1);

  ParitySummary omp1_vs_omp4;
  compare_grids(ref_1t, ctrl_4t, "omp1_vs_omp4", omp1_vs_omp4);
  compare_flux_accounting(ref_1t, ctrl_4t, "omp1_vs_omp4", true, omp1_vs_omp4);
  compare_step_events(ref_1t.cumulative_events(), ctrl_4t.cumulative_events(),
                      "omp1_vs_omp4.cumulative_events", omp1_vs_omp4);
  compare_agents(ref_1t, ctrl_4t, "omp1_vs_omp4", omp1_vs_omp4);
  print_summary("ScenarioC_omp1_vs_omp4", omp1_vs_omp4);

  ParitySummary omp4_restart;
  compare_grids(ctrl_4t, resumed_4t, "omp4_restart", omp4_restart);
  compare_flux_accounting(ctrl_4t, resumed_4t, "omp4_restart", true,
                          omp4_restart);
  compare_step_events(ctrl_4t.cumulative_events(),
                      resumed_4t.cumulative_events(),
                      "omp4_restart.cumulative_events", omp4_restart);
  compare_agents(ctrl_4t, resumed_4t, "omp4_restart", omp4_restart);
  print_summary("ScenarioC_omp4_restart", omp4_restart);

  // Non-associative #pragma omp atomic accumulation into prescribed_sink can
  // shift a borderline voxel across run_delivery_rationing()'s 12-iteration
  // bisection threshold (step size 2^-12 = 2.44e-4). Continuous drift must
  // remain bounded within 5e-4 and all integer events/agent counts exact.
  constexpr Real kParallelRationingRelTol = 5.0e-4;
  require(omp1_vs_omp4.int_diffs == 0,
          "ScenarioC omp1_vs_omp4 integer diff: " + omp1_vs_omp4.first_int_diff);
  require(omp1_vs_omp4.overall_max_rel_l2() <= kParallelRationingRelTol,
          "ScenarioC omp1_vs_omp4 rel_l2 exceeded 5e-4");
  require(omp4_restart.int_diffs == 0,
          "ScenarioC omp4_restart integer diff: " + omp4_restart.first_int_diff);
  require(omp4_restart.overall_max_rel_l2() <= kParallelRationingRelTol,
          "ScenarioC omp4_restart rel_l2 exceeded 5e-4");
}
#endif
#endif

}  // namespace

int main(int argc, char** argv) {
#ifdef GUTIBM_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif
#ifdef GUTIBM_OPENMP
  omp_set_num_threads(1);
#endif
  try {
    // Verify shared delivery shortfall epsilon helper in all builds.
    require(!uptake::delivery_funding_shortfall(3.0e-17, 3.0e-17 * (1.0 - 1.0e-15)), "epsilon helper flagged 1e-15 rounding noise as shortfall");
    require(uptake::delivery_funding_shortfall(3.0e-17, 3.0e-17 * (1.0 - 1.0e-9)), "epsilon helper missed genuine 1e-9 shortfall");
#ifndef GUTIBM_HDF5
    std::cout << "HDF5 disabled — skipping F0-2 deterministic restart test.\n";
#else
    TempDirGuard tmp("gutibm_f0_2_restart_");
    run_summary_boundary_restart_test(tmp.path);
    run_mid_window_sigterm_restart_test(tmp.path);
#ifdef GUTIBM_OPENMP
    run_openmp_multithread_restart_diagnostic(tmp.path);
#endif
    std::cout << "All F0-2 deterministic 1-rank CPU restart tests passed.\n";
#endif
  } catch (const std::exception& ex) {
    std::cerr << "FAIL: " << ex.what() << "\n";
#ifdef GUTIBM_MPI
    MPI_Finalize();
#endif
    return 1;
  }
#ifdef GUTIBM_MPI
  MPI_Finalize();
#endif
  return 0;
}
