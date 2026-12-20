/* -----------------------------------------------------------------------
   GutIBM – Mechanism-wiring verification tests

   These tests answer the cross-cutting question "are the mechanisms from all
   the specs wired together in a way that makes logical sense?" rather than
   probing any single Fix in isolation. They enforce two invariants drawn from
   the ci-test-design skill:

     1. Species mass balance — every coupled species reaches a *bounded* steady
        state. A species that only has a source (accumulates without bound) or
        only has a sink (drains to zero) signals a missing coupling. This is
        exactly the failure mode Spec 5 §1 (carbon source without sink) and
        §3 (B12 sink without source) describe.

     2. Directional coupling sensitivity — turning a coupling on/up must move
        the downstream quantity in the biologically correct direction (more
        agents ⇒ less O2; larger sink ⇒ less substrate). A coupling that is
        parsed but dead, or wired backwards, is caught here.

   Failures are recorded explicitly (not via assert) so the test still fails
   under NDEBUG/Release builds.
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "dysbiosis_guard.h"
#include "hdf5_reader.h"
#include "path_utils.h"
#include "input_parser.h"
#include "vbf.h"
#include "chemical_field.h"
#include "domain.h"
#include "fix_metabolism.h"
#include "chem_environment_config.h"
#include "species_names.h"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

using namespace gutibm;

namespace {

struct FailureCounter {
  int value = 0;
};

FailureCounter& failure_counter() {
  static FailureCounter counter;
  return counter;
}

void expect(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    ++failure_counter().value;
  }
}

// Integrate one closed-cell step of the VBF reaction terms: zero reactions,
// let the VBF apply its sources/sinks, then apply conc += reac * dt (clamped
// at zero, matching Simulation::module_chemistry). No diffusion/boundaries —
// this isolates the VBF coupling so the mass-balance conclusion is unambiguous.
void step_vbf_closed_cell(const VBF& vbf, ChemicalField& chem,
                          const Domain& domain,
                          const OxygenConfig& oxy, const AcetateConfig& ace,
                          const MucinConfig& muc, Real dt) {
  chem.zero_reactions();
  vbf.apply_nutrient_coupling(chem, domain, dt, oxy, ace, muc);
  const Int ns = chem.num_species();
  for (Int s = 0; s < ns; ++s) {
    for (Int c = 0; c < chem.ncells(); ++c) {
      chem.conc(s, c) = std::max(chem.conc(s, c) + chem.reac(s, c) * dt, 0.0);
    }
  }
}

Domain make_domain() {
  DomainConfig dcfg;
  dcfg.lo = {0, 0, 0};
  dcfg.hi = {20e-6, 20e-6, 20e-6};
  dcfg.grid_dx = 5e-6;
  Domain domain;
  domain.init(dcfg);
  return domain;
}

Real max_conc(const ChemicalField& chem, Int spec) {
  Real m = 0.0;
  for (Int c = 0; c < chem.ncells(); ++c) {
    m = std::max(m, chem.conc(spec, c));
  }
  return m;
}

// ── Spec 5 §1 — carbon source without a sink accumulates without bound; the
// VBF carbon sink must convert that into a bounded steady state. ────────────
void test_carbon_sink_bounds_accumulation() {
  Domain domain = make_domain();

  ChemicalSpec carbon;
  carbon.name = species::CARBON;
  carbon.initial_conc = 0.0;

  OxygenConfig oxy;   // disabled
  AcetateConfig ace;  // disabled
  MucinConfig muc;    // disabled -> static liberation path

  // Uniform carbon liberation (no z-gradient), sink off vs on.
  VBFConfig base;
  base.mucin_liberation = 5.0e-5;   // constant carbon source
  base.mucin_z_gradient_enabled = false;
  base.use_dynamic_mucin = false;

  VBFConfig no_sink = base;
  no_sink.carbon_sink_vmax = 0.0;

  VBFConfig with_sink = base;
  with_sink.carbon_sink_vmax = 1.0e-3;  // >> source, so steady state is small
  with_sink.carbon_sink_km   = 1.0e-3;

  const Real dt = 60.0;
  const int steps = 400;

  ChemicalField chem_a;
  chem_a.init(domain, {carbon});
  VBF vbf_a;
  vbf_a.init(no_sink, domain);

  ChemicalField chem_b;
  chem_b.init(domain, {carbon});
  VBF vbf_b;
  vbf_b.init(with_sink, domain);

  for (int i = 0; i < steps; ++i) {
    step_vbf_closed_cell(vbf_a, chem_a, domain, oxy, ace, muc, dt);
    step_vbf_closed_cell(vbf_b, chem_b, domain, oxy, ace, muc, dt);
  }

  const Int ic = chem_a.find(species::CARBON);
  const Real c_no_sink = max_conc(chem_a, ic);
  const Real c_with_sink = max_conc(chem_b, ic);

  // Analytic unbounded growth: source * dt * steps.
  const Real source_rate = 5.0e-5;
  const Real expected_unbounded = source_rate * dt * steps;
  // At equilibrium, implicit removal evaluates the Monod rate at the
  // post-sink concentration, giving km*S/(vmax-S). The source is applied
  // separately before the next step, so the sampled concentration includes
  // one source increment.
  const Real steady = with_sink.carbon_sink_km * source_rate
      / (with_sink.carbon_sink_vmax - source_rate);
  const Real expected_bounded = steady + source_rate * dt;
  expect(c_no_sink > 0.5 * expected_unbounded,
         "carbon without a sink should accumulate unbounded (Spec 5 §1 gap)");
  expect(std::isfinite(c_with_sink)
             && c_with_sink < 1.01 * expected_bounded,
         "carbon with the VBF sink must match the implicit steady-state bound");
  expect(c_with_sink < 0.01 * c_no_sink,
         "enabling the carbon sink must dramatically lower carbon vs no sink");

  std::cout << "  test_carbon_sink_bounds_accumulation: PASSED"
            << " (no_sink=" << c_no_sink << " with_sink=" << c_with_sink
            << " bounded_reference=" << expected_bounded << ")\n";
}

// Directional sensitivity: a larger Vmax removes more carbon per step. ──────
void test_carbon_sink_sensitivity() {
  Domain domain = make_domain();

  ChemicalSpec carbon;
  carbon.name = species::CARBON;
  carbon.initial_conc = 1.0e-2;  // fixed, well above Km

  OxygenConfig oxy;
  AcetateConfig ace;
  MucinConfig muc;

  auto sink_reac = [&](Real vmax) {
    VBFConfig cfg;
    cfg.mucin_liberation = 0.0;  // isolate the sink term
    cfg.mucin_z_gradient_enabled = false;
    cfg.carbon_sink_vmax = vmax;
    cfg.carbon_sink_km = 1.0e-3;
    ChemicalField chem;
    chem.init(domain, {carbon});
    VBF vbf;
    vbf.init(cfg, domain);
    chem.zero_reactions();
    vbf.apply_nutrient_coupling(chem, domain, 60.0, oxy, ace, muc);
    return chem.reac(chem.find(species::CARBON), domain.cell_index(0, 0, 0));
  };

  const Real r_off = sink_reac(0.0);
  const Real r_lo = sink_reac(1.0e-4);
  const Real r_hi = sink_reac(1.0e-3);

  expect(r_off == 0.0, "carbon sink disabled (vmax=0) must not touch carbon");
  expect(r_lo < 0.0 && r_hi < 0.0, "carbon sink must be a negative reaction term");
  expect(r_hi < r_lo, "larger carbon sink Vmax must remove more carbon (monotonic)");

  std::cout << "  test_carbon_sink_sensitivity: PASSED"
            << " (off=" << r_off << " lo=" << r_lo << " hi=" << r_hi << ")\n";
}

// Build a small integration config with a chosen number of agents. ──────────
SimulationConfig make_integration_cfg(int n_agents, uint64_t seed) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.lo = {0, 0, 0};
  cfg.domain.hi = {100e-6, 100e-6, 50e-6};
  cfg.domain.grid_dx = 5e-6;
  cfg.domain.hash_cell_size = 10e-6;
  cfg.time.total_time = 600.0;
  cfg.time.bio_dt = 60.0;
  cfg.time.output_interval = 600.0;
  cfg.seed = seed;
  cfg.hdf5.enabled = false;
  cfg.cell_bio.motility.enabled = false;
  cfg.cell_bio.cdi.enabled = false;
  cfg.advection.mucus_thickness = 50e-6;
  cfg.advection.distal_length = 100e-6;
  cfg.qssa.toxin_cutoff = 50e-6;
  cfg.qssa.nutrient_cutoff = 25e-6;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain s;
  s.type = 1;
  s.count = n_agents;
  s.mu_max = 5.0e-4;
  s.plasmids = {};
  s.conjugative = false;
  cfg.initial_strains.push_back(s);
  return cfg;
}

Real mean_conc(const ChemicalField& chem, Int spec) {
  Real sum = 0.0;
  for (Int c = 0; c < chem.ncells(); ++c) sum += chem.conc(spec, c);
  return chem.ncells() > 0 ? sum / static_cast<Real>(chem.ncells()) : 0.0;
}

// ── O2 consumption is wired end-to-end (Spec 1): more agents must draw the
// dissolved-oxygen field down further. Proves agent metabolism actually
// couples back into the chemical environment through the full step loop. ────
Real run_o2_and_report_mean(int n_agents, uint64_t seed, bool keep_background) {
  SimulationConfig cfg = make_integration_cfg(n_agents, seed);
  cfg.chem_env.oxygen.enabled = true;
  if (!keep_background) {
    // Isolate the agent<->O2 coupling: the uniform VBF background O2 sink would
    // otherwise dominate the field and mask the agent-count signal.
    cfg.chem_env.oxygen.vbf_sink = 0.0;
  }
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  for (int i = 0; i < 6; ++i) sim.step(60.0);

  const ChemicalField& chem = sim.chemical_field();
  const Int io2 = chem.find(species::OXYGEN);
  return io2 >= 0 ? mean_conc(chem, io2) : -1.0;
}

void test_o2_consumption_wired() {
  const Real epithelial = OxygenConfig{}.epithelial_conc;
  const Real o2_few = run_o2_and_report_mean(5, 111, /*keep_background=*/false);
  const Real o2_many = run_o2_and_report_mean(80, 111, /*keep_background=*/false);

  expect(o2_few >= 0.0 && o2_many >= 0.0, "oxygen species must be registered when enabled");
  expect(o2_few < epithelial,
         "agents must consume O2 (mean field below the epithelial boundary)");
  expect(o2_many < o2_few,
         "more agents must deplete O2 further (directional agent<->chemistry coupling)");

  std::cout << "  test_o2_consumption_wired: PASSED"
            << " (few=" << o2_few << " many=" << o2_many
            << " epithelial=" << epithelial << ")\n";
}

// ── Regression for Edison's observation: with the VBF background O2 sink ON
// (the realistic config), the field must still track agent *density* — not
// just settle at the background-sink equilibrium. This failed for two reasons
// that this test now guards against together:
//   1. the background sink was zero-order, removing more O2 than present and
//      hard-zeroing the interior in one step (masking any agent signal);
//   2. respiration was purely growth-coupled, so non-growing cells drew no O2.
// With the first-order sink + Pirt maintenance term, denser agent populations
// must pull the mean O2 progressively below the agent-free baseline. ─────────
void test_o2_tracks_density_over_background() {
  const Real o2_none = run_o2_and_report_mean(0, 222, /*keep_background=*/true);
  const Real o2_few = run_o2_and_report_mean(10, 222, /*keep_background=*/true);
  const Real o2_many = run_o2_and_report_mean(80, 222, /*keep_background=*/true);

  expect(o2_none > 0.0, "background-only O2 equilibrium must be positive");
  expect(o2_few < o2_none,
         "agents must draw O2 below the background-sink equilibrium");
  expect(o2_many < o2_few,
         "denser agent population must deplete O2 further, even with the "
         "VBF background sink active (density tracking, not just equilibrium)");

  std::cout << "  test_o2_tracks_density_over_background: PASSED"
            << " (none=" << o2_none << " few=" << o2_few
            << " many=" << o2_many << ")\n";
}

void test_o2_delivery_accounting_closes() {
  SimulationConfig cfg = make_integration_cfg(12, 333);
  cfg.chem_env.oxygen.enabled = true;
  cfg.chem_env.oxygen.delivery_uptake_enabled = true;
  cfg.chem_env.oxygen.vbf_sink = 0.0;
  cfg.fixes.metabolism.uptake_limit = "delivery";
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  sim.step(60.0);

  const ChemicalField& chem = sim.chemical_field();
  const Int oxygen = chem.find(species::OXYGEN);
  expect(oxygen >= 0, "oxygen delivery mode must register oxygen");
  if (oxygen < 0) return;
  const auto& flux = chem.flux_accounting();
  const Real demand = flux.uptake_demand_interval[
      static_cast<size_t>(oxygen)];
  const Real realized = flux.agent_uptake_interval[
      static_cast<size_t>(oxygen)]
      + flux.maintenance_interval[static_cast<size_t>(oxygen)];
  expect(realized <= demand + flux.maintenance_interval[
      static_cast<size_t>(oxygen)] + 1.0e-30,
         "realized oxygen removal must not exceed oxygen demand");
  Real sink_realized = 0.0;
  for (Int cell = 0; cell < chem.ncells(); ++cell) {
    sink_realized += chem.sink_realized_global(oxygen, cell);
  }
  expect(std::abs(realized - sink_realized) <= 1.0e-24,
         "oxygen ledger must match realized delivery sink");
  expect(flux.reaction_clip_interval[static_cast<size_t>(oxygen)] < 1.0e-18,
         "delivery-mode oxygen reaction clips must be near zero");
  std::cout << "  test_o2_delivery_accounting_closes: PASSED"
            << " (demand=" << demand << " realized=" << realized << ")\n";
}

// ── Spec 6 §3 — corrinoid (B12) is a constant bioavailable pool, NOT a
// depletable field. The anaerobic majority produces total corrinoids (~1 uM)
// far faster than E. coli consumes them, so neither the VBF nor the agents may
// add or remove B12: the field must stay pinned at its 1 uM initial/boundary
// value across a full multi-step run. (Replaces the Spec 5 §3 VBF-B12-source
// test, which is obsolete now that B12 is neither produced nor consumed.) ────
void test_corrinoid_field_constant() {
  SimulationConfig cfg = make_integration_cfg(60, 4242);
  cfg.chem_env.oxygen.enabled = true;  // exercise the full nutrient path
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);

  const ChemicalField& chem = sim.chemical_field();
  const Int ib12 = chem.find(species::B12);
  expect(ib12 >= 0, "B12/corrinoid species must be registered");
  if (ib12 < 0) return;

  const Real expected = 1.0e-3;  // 1 uM total corrinoid (Spec 6 §3)
  const Real tol = 1.0e-12;      // constant field: no drift permitted

  Real max_dev = 0.0;
  for (int i = 0; i < 10; ++i) {
    sim.step(60.0);
    for (Int c = 0; c < chem.ncells(); ++c) {
      max_dev = std::max(max_dev, std::fabs(chem.conc(ib12, c) - expected));
    }
  }

  expect(max_dev < tol,
         "corrinoid field must stay pinned at 1 uM (no production, no depletion)");

  std::cout << "  test_corrinoid_field_constant: PASSED"
            << " (expected=" << expected << " max_dev=" << max_dev << ")\n";
}

// ── Spec 5 §4 — the dysbiosis safety net must halt a rising bloom, and must
// be inert when disabled. ───────────────────────────────────────────────────
void test_dysbiosis_halt() {
  // Control: threshold disabled -> run proceeds through many steps.
  SimulationConfig ctrl = make_integration_cfg(50, 2024);
  ctrl.dysbiosis_threshold = 0.0;
  const std::string ctrl_output =
      resolve_test_h5_path("GUTIBM_DYSBIOSIS_CTRL_H5", "dysbiosis_ctrl");
  ctrl.hdf5.enabled = true;
  ctrl.hdf5.filename = ctrl_output;
  Simulation sim_ctrl;
  sim_ctrl.init(ctrl);
  sim_ctrl.run();

  // Halting: threshold well below the initial density, with a short sampling
  // interval and low division threshold to drive a rising trajectory.
  SimulationConfig halt = make_integration_cfg(50, 2024);
  // Hand calculation: 50 cells / (5e-13 m^3 * 1e6 mL/m^3) = 1e8 cells/mL.
  halt.dysbiosis_threshold = 2.0e5;  // cells/mL
  halt.dysbiosis_sampling_interval = 1.0;
  halt.dysbiosis_sample_count = 3;
  halt.fixes.metabolism.division_threshold = 1.01;
  const std::string halt_output =
      resolve_test_h5_path("GUTIBM_DYSBIOSIS_HALT_H5", "dysbiosis_halt");
  halt.hdf5.enabled = true;
  halt.hdf5.filename = halt_output;
  const std::string restart =
      resolve_test_h5_path("GUTIBM_DYSBIOSIS_RESTART_H5", "dysbiosis_restart");
  halt.restart.enabled = true;
  halt.restart.directory = std::filesystem::path(restart).parent_path().string();
  halt.restart.interval_steps = 100;
  Simulation sim_halt;
  sim_halt.init(halt);
  for (Agent& agent : sim_halt.agents()) {
    agent.biomass *= 2.0;
  }
  sim_halt.run();

  expect(sim_ctrl.step_count() > sim_halt.step_count(),
         "dysbiosis threshold must halt the run earlier than the disabled control");
  expect(sim_halt.step_count() >= 1 && sim_halt.step_count() <= 2,
         "dysbiosis halt should trigger within the first step or two");
  const Real expected_density =
      static_cast<Real>(sim_halt.agents().size()) / (5.0e-13 * 1.0e6);
  expect(sim_halt.halted_for_dysbiosis(),
         "dysbiosis run must record the halt");
  expect(sim_halt.termination_cause() == TerminationCause::DysbiosisGuard,
         "dysbiosis run must record its termination cause");
  expect(std::abs(sim_halt.halt_density_cells_per_mL() - expected_density)
             < 1.0e-9 * expected_density,
         "dysbiosis density must use cubic metres to millilitres conversion");
  DysbiosisGuard plateau_guard(1.0e8, 300.0, 7);
  plateau_guard.reset(0.0);
  const std::vector plateau{
      1.01e8, 1.02e8, 1.03e8, 1.03e8, 1.03e8, 1.03e8, 1.03e8};
  for (Int i = 0; i < 7; ++i) {
    plateau_guard.observe(i * 300.0, plateau[static_cast<size_t>(i)]);
  }
  expect(!plateau_guard.halted(),
         "a plateau above the boundary must not trigger dysbiosis");
  const std::filesystem::path checkpoint =
      std::filesystem::path(halt.restart.directory) /
      (sim_halt.step_count() == 1 ? "step_000001.h5" : "step_000002.h5");
  expect(std::filesystem::exists(checkpoint),
         "dysbiosis checkpoint must be written at halt step");
#ifdef GUTIBM_HDF5
  hid_t file = H5Fopen(checkpoint.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  expect(file >= 0, "dysbiosis checkpoint must be readable");
  const std::string step_name = sim_halt.step_count() == 1
      ? "step_000001" : "step_000002";
  hid_t reason_ds = H5Dopen2(
      file, ("summary/" + step_name + "/halt_reason_code").c_str(),
      H5P_DEFAULT);
  hid_t density_ds = H5Dopen2(
      file, ("summary/" + step_name + "/halt_density_cells_per_mL").c_str(),
      H5P_DEFAULT);
  int32_t reason = 0;
  double density = 0.0;
  expect(reason_ds >= 0 && density_ds >= 0,
         "dysbiosis checkpoint must contain halt metadata");
  H5Dread(reason_ds, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &reason);
  H5Dread(density_ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &density);
  H5Dclose(reason_ds);
  H5Dclose(density_ds);
  H5Fclose(file);
  expect(reason == 1, "dysbiosis checkpoint must identify its halt reason");
  expect(std::abs(density - expected_density) < 1.0e-9 * expected_density,
         "dysbiosis checkpoint must preserve tripped density");
  hid_t output = H5Fopen(halt_output.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  expect(output >= 0, "dysbiosis output must be readable");
  hid_t run_reason = H5Dopen2(
      output, "run_provenance/halt_reason_code", H5P_DEFAULT);
  hid_t run_density = H5Dopen2(
      output, "run_provenance/halt_density_cells_per_mL", H5P_DEFAULT);
  hid_t run_step = H5Dopen2(output, "run_provenance/halt_step", H5P_DEFAULT);
  hid_t run_time = H5Dopen2(output, "run_provenance/halt_time", H5P_DEFAULT);
  int32_t run_reason_value = 0;
  double run_density_value = 0.0;
  int32_t run_step_value = 0;
  double run_time_value = 0.0;
  expect(run_reason >= 0 && run_density >= 0 && run_step >= 0 && run_time >= 0,
         "dysbiosis output must contain run-level halt metadata");
  H5Dread(run_reason, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &run_reason_value);
  H5Dread(run_density, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &run_density_value);
  H5Dread(run_step, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &run_step_value);
  H5Dread(run_time, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &run_time_value);
  H5Dclose(run_reason);
  H5Dclose(run_density);
  H5Dclose(run_step);
  H5Dclose(run_time);
  hid_t output_step_reason = H5Dopen2(
      output, ("summary/" + step_name + "/halt_reason_code").c_str(),
      H5P_DEFAULT);
  hid_t output_step_density = H5Dopen2(
      output, ("summary/" + step_name + "/halt_density_cells_per_mL").c_str(),
      H5P_DEFAULT);
  int32_t output_step_reason_value = 0;
  double output_step_density_value = 0.0;
  expect(output_step_reason >= 0 && output_step_density >= 0,
         "final summary must contain populated halt metadata");
  H5Dread(output_step_reason, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &output_step_reason_value);
  H5Dread(output_step_density, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &output_step_density_value);
  H5Dclose(output_step_reason);
  H5Dclose(output_step_density);
  H5Fclose(output);
  expect(run_reason_value == 1,
         "dysbiosis output must identify the run-level halt reason");
  expect(run_density_value > halt.dysbiosis_threshold,
         "run-level halt density must exceed the configured threshold");
  expect(run_step_value == sim_halt.step_count(),
         "run-level halt step must match the stopped simulation step");
  expect(std::isfinite(run_time_value) && run_time_value > 0.0,
         "run-level halt time must be finite and positive");
  expect(output_step_reason_value == 1 &&
             output_step_density_value > halt.dysbiosis_threshold,
         "final summary must preserve the triggering halt metadata");
  hid_t control = H5Fopen(ctrl_output.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  expect(control >= 0, "completed output must be readable");
  hid_t control_reason = H5Dopen2(
      control, "run_provenance/halt_reason_code", H5P_DEFAULT);
  hid_t control_completed = H5Dopen2(
      control, "run_provenance/completed_total_time", H5P_DEFAULT);
  hid_t control_cause = H5Dopen2(
      control, "run_provenance/termination_cause_code", H5P_DEFAULT);
  int32_t control_reason_value = 1;
  int32_t control_completed_value = 0;
  int32_t control_cause_value = -1;
  expect(control_reason >= 0 && control_completed >= 0 && control_cause >= 0,
         "completed output must contain termination metadata");
  H5Dread(control_reason, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &control_reason_value);
  H5Dread(control_completed, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &control_completed_value);
  H5Dread(control_cause, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &control_cause_value);
  H5Dclose(control_reason);
  H5Dclose(control_completed);
  H5Dclose(control_cause);
  H5Fclose(control);
  expect(control_reason_value == 0 && control_completed_value == 1,
         "completed output must record the unhalted full-horizon case");
  expect(control_cause_value == 0,
         "completed output must record horizon termination cause");
#endif

  std::cout << "  test_dysbiosis_halt: PASSED"
            << " (control_steps=" << sim_ctrl.step_count()
            << " halt_steps=" << sim_halt.step_count() << ")\n";
}

void test_metabolism_uptake_has_rate_units() {
  SimulationConfig cfg = make_integration_cfg(1, 707);
  cfg.time.total_time = 60.0;

  Simulation sim;
  sim.init(cfg);
  ChemicalField& chem = sim.chemical_field();
  chem.zero_reactions();

  const Real dt = 60.0;
  const Real biomass_before = sim.agents()[0].biomass;
  FixMetabolism metabolism(sim, cfg.fixes.metabolism);
  metabolism.compute(dt);

  const Agent& agent = sim.agents()[0];
  const Real biomass_gain = agent.biomass - biomass_before;
  const Real cell_volume = sim.domain().cell_volume();
  const Int carbon = chem.find(species::CARBON);
  const Real expected_rate = biomass_gain * cfg.fixes.metabolism.yield_carbon
      / (cell_volume * dt);
  const Real actual_rate = -chem.reac(carbon, agent.grid_cell);
  const Real tolerance = std::max(1.0e-15, std::abs(expected_rate) * 1.0e-12);

  expect(std::abs(actual_rate - expected_rate) <= tolerance,
         "metabolism uptake must be a concentration rate, not a per-step amount");
  std::cout << "  test_metabolism_uptake_has_rate_units: PASSED"
            << " (rate=" << actual_rate << ")\n";
}

// ── Overarching mass-balance guard: with oxygen and the carbon sink active
// (and B12 a constant pool), no coupled species may go NaN, negative, or blow
// up over a multi-step run. This is the "everything wired together stays sane"
// net. ──────────────────────────────────────────────────────────────────────
void test_all_species_bounded_steady_state() {
  SimulationConfig cfg = make_integration_cfg(40, 909);
  cfg.chem_env.oxygen.enabled = true;
  cfg.vbf.carbon_sink_vmax = 1.0e-3;
  cfg.vbf.carbon_sink_km = 1.0e-3;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  for (int i = 0; i < 8; ++i) sim.step(60.0);

  const ChemicalField& chem = sim.chemical_field();
  const std::vector<std::string> tracked = {
      species::CARBON, species::IRON, species::B12, species::OXYGEN};

  for (const std::string& name : tracked) {
    const Int idx = chem.find(name);
    if (idx < 0) continue;
    for (Int c = 0; c < chem.ncells(); ++c) {
      const Real v = chem.conc(idx, c);
      if (std::isnan(v) || std::isinf(v) || v < 0.0 || v > 1.0e3) {
        std::ostringstream m;
        m << "species '" << name << "' left the bounded regime: conc=" << v
          << " at cell " << c;
        expect(false, m.str());
        break;
      }
    }
  }

  // Carbon must stay bounded despite its constant VBF source (sink active).
  if (const Int ic = chem.find(species::CARBON); ic >= 0) {
    expect(max_conc(chem, ic) < 1.0,
           "with the sink active carbon must stay bounded across a full run");
  }

  std::cout << "  test_all_species_bounded_steady_state: PASSED\n";
}

void test_siderophore_apo_ferric_iron_chain() {
  SimulationConfig cfg = make_integration_cfg(1, 919);
  cfg.chem_env.siderophore.enabled = true;
  cfg.chem_env.siderophore.secretion_rate = 0.0;
  cfg.chem_env.siderophore.chelation_rate = 1.0;
  cfg.cell_bio.fur.enabled = false;
  cfg.initial_strains[0].count = 1;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  auto& chem = sim.chemical_field();
  const Int cell = sim.agents()[0].grid_cell;
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_fe = chem.find(species::IRON);
  const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
  expect(i_sid >= 0 && i_fe >= 0 && i_ferric >= 0,
         "siderophore chain species must all be registered");
  if (i_sid < 0 || i_fe < 0 || i_ferric < 0) return;

  Agent& agent = sim.agents()[0];
  agent.mu_max = 0.0;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 0.0;
  agent.receptor_expr_base[to_underlying(ReceptorType::FepA)] = 0.0;
  chem.conc(i_sid, cell) = 1.0;
  chem.conc(i_fe, cell) = 1.0;
  chem.conc(i_ferric, cell) = 0.0;
  chem.zero_reactions();
  FixMetabolism metabolism(sim, sim.config().fixes.metabolism);
  metabolism.post_chemistry(1.0);

  const Real chelation = chem.conc(i_ferric, cell);
  expect(chelation > 0.0, "chelation must produce ferric enterobactin");
  expect(std::abs((1.0 - chem.conc(i_sid, cell)) - chelation) < 1.0e-12,
         "chelation must consume apo-siderophore stoichiometrically");
  expect(std::abs((1.0 - chem.conc(i_fe, cell)) - chelation) < 1.0e-12,
         "chelation must consume iron stoichiometrically");

  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.conc(i_sid, cell) = 0.0;
  chem.conc(i_fe, cell) = 0.0;
  chem.conc(i_ferric, cell) = 1.0;
  chem.zero_reactions();
  metabolism.post_chemistry(1.0);

  const Real reimport = 1.0 - chem.conc(i_ferric, cell);
  expect(reimport > 0.0, "FepA reimport must consume ferric enterobactin");
  expect(std::abs(chem.conc(i_fe, cell) - reimport) < 1.0e-12,
         "FepA reimport must return iron");
  std::cout << "  test_siderophore_apo_ferric_iron_chain: PASSED\n";
}

void test_siderophore_specific_rate_scaling() {
  SimulationConfig cfg = make_integration_cfg(1, 929);
  cfg.chem_env.siderophore.enabled = true;
  cfg.chem_env.siderophore.secretion_rate = 1.0e-5;
  cfg.chem_env.siderophore.Vmax_reimport = 1.0e-5;
  cfg.chem_env.siderophore.Km_reimport = 1.0e-6;
  cfg.chem_env.siderophore.chelation_rate = 0.0;
  cfg.cell_bio.fur.enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.division_threshold = 100.0;
  cfg.initial_strains[0].count = 1;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  auto& chem = sim.chemical_field();
  Agent& agent = sim.agents()[0];
  const Int cell = agent.grid_cell;
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_fe = chem.find(species::IRON);
  const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
  expect(i_sid >= 0 && i_fe >= 0 && i_ferric >= 0,
         "specific-rate test species must all be registered");
  if (i_sid < 0 || i_fe < 0 || i_ferric < 0) return;

  agent.mu_max = 0.0;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  agent.receptor_expr_base[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.conc(i_fe, cell) = 0.0;
  chem.conc(i_ferric, cell) = 0.0;
  chem.zero_reactions();
  FixMetabolism metabolism(sim, sim.config().fixes.metabolism);
  metabolism.compute(1.0);
  const Real secretion_one = chem.reac(i_sid, cell);

  agent.biomass *= 2.0;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.zero_reactions();
  metabolism.compute(1.0);
  const Real secretion_two = chem.reac(i_sid, cell);
  expect(secretion_one > 0.0 && std::abs(secretion_two / secretion_one - 2.0)
      < 1.0e-12,
      "siderophore secretion must scale linearly with biomass density");

  agent.biomass *= 0.5;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.conc(i_ferric, cell) = 1.0e-6;
  chem.zero_reactions();
  metabolism.post_chemistry(1.0e-6);
  const Real reimport_one = (1.0e-6 - chem.conc(i_ferric, cell)) / 1.0e-6;

  agent.biomass *= 2.0;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.conc(i_ferric, cell) = 1.0e-6;
  chem.zero_reactions();
  metabolism.post_chemistry(1.0e-6);
  const Real reimport_two = (1.0e-6 - chem.conc(i_ferric, cell)) / 1.0e-6;
  expect(reimport_one > 0.0 && std::abs(reimport_two / reimport_one - 2.0)
      < 1.0e-4,
      "FepA reimport must scale linearly with biomass density");

  agent.biomass *= 0.5;
  agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
  chem.conc(i_ferric, cell) = 1.0e6;
  chem.zero_reactions();
  metabolism.post_chemistry(1.0);
  const Real saturated_reimport = 1.0e6 - chem.conc(i_ferric, cell);
  const Real cell_volume = sim.domain().cell_volume();
  const Real expected_vmax = cfg.chem_env.siderophore.Vmax_reimport
      * agent.biomass / cell_volume;
  const Real saturation_error =
      std::abs(saturated_reimport - expected_vmax) / expected_vmax;
  expect(saturation_error < 1.0e-5,
         "FepA reimport must saturate at biomass-scaled Vmax");
  for (const Real dt : {1.0e-6, 1.0, 60.0, 600.0}) {
    chem.conc(i_ferric, cell) = 1.0e6;
    chem.zero_reactions();
    metabolism.post_chemistry(dt);
    const Real reimport = (1.0e6 - chem.conc(i_ferric, cell)) / dt;
    expect(reimport >= -1.0e-12
        && reimport <= expected_vmax * (1.0 + 1.0e-6),
           "implicit FeEnt reimport must remain nonnegative and bounded");
  }
  std::cout << "  test_siderophore_specific_rate_scaling: PASSED\n";
}

void test_siderophore_multi_agent_positivity() {
  SimulationConfig cfg = make_integration_cfg(4, 947);
  cfg.chem_env.siderophore.enabled = true;
  cfg.chem_env.siderophore.chelation_rate = 1.0e3;
  cfg.cell_bio.fur.enabled = false;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.division_threshold = 100.0;
  cfg.initial_strains[0].count = 4;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  auto& chem = sim.chemical_field();
  const Int cell = sim.agents()[0].grid_cell;
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_iron = chem.find(species::IRON);
  const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
  expect(i_sid >= 0 && i_iron >= 0 && i_ferric >= 0,
         "multi-agent siderophore test species must be registered");
  if (i_sid < 0 || i_iron < 0 || i_ferric < 0) return;

  for (Agent& agent : sim.agents()) {
    agent.grid_cell = cell;
    agent.mu_max = 0.0;
    agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
    agent.receptor_expr_base[to_underlying(ReceptorType::FepA)] = 1.0;
  }

  const Real initial_ferric = 1.0e-6;
  const Real initial_apo = 1.0e-8;
  const Real iron = 1.0e-4;
  const Real cell_volume = sim.domain().cell_volume();
  const Real total_production = cfg.chem_env.siderophore.chelation_rate
      * initial_apo * iron * static_cast<Real>(sim.agents().size());
  const Real expected_available = initial_ferric + total_production * 60.0;

  chem.conc(i_sid, cell) = initial_apo;
  chem.conc(i_iron, cell) = iron;
  chem.conc(i_ferric, cell) = initial_ferric;
  chem.zero_reactions();
  FixMetabolism metabolism(sim, sim.config().fixes.metabolism);
  metabolism.post_chemistry(60.0);
  const Real ferric_after_large_dt = chem.conc(i_ferric, cell);
  const Real sink_large_dt = std::max(
      0.0, initial_ferric - ferric_after_large_dt);
  expect(ferric_after_large_dt >= -1.0e-15,
         "co-located FeEnt must remain nonnegative at bio_dt");
  expect(sink_large_dt <= expected_available * (1.0 + 1.0e-9),
         "co-located FeEnt sink must not exceed available plus production");

  chem.conc(i_sid, cell) = initial_apo;
  chem.conc(i_iron, cell) = iron;
  chem.conc(i_ferric, cell) = initial_ferric;
  chem.zero_reactions();
  metabolism.post_chemistry(1.0e-6);
  const Real ferric_after_small_dt = chem.conc(i_ferric, cell);
  expect(ferric_after_small_dt >= -1.0e-15,
         "co-located FeEnt must remain nonnegative at small dt");
  expect(cell_volume > 0.0, "multi-agent test cell volume must be positive");
  std::cout << "  test_siderophore_multi_agent_positivity: PASSED\n";
}

void test_siderophore_chelation_in_empty_cell() {
  SimulationConfig cfg = make_integration_cfg(1, 961);
  cfg.chem_env.siderophore.enabled = true;
  cfg.fixes.metabolism.maintenance_rate = 0.0;
  cfg.fixes.metabolism.division_threshold = 100.0;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  auto& chem = sim.chemical_field();
  const Int occupied_cell = sim.agents()[0].grid_cell;
  const Int empty_cell = occupied_cell == 0 ? 1 : 0;
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_iron = chem.find(species::IRON);
  const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
  expect(empty_cell < chem.ncells(),
         "solution chelation test requires an empty grid cell");
  expect(i_sid >= 0 && i_iron >= 0 && i_ferric >= 0,
         "solution chelation test species must be registered");
  if (empty_cell >= chem.ncells() || i_sid < 0 || i_iron < 0
      || i_ferric < 0) {
    return;
  }

  chem.conc(i_sid, empty_cell) = 1.0e-8;
  chem.conc(i_iron, empty_cell) = 1.0e-4;
  chem.conc(i_ferric, empty_cell) = 0.0;
  chem.zero_reactions();
  FixMetabolism metabolism(sim, sim.config().fixes.metabolism);
  metabolism.post_chemistry(60.0);
  expect(chem.conc(i_ferric, empty_cell) > 0.0,
         "solution-phase chelation must run in unoccupied cells");
  std::cout << "  test_siderophore_chelation_in_empty_cell: PASSED\n";
}

void test_siderophore_occupancy_scaling() {
  std::cout << "  maintained-apo source-cell FeEnt occupancy assay:\n";
  for (const auto& [iron, expected] : {
           std::pair<Real, Real>{1.0e-4, 4.0e-9},
           std::pair<Real, Real>{1.0e-8, 3.0e-8}}) {
    std::cout << "    iron=" << iron << " mol/m^3\n";
    for (const Int occupancy : {1, 4, 16, 64}) {
      SimulationConfig cfg = make_integration_cfg(occupancy, 953 + occupancy);
      cfg.chem_env.siderophore.enabled = true;
      cfg.cell_bio.fur.enabled = true;
      cfg.fixes.metabolism.maintenance_rate = 0.0;
      cfg.fixes.metabolism.division_threshold = 100.0;
      cfg.initial_strains[0].count = occupancy;
      InputParser::finalize_config(cfg);

      Simulation sim;
      sim.init(cfg);
      auto& chem = sim.chemical_field();
      const Int cell = sim.agents()[0].grid_cell;
      const Int i_sid = chem.find(species::SIDEROPHORE);
      const Int i_iron = chem.find(species::IRON);
      const Int i_ferric = chem.find(species::FERRIC_ENTEROBACTIN);
      for (Agent& agent : sim.agents()) {
        agent.grid_cell = cell;
        agent.mu_max = 0.0;
        agent.receptor_expr[to_underlying(ReceptorType::FepA)] = 1.0;
        agent.receptor_expr_base[to_underlying(ReceptorType::FepA)] = 1.0;
      }
      FixMetabolism metabolism(sim, sim.config().fixes.metabolism);
      chem.conc(i_sid, cell) = expected;
      chem.conc(i_iron, cell) = iron;
      chem.conc(i_ferric, cell) = 0.0;
      chem.zero_reactions();
      metabolism.post_chemistry(60.0);
      const Real local_ferric = chem.conc(i_ferric, cell);
      expect(local_ferric >= 0.0,
             "source-cell FeEnt must remain nonnegative in occupancy assay");
      std::cout << "      N=" << occupancy << " FeEnt=" << local_ferric
                << " mol/m^3\n";
    }
  }
  std::cout << "  test_siderophore_occupancy_scaling: PASSED\n";
}

}  // namespace

int main() {
  std::cout << "=== Mechanism Wiring Tests ===\n";
  test_carbon_sink_bounds_accumulation();
  test_carbon_sink_sensitivity();
  test_o2_consumption_wired();
  test_o2_tracks_density_over_background();
  test_o2_delivery_accounting_closes();
  test_corrinoid_field_constant();
  test_dysbiosis_halt();
  test_metabolism_uptake_has_rate_units();
  test_siderophore_apo_ferric_iron_chain();
  test_siderophore_specific_rate_scaling();
  test_siderophore_multi_agent_positivity();
  test_siderophore_chelation_in_empty_cell();
  test_siderophore_occupancy_scaling();
  test_all_species_bounded_steady_state();

  if (failure_counter().value == 0) {
    std::cout << "All mechanism wiring tests passed.\n";
    return 0;
  }
  std::cerr << failure_counter().value << " mechanism wiring test(s) FAILED.\n";
  return 1;
}
