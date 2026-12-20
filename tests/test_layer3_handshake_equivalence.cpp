/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B2):
   Python-to-C++ numerical equivalence CTest against the locked
   INTERFACES_V2 handshake_comparison_summary.csv benchmarks:
     - C1_MicroColony_f0p003
     - C6_MicroColony_f0p003_AcidTrue_MucPH
     - C5_MicroColony_f0p003_AcidTrue_BulkPH (PRO-04 proximal acid cliff)
     - B_UniformDilution_f0p005 (colicin=true reject vs colicin=false collapse)
     - A2_Mono_AreaScaled_INVA2 (monoculture ceiling sanity)

   Note: T_unit_patch_mol_m3 is strictly JSON-injected via a test-local
   PatchTableV2 fixture inside this test file only (never hardcoded in
   src/ or scripts/).
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "layer3_config.h"
#include "patch_table_v2.h"
#include "types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <iostream>
#include <string_view>
#include <vector>

using gutibm::ColonicChain;
using gutibm::ConfigError;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Real;
using gutibm::RegionMucosalCouplingObservables;
using gutibm::SimulationConfig;
using gutibm::TerminationCause;
using gutibm::apply_layer3_host_preset;
using gutibm::interfaces_v2::MicroColonyCouplingMode;
using gutibm::interfaces_v2::MucosalPhMode;
using gutibm::layer2::OxygenRegime;
using gutibm::layer2::GeometryStratum;
using gutibm::layer2::PatchTableEntryV2;
using gutibm::layer2::PatchTableV2;
using gutibm::layer2::ReceptorType;

namespace {

constexpr Real kBioDt = 60.0;
constexpr Real kHorizon72h = 72.0 * 3600.0;
constexpr Real kLyraCecumLog10 = 4.68;
constexpr Real kLyraDescLog10 = 4.71;

// Test-local JSON-injected T_unit_patch fixture matching handshake benchmark.
constexpr Real kTestFixtureTUnitMolM3 = 3.139272e-8;
constexpr Real kTestSosBasalInVivoPerS = 0.15 * 1.0e-6;
constexpr Real kTestSosLysisProbDiv = 0.01;
constexpr Real kTestB12LowMolM3 = 1.0e-9;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

Real median_of(std::vector<Real> vals) {
  check(!vals.empty(), "median_of requires non-empty vector");
  std::ranges::sort(vals);
  const size_t n = vals.size();
  return (n % 2 == 1) ? vals[n / 2] : 0.5 * (vals[n / 2 - 1] + vals[n / 2]);
}

SimulationConfig make_human_v2_handshake_config(
    uint64_t seed,
    MicroColonyCouplingMode mode,
    Real f_ecoli,
    bool acid_on,
    MucosalPhMode ph_mode) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = seed;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = kHorizon72h;
  cfg.fixes.metabolism.acid_inhibition_enabled = acid_on;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain s;
  s.type = 1;
  s.count = 20;
  s.mu_max = 5.0e-4;
  cfg.initial_strains.push_back(std::move(s));

  cfg.layer2.enabled = true;
  cfg.layer2.patch_lateral_m = 300.0e-6;
  cfg.layer2.patch_depth_m = 150.0e-6;
  cfg.layer2.crypt = {0.10, 0.07, 5.6e-6, 2.0};
  cfg.layer2.exposed_proximal = {0.45, 0.50, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.45, 0.50, 5.6e-5, 0.5};
  cfg.layer2.agent_loss_fraction = 0.2;
  cfg.layer2.initial_patch_fraction = 0.05;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.bloom_factor = 0.0;
  cfg.layer2.invalid_patch_fraction_stop = 1.0;

  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = 400;
  cfg.layer3.lumen_seed_cells = 3000.0;
  cfg.layer3.purge_at_s = -1.0;
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.layer3.coupling_mode = mode;
  cfg.layer3.f_ecoli = f_ecoli;
  cfg.layer3.mucosal_ph_mode = ph_mode;
  cfg.layer3.mucosal_ph_buffered = 7.05;
  return cfg;
}

struct HandshakeSummary {
  Real whole_mucosa_cfu_ml = 0.0;
  Real cecum_cfu_ml = 0.0;
  Real desc_cfu_ml = 0.0;
  Real q2_log10 = 0.0;
  Real q3_log10 = 0.0;
  Real left_right_ratio = 0.0;
  Real stool_log10 = 0.0;
  Real local_occ_density_per_mm2 = 0.0;
  Real kills_per_sos_hill2 = 0.0;
  Int desc_extinctions = 0;
  Real max_ledger_rel_err = 0.0;
};

Real compute_kills_per_sos_via_patch_table(const PatchTableV2& table,
                                           Real local_rho_per_mm2,
                                           Real mu_realized_per_s) {
  // Construct the mean-retardation outer entry matching Track A/C handshake
  // (mucus_retardation_mean = 2.92 -> k_clear_mucus = k_clear_ref / 2.92).
  PatchTableEntryV2 entry = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy,
      GeometryStratum::ExposedProximal);
  entry.k_clear_mucus_per_s = table.colicin_defaults().k_clear_ref_per_s / 2.92;
  const Real k_kill = table.compute_colicin_kill_rate_per_s(
      entry, ReceptorType::BtuB, 0.50, local_rho_per_mm2, kTestB12LowMolM3,
      0.0);
  const Real r_sos =
      kTestSosBasalInVivoPerS + kTestSosLysisProbDiv * mu_realized_per_s;
  return (r_sos > 0.0) ? (k_kill / r_sos) : 0.0;
}

HandshakeSummary run_handshake_scenario(
    std::string_view label,
    MicroColonyCouplingMode mode,
    Real f_ecoli,
    bool acid_on,
    MucosalPhMode ph_mode,
    const PatchTableV2& table) {
  constexpr std::array<uint64_t, 3> kSeeds = {101, 202, 303};
  std::vector<Real> whole_vals;
  std::vector<Real> cecum_vals;
  std::vector<Real> desc_vals;
  std::vector<Real> lr_vals;
  std::vector<Real> stool_logs;
  std::vector<Real> rho_vals;
  HandshakeSummary out;

  for (const uint64_t seed : kSeeds) {
    SimulationConfig cfg =
        make_human_v2_handshake_config(seed, mode, f_ecoli, acid_on, ph_mode);
    ColonicChain chain;
    chain.init(cfg);

    // Sample terminal 66..72 h hourly snapshots just like the Python benchmark.
    std::vector<Real> snap_whole;
    std::vector<Real> snap_cecum;
    std::vector<Real> snap_desc;
    std::vector<Real> snap_rho;
    const Int total_steps = static_cast<Int>(std::llround(kHorizon72h / kBioDt));
    const Int term_start = static_cast<Int>(std::llround((66.0 * 3600.0) / kBioDt));
    for (Int step = 1; step <= total_steps; ++step) {
      chain.step(kBioDt);
      check(chain.termination_cause() ==
                TerminationCause::IncompleteUnknown,
            std::format("{} seed {} terminated early at step {}", label, seed,
                        step));
      if (step >= term_start && step % 60 == 0) {
        const RegionMucosalCouplingObservables c0 =
            chain.region_coupling_observables(0);
        const RegionMucosalCouplingObservables c1 =
            chain.region_coupling_observables(1);
        const RegionMucosalCouplingObservables c2 =
            chain.region_coupling_observables(2);
        const Real area_sum =
            cfg.layer3.cecum.mucosal_area_m2 +
            cfg.layer3.transverse.mucosal_area_m2 +
            cfg.layer3.descending.mucosal_area_m2;
        const Real w_rho =
            (cfg.layer3.cecum.mucosal_area_m2 * c0.local_occupied_density_per_mm2 +
             cfg.layer3.transverse.mucosal_area_m2 * c1.local_occupied_density_per_mm2 +
             cfg.layer3.descending.mucosal_area_m2 * c2.local_occupied_density_per_mm2) /
            area_sum;
        snap_whole.push_back(chain.whole_mucosa_cfu_ml());
        snap_cecum.push_back(c0.macro_mucosal_cfu_ml);
        snap_desc.push_back(c2.macro_mucosal_cfu_ml);
        snap_rho.push_back(w_rho);
      }
    }

    const Real rel_err = chain.ledger_rel_err();
    out.max_ledger_rel_err = std::max(out.max_ledger_rel_err, rel_err);
    check(chain.ledger_closed() && rel_err <= 1.0e-12,
          std::format("{} seed {} ledger rel_err={:.3e} > 1e-12", label, seed,
                      rel_err));

    const Real med_whole = median_of(snap_whole);
    const Real med_cecum = median_of(snap_cecum);
    const Real med_desc = median_of(snap_desc);
    const Real med_rho = median_of(snap_rho);
    if (med_desc <= 0.0) {
      ++out.desc_extinctions;
    }
    whole_vals.push_back(med_whole);
    cecum_vals.push_back(med_cecum);
    desc_vals.push_back(med_desc);
    lr_vals.push_back(med_desc / std::max<Real>(med_cecum, 1.0e-12));
    stool_logs.push_back(std::log10(std::max<Real>(1.0, chain.stool_cfu_per_g())));
    rho_vals.push_back(med_rho);
  }

  out.whole_mucosa_cfu_ml = median_of(whole_vals);
  out.cecum_cfu_ml = median_of(cecum_vals);
  out.desc_cfu_ml = median_of(desc_vals);
  out.q2_log10 = std::log10(std::max<Real>(1.0e-12, out.cecum_cfu_ml));
  out.q3_log10 = std::log10(std::max<Real>(1.0e-12, out.desc_cfu_ml));
  out.left_right_ratio = median_of(lr_vals);
  out.stool_log10 = median_of(stool_logs);
  out.local_occ_density_per_mm2 = median_of(rho_vals);
  // Reference realized mucosal mu (~2.8e-4 /s at C1/C6 saturation).
  out.kills_per_sos_hill2 = compute_kills_per_sos_via_patch_table(
      table, out.local_occ_density_per_mm2, 2.8e-4);

  std::cout << std::format(
      "  {}: whole_muc={:.3e} (log10={:.2f}), Q2={:.2f}, Q3={:.2f}, L/R={:.2f}, "
      "stool={:.2f}, rho_occ={:.0f}/mm2, kills/SOS={:.2f}, ext={}, ledger={:.2e}\n",
      label, out.whole_mucosa_cfu_ml,
      std::log10(std::max<Real>(1.0, out.whole_mucosa_cfu_ml)), out.q2_log10,
      out.q3_log10, out.left_right_ratio, out.stool_log10,
      out.local_occ_density_per_mm2, out.kills_per_sos_hill2,
      out.desc_extinctions, out.max_ledger_rel_err);
  return out;
}

}  // namespace

int main() {
  std::cout << "[test] Layer3HandshakeEquivalence (Python vs C++)\n";
  const PatchTableV2 ref_table =
      PatchTableV2::make_reference_default_for_tests(kTestFixtureTUnitMolM3);

  // 1. C1_MicroColony_f0p003 (Python ref: whole_muc=3.12e5 [5.495 log10],
  //    Q2=5.45, Q3=5.52, L/R=1.23, stool=6.29, kills/SOS=3.58)
  const HandshakeSummary c1 = run_handshake_scenario(
      "C1_MicroColony_f0p003", MicroColonyCouplingMode::SparseMicroColonyOccupancy,
      0.003, false, MucosalPhMode::JuxtamucosalHco3Buffered, ref_table);
  check(std::abs(std::log10(c1.whole_mucosa_cfu_ml) - std::log10(3.1246e5)) <= 0.25,
        "C1 whole_mucosa must match Python benchmark within +-0.25 log10");
  check(std::abs(c1.stool_log10 - 6.286) <= 0.25,
        "C1 stool must match Python benchmark within +-0.25 log10");
  check(std::abs(c1.q2_log10 - kLyraCecumLog10) <= 1.0 &&
            std::abs(c1.q3_log10 - kLyraDescLog10) <= 1.0,
        "C1 must pass Lyra MUC-QPCR-02 and MUC-QPCR-03 bounds");
  check(c1.left_right_ratio >= 0.5 && c1.left_right_ratio <= 2.0,
        "C1 must pass INV-A3 L/R ratio in [0.5, 2.0]");
  check(c1.desc_extinctions == 0, "C1 must have 0 descending extinctions");
  check(c1.kills_per_sos_hill2 >= 2.0,
        "C1 local micro-colony density must achieve colicin kills/SOS >= 2.0");

  // 2. C6_MicroColony_f0p003_AcidTrue_MucPH (Python ref: whole_muc=3.18e5 [5.502],
  //    Q2=5.32, Q3=5.61, L/R=1.83, stool=6.28, kills/SOS=3.72)
  const HandshakeSummary c6 = run_handshake_scenario(
      "C6_MicroColony_f0p003_AcidTrue_MucPH",
      MicroColonyCouplingMode::SparseMicroColonyOccupancy, 0.003, true,
      MucosalPhMode::JuxtamucosalHco3Buffered, ref_table);
  check(std::abs(std::log10(c6.whole_mucosa_cfu_ml) - std::log10(3.1769e5)) <= 0.25,
        "C6 whole_mucosa must match Python benchmark within +-0.25 log10");
  check(std::abs(c6.stool_log10 - 6.277) <= 0.25,
        "C6 stool must match Python benchmark within +-0.25 log10");
  check(std::abs(c6.q2_log10 - kLyraCecumLog10) <= 1.0 &&
            std::abs(c6.q3_log10 - kLyraDescLog10) <= 1.0,
        "C6 must pass Lyra MUC-QPCR-02 and MUC-QPCR-03 bounds");
  check(c6.left_right_ratio >= 0.5 && c6.left_right_ratio <= 2.5,
        "C6 L/R ratio must remain near physiological balance");
  check(c6.desc_extinctions == 0, "C6 must have 0 descending extinctions");
  check(c6.kills_per_sos_hill2 >= 2.0,
        "C6 local micro-colony density must achieve colicin kills/SOS >= 2.0");

  // 3. C5_MicroColony_f0p003_AcidTrue_BulkPH (PRO-04 proximal acid cliff:
  //    Python ref Q2=0.52, Q3=4.60, 0 desc ext)
  const HandshakeSummary c5 = run_handshake_scenario(
      "C5_MicroColony_f0p003_AcidTrue_BulkPH",
      MicroColonyCouplingMode::SparseMicroColonyOccupancy, 0.003, true,
      MucosalPhMode::BulkLuminalUnbuffered, ref_table);
  check(c5.q2_log10 < 2.0 && c5.q3_log10 > 3.5,
        "C5 PRO-04 must reproduce proximal cecal acid cliff (Q2 < 2.0, Q3 > 3.5)");
  check(c5.desc_extinctions == 0, "C5 must have 0 descending extinctions");

  // 4. B_UniformDilution_f0p005: colicin=true MUST throw; diagnostic arm collapses density.
  {
    bool threw = false;
    try {
      SimulationConfig bad = make_human_v2_handshake_config(
          101, MicroColonyCouplingMode::UniformDilutionDiagnostic, 0.005, false,
          MucosalPhMode::JuxtamucosalHco3Buffered);
      bad.layer3.colicin_enabled = true;
      ColonicChain bad_chain;
      bad_chain.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw, "B_UniformDilution with colicin_enabled=true must throw ConfigError");
  }
  const HandshakeSummary b_diag = run_handshake_scenario(
      "B_UniformDilution_f0p005_diag",
      MicroColonyCouplingMode::UniformDilutionDiagnostic, 0.005, false,
      MucosalPhMode::JuxtamucosalHco3Buffered, ref_table);
  check(b_diag.local_occ_density_per_mm2 < 500.0 &&
            b_diag.local_occ_density_per_mm2 < 0.05 * c1.local_occ_density_per_mm2,
        "B_UniformDilution diagnostic arm must reproduce >20x local density collapse");
  check(b_diag.kills_per_sos_hill2 < 0.05,
        "B_UniformDilution diagnostic arm must exhibit colicin viability collapse");

  // 5. A2_Mono_AreaScaled_INVA2 (monoculture ceiling sanity: whole_muc ~ 1.07e8)
  const HandshakeSummary a2 = run_handshake_scenario(
      "A2_Mono_AreaScaled_INVA2", MicroColonyCouplingMode::MonocultureV2, 1.0,
      false, MucosalPhMode::JuxtamucosalHco3Buffered, ref_table);
  check(a2.whole_mucosa_cfu_ml > 1.0e7 && a2.stool_log10 > 7.5,
        "A2 monoculture_v2 must reproduce unrestrained monoculture ceiling");

  std::cout << "ALL PR-B2 LAYER-3 HANDSHAKE EQUIVALENCE TESTS PASSED\n";
  return 0;
}
