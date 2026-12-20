/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B2):
   Stratified host preset verification (ADV-036 / INTERFACES_V2 §6.3):
     - Catalog completeness for all 9 presets (4 legacy + 5 INTERFACES_V2)
     - Host-scale hydraulic consistency (host_scale_warning == false)
     - 3-tier murine cohort stratification (72 h, dt = 60 s, acid=true,
       juxtamucosal_hco3_buffered pH=7.05):
         stool_log10(murine_gf_dixenic) >
         stool_log10(murine_strep_spf)  >
         stool_log10(murine_conventional_spf)
         with StrepSPF - ConvSPF >= 1.0 log10 CFU/g,
         0 descending colon extinctions, and ledger_rel_err <= 1e-12.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "layer3_config.h"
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
using gutibm::HostScaleConsistency;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Layer3HostPreset;
using gutibm::Layer3RegionConfig;
using gutibm::Real;
using gutibm::RegionMucosalCouplingObservables;
using gutibm::SimulationConfig;
using gutibm::TerminationCause;
using gutibm::apply_layer3_host_preset;
using gutibm::compute_host_scale_consistency;
using gutibm::find_layer3_host_preset;
using gutibm::layer3_host_presets;
using gutibm::interfaces_v2::MucosalPhMode;

namespace {

constexpr Real kBioDt = 60.0;
constexpr Real kHorizon72h = 72.0 * 3600.0;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

void check_near(Real got, Real expected, Real tol, std::string_view label) {
  if (!std::isfinite(got) || std::abs(got - expected) > tol) {
    std::cerr << std::format("FAIL: {} (got {:.12g}, expected {:.12g}, tol {:.3g})\n",
                             label, got, expected, tol);
    std::exit(1);
  }
}

Real median_of(std::vector<Real> vals) {
  check(!vals.empty(), "median_of requires non-empty vector");
  std::ranges::sort(vals);
  const size_t n = vals.size();
  return (n % 2 == 1) ? vals[n / 2] : 0.5 * (vals[n / 2 - 1] + vals[n / 2]);
}

SimulationConfig make_murine_config(std::string_view preset, uint64_t seed) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = seed;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = kHorizon72h;
  cfg.fixes.metabolism.acid_inhibition_enabled = true;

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
  apply_layer3_host_preset(cfg.layer3, preset);
  cfg.layer3.mucosal_ph_mode = MucosalPhMode::JuxtamucosalHco3Buffered;
  cfg.layer3.mucosal_ph_buffered = 7.05;
  return cfg;
}

void test_preset_catalog_and_consistency() {
  std::cout << "[test] StratifiedPresetCatalogAndConsistency\n";
  check(layer3_host_presets().size() >= 9,
        "must register 4 legacy + 5 INTERFACES_V2 host presets");

  constexpr std::array<std::string_view, 4> kLegacy = {
      "human_mri", "murine_consistent", "rat_consistent", "porcine_consistent"};
  for (const std::string_view name : kLegacy) {
    const Layer3HostPreset* p = find_layer3_host_preset(name);
    check(p != nullptr, std::format("legacy preset '{}' missing", name));
    check(!p->is_v2_preset,
          std::format("legacy preset '{}' must keep is_v2_preset == false", name));
  }

  constexpr std::array<std::string_view, 5> kV2 = {
      "human_mri_v2", "murine_gf_dixenic", "murine_strep_spf",
      "murine_conventional_spf", "carnivore_fast"};
  for (const std::string_view name : kV2) {
    const Layer3HostPreset* p = find_layer3_host_preset(name);
    check(p != nullptr, std::format("v2 preset '{}' missing", name));
    check(p->is_v2_preset,
          std::format("v2 preset '{}' must set is_v2_preset == true", name));
    SimulationConfig cfg = InputParser::default_config();
    apply_layer3_host_preset(cfg.layer3, name);
    check(cfg.layer3.interfaces_v2_mode,
          std::format("preset '{}' must enable interfaces_v2_mode", name));
    check(cfg.layer3.scale_pool_exit_by_area_fraction,
          std::format("preset '{}' must enable pool-exit scaling", name));
    const std::vector<Layer3RegionConfig> regs = {
        cfg.layer3.cecum, cfg.layer3.transverse, cfg.layer3.descending};
    const HostScaleConsistency hsc =
        compute_host_scale_consistency(regs, cfg.layer3.stool_g_per_day);
    check(!hsc.host_scale_warning,
          std::format("v2 preset '{}' failed host scale consistency (ratio={:.3f})",
                      name, hsc.hydraulic_to_stool_ratio));
  }

  // Spot-check carnivore_fast and murine_conventional_spf key fields.
  {
    SimulationConfig conv = InputParser::default_config();
    apply_layer3_host_preset(conv.layer3, "murine_conventional_spf");
    check_near(conv.layer3.f_ecoli, 0.005, 1.0e-12, "conv f_ecoli");
    check_near(conv.layer3.lumen_k_scale, 0.15, 1.0e-12, "conv lumen_k_scale");
    check_near(conv.layer3.cecum.background_scfa_mol_m3, 80.0, 1.0e-12,
               "conv cecum SCFA");
    check_near(conv.layer3.descending.inner_penetration, 0.05, 1.0e-12,
               "conv descending inner_penetration");
    check_near(conv.layer3.descending.outer_retention, 0.58, 1.0e-12,
               "conv descending outer_retention");
  }
  {
    SimulationConfig carn = InputParser::default_config();
    apply_layer3_host_preset(carn.layer3, "carnivore_fast");
    check_near(carn.layer3.cecum.transit_h, 1.0, 1.0e-12, "carnivore transit");
    check_near(carn.layer3.stool_g_per_day, 90.0, 1.0e-12, "carnivore stool");
    check_near(carn.layer3.f_ecoli, 0.003, 1.0e-12, "carnivore f_ecoli");
  }
  std::cout << "  PASS\n";
}

struct CohortMetrics {
  Real stool_log10_med = 0.0;
  Real whole_mucosa_log10_med = 0.0;
  Int desc_extinctions = 0;
  Real max_ledger_rel_err = 0.0;
};

CohortMetrics run_murine_cohort(std::string_view preset) {
  constexpr std::array<uint64_t, 3> kSeeds = {202601, 202602, 202603};
  std::vector<Real> stool_logs;
  std::vector<Real> muc_logs;
  CohortMetrics out;
  for (const uint64_t seed : kSeeds) {
    SimulationConfig cfg = make_murine_config(preset, seed);
    ColonicChain chain;
    chain.init(cfg);
    const int rc = chain.run();
    check(rc == gutibm::to_underlying(TerminationCause::HorizonReached),
          std::format("murine preset '{}' seed {} did not reach 72 h", preset,
                      seed));
    const Real rel_err = chain.ledger_rel_err();
    out.max_ledger_rel_err = std::max(out.max_ledger_rel_err, rel_err);
    check(chain.ledger_closed() && rel_err <= 1.0e-12,
          std::format("murine preset '{}' ledger rel_err={:.3e} > 1e-12",
                      preset, rel_err));
    const Real stool = chain.stool_cfu_per_g();
    const Real muc = chain.whole_mucosa_cfu_ml();
    const RegionMucosalCouplingObservables desc =
        chain.region_coupling_observables(2);
    if (desc.macro_mucosal_cfu_ml <= 0.0) {
      ++out.desc_extinctions;
    }
    stool_logs.push_back(std::log10(std::max<Real>(1.0, stool)));
    muc_logs.push_back(std::log10(std::max<Real>(1.0, muc)));
  }
  out.stool_log10_med = median_of(stool_logs);
  out.whole_mucosa_log10_med = median_of(muc_logs);
  return out;
}

void test_murine_three_tier_stratification() {
  std::cout << "[test] MurineThreeTierStratification72h\n";
  const CohortMetrics gf = run_murine_cohort("murine_gf_dixenic");
  const CohortMetrics strep = run_murine_cohort("murine_strep_spf");
  const CohortMetrics conv = run_murine_cohort("murine_conventional_spf");

  std::cout << std::format(
      "  GF stool={:.2f} log10 (muc={:.2f}, ext={}, ledger={:.2e})\n"
      "  StrepSPF stool={:.2f} log10 (muc={:.2f}, ext={}, ledger={:.2e})\n"
      "  ConvSPF stool={:.2f} log10 (muc={:.2f}, ext={}, ledger={:.2e})\n",
      gf.stool_log10_med, gf.whole_mucosa_log10_med, gf.desc_extinctions,
      gf.max_ledger_rel_err, strep.stool_log10_med,
      strep.whole_mucosa_log10_med, strep.desc_extinctions,
      strep.max_ledger_rel_err, conv.stool_log10_med,
      conv.whole_mucosa_log10_med, conv.desc_extinctions,
      conv.max_ledger_rel_err);

  check(gf.desc_extinctions == 0 && strep.desc_extinctions == 0 &&
            conv.desc_extinctions == 0,
        "all 3 murine cohorts must achieve 0 descending colon extinctions");
  check(gf.stool_log10_med > strep.stool_log10_med &&
            strep.stool_log10_med > conv.stool_log10_med,
        "strict monotonic ordering GF > StrepSPF > ConvSPF required");
  check((strep.stool_log10_med - conv.stool_log10_med) >= 1.0,
        std::format("StrepSPF - ConvSPF separation ({:.2f} log10) must be >= 1.0",
                    strep.stool_log10_med - conv.stool_log10_med));
  std::cout << "  PASS\n";
}

}  // namespace

int main() {
  test_preset_catalog_and_consistency();
  test_murine_three_tier_stratification();
  std::cout << "ALL PR-B2 LAYER-3 MURINE PRESET TESTS PASSED\n";
  return 0;
}
