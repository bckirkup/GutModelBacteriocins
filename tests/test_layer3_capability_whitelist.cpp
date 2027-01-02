/* -----------------------------------------------------------------------
   GutIBM – Stage 1 Track C (PR-C1 / C1-06): ADV-013 Capability Whitelist Tests

   Verifies CapabilityContext { LegacyTabulatedLayer3, TrackCEcologyLayer3 }:
     - Legacy tabulated Layer-3 continues rejecting all mechanism knobs.
     - Track C ecology / PatchTableV2 whitelists ONLY parameters actively
       executed by ColicinEcologyEngine (fixes.bacteriocin.{sos_lysis_prob,
       sos_basal_rate, exogenous_decay_rate}, 13 fixes.receptor.* keys,
       immigration.enabled, and prophage.{enabled, lysogen_prevalence_init,
       active_inducible_fraction, k_spont} ONLY when
       layer3.prophage_inducible_hazard_per_s is explicitly JSON-injected).
     - Unexecuted Layer-1 spatial-only fields (cdi.*, motility.*,
       quorum_sensing.*, prophage.{D_virion, virion_retardation, k_adsorb,
       p_lysogeny, virion_burst_size}, bacteriocin.D_free_colicin,
       conjugation.*, mutation.*, mechanics.*, qssa.*) continue failing
       closed with ConfigError.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "input_parser.h"
#include "mechanism_capability.h"

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

int g_failures = 0;

void check(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    ++g_failures;
  }
}

bool contains(const std::vector<std::string>& v, const std::string& key) {
  return std::ranges::find(v, key) != v.end();
}

SimulationConfig make_track_c_cfg() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.n_patches_per_region = 16;
  SimulationConfig::InitialStrain s;
  s.type = 0;
  s.count = 10;
  cfg.initial_strains = {s};
  return cfg;
}

void test_legacy_context_still_rejects() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.layer3.enabled = true;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.02;
  cfg.fixes.receptor.kd_colicinE_btuB = 9.0e-7;
  cfg.immigration.enabled = true;
  cfg.prophage.enabled = true;
  const auto dead = unexecuted_mechanism_params(
      cfg, CapabilityContext::LegacyTabulatedLayer3);
  check(contains(dead, "fixes.bacteriocin.sos_lysis_prob"),
        "Legacy must reject fixes.bacteriocin.sos_lysis_prob");
  check(contains(dead, "fixes.receptor.kd_colicinE_btuB"),
        "Legacy must reject fixes.receptor.kd_colicinE_btuB");
  check(contains(dead, "immigration.enabled"),
        "Legacy must reject immigration.enabled");
  check(contains(dead, "prophage.enabled"),
        "Legacy must reject prophage.enabled");
}

void test_track_c_whitelisted_keys_pass() {
  SimulationConfig cfg = make_track_c_cfg();
  // Whitelisted bacteriocin keys
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.025;
  cfg.fixes.bacteriocin.sos_basal_rate = 2.0e-6;
  cfg.fixes.bacteriocin.exogenous_decay_rate = 3.0e-4;
  // All 13 whitelisted receptor keys
  cfg.fixes.receptor.kd_b12_btuB = 1.5e-6;
  cfg.fixes.receptor.kd_colicinE_btuB = 6.0e-7;
  cfg.fixes.receptor.kd_enterobactin = 1.2e-6;
  cfg.fixes.receptor.kd_colicinB_fepA = 2.5e-6;
  cfg.fixes.receptor.kd_lin_enterobactin = 8.0e-3;
  cfg.fixes.receptor.kd_colicinIa_cirA = 4.0e-6;
  cfg.fixes.receptor.kd_colicinM_fhuA = 3.0e-6;
  cfg.fixes.receptor.kd_ferrichrome = 1.2e-5;
  cfg.fixes.receptor.cirA_linearized_fraction = 0.35;
  cfg.fixes.receptor.kill_rate_colicin = 1.5e-3;
  cfg.fixes.receptor.immunity_factor = 1.0e-4;
  cfg.fixes.receptor.btuB_competitor_conc = 2.0e-6;
  cfg.fixes.receptor.b12_free_fraction = 0.5;
  // Whitelisted immigration toggle
  cfg.immigration.enabled = true;

  const auto dead = unexecuted_mechanism_params(
      cfg, CapabilityContext::TrackCEcologyLayer3);
  check(dead.empty(),
        "Track C must whitelist executed bacteriocin/receptor/immigration keys");

  // Also passes end-to-end ColonicChain::init()
  ColonicChain ch;
  ch.init(cfg);
  check(ch.ecology_v2() != nullptr, "ColonicChain::init succeeded under Track C");
}

void test_track_c_prophage_conditional_whitelist() {
  // Without injected prophage_inducible_hazard_per_s -> prophage.* REJECTED
  {
    SimulationConfig cfg = make_track_c_cfg();
    cfg.prophage.enabled = true;
    cfg.prophage.lysogen_prevalence_init = 0.5;
    cfg.prophage.active_inducible_fraction = 0.4;
    cfg.prophage.k_spont = 1.0e-6;
    const auto dead = unexecuted_mechanism_params(
        cfg, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, "prophage.enabled") &&
              contains(dead, "prophage.lysogen_prevalence_init") &&
              contains(dead, "prophage.active_inducible_fraction") &&
              contains(dead, "prophage.k_spont"),
          "prophage.{enabled,prev,active,k_spont} rejected when hazard not injected");
  }

  // With explicitly injected prophage_inducible_hazard_per_s -> allowed,
  // while spatial-only prophage fields STILL fail closed!
  {
    SimulationConfig cfg = make_track_c_cfg();
    cfg.layer3.prophage_inducible_hazard_per_s = 1.9e-7;  // test-local fixture
    cfg.layer3.has_prophage_inducible_hazard = true;
    cfg.layer3.prophage_recalibration_status =
        "PENDING_POST_FIXPROPHAGE_RECALIBRATION";
    cfg.prophage.enabled = true;
    cfg.prophage.lysogen_prevalence_init = 0.5;
    cfg.prophage.active_inducible_fraction = 0.4;
    cfg.prophage.k_spont = 1.0e-6;
    const auto dead = unexecuted_mechanism_params(
        cfg, CapabilityContext::TrackCEcologyLayer3);
    check(dead.empty(),
          "prophage.{enabled,prev,active,k_spont} whitelisted once hazard injected");

    ColonicChain ch;
    ch.init(cfg);

    // Spatial-only prophage fields MUST still fail closed
    for (const auto& [name, mutator] : std::vector<std::pair<std::string, void(*)(SimulationConfig&)>>{
             {"prophage.D_virion", [](SimulationConfig& c) { c.prophage.D_virion *= 2.0; }},
             {"prophage.virion_retardation", [](SimulationConfig& c) { c.prophage.virion_retardation += 1.0; }},
             {"prophage.k_adsorb", [](SimulationConfig& c) { c.prophage.k_adsorb *= 2.0; }},
             {"prophage.p_lysogeny", [](SimulationConfig& c) { c.prophage.p_lysogeny = 0.25; }},
             {"prophage.virion_burst_size", [](SimulationConfig& c) { c.prophage.virion_burst_size += 10.0; }},
         }) {
      SimulationConfig bad = cfg;
      mutator(bad);
      const auto bad_dead = unexecuted_mechanism_params(
          bad, CapabilityContext::TrackCEcologyLayer3);
      check(contains(bad_dead, name),
            "Spatial-only " + name + " must still be flagged");
      bool threw = false;
      try {
        ColonicChain bad_ch;
        bad_ch.init(bad);
      } catch (const ConfigError&) {
        threw = true;
      }
      check(threw, "ColonicChain::init must throw ConfigError on " + name);
    }
  }
}

void test_track_c_spatial_only_mechanics_fail_closed() {
  const std::vector<std::pair<std::string, void(*)(SimulationConfig&)>> cases = {
      {"cell_bio.cdi.enabled", [](SimulationConfig& c) { c.cell_bio.cdi.enabled = !c.cell_bio.cdi.enabled; }},
      {"cell_bio.motility.enabled", [](SimulationConfig& c) { c.cell_bio.motility.enabled = !c.cell_bio.motility.enabled; }},
      {"quorum_sensing.enabled", [](SimulationConfig& c) { c.quorum_sensing.enabled = true; }},
      {"fixes.bacteriocin.D_free_colicin", [](SimulationConfig& c) { c.fixes.bacteriocin.D_free_colicin *= 2.0; }},
      {"fixes.conjugation.base_transfer_rate", [](SimulationConfig& c) { c.fixes.conjugation.base_transfer_rate *= 2.0; }},
      {"fixes.mutation.bi_duplication_rate", [](SimulationConfig& c) { c.fixes.mutation.bi_duplication_rate *= 2.0; }},
      {"fixes.mechanics.hertz_k", [](SimulationConfig& c) { c.fixes.mechanics.hertz_k *= 2.0; }},
      {"qssa.use_fmm", [](SimulationConfig& c) { c.qssa.use_fmm = !c.qssa.use_fmm; }},
  };
  for (const auto& [name, mutator] : cases) {
    SimulationConfig bad = make_track_c_cfg();
    mutator(bad);
    const auto dead = unexecuted_mechanism_params(
        bad, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, name),
          "Track C must still flag unexecuted spatial parameter: " + name);
    bool threw = false;
    try {
      ColonicChain ch;
      ch.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw, "ColonicChain::init must fail closed on " + name);
  }
}


void test_branch_c_patch_table_v2_whitelist_and_dead_knob_fail_closed() {
  // 1. Coupled Branch C (ecology_v2_enabled + use_patch_table_v2) whitelists
  //    all 3 Branch C keys and initializes cleanly.
  {
    SimulationConfig ok = make_track_c_cfg();
    ok.layer3.use_patch_table_v2 = true;
    ok.layer3.allow_reference_patch_table_v2 = true;
    ok.layer3.patch_table_v2_stratum_supply_mode =
        PatchTableV2StratumSupplyMode::UniformRegional;
    ok.layer3.has_patch_table_v2_stratum_supply_mode = true;
    ok.layer3.patch_table_v2_mc_replicate_seed = 4242;
    ok.layer3.has_patch_table_v2_mc_replicate_seed = true;
    ok.layer3.patch_table_v2_t_unit_scale = 1.15;
    ok.layer3.has_patch_table_v2_t_unit_scale = true;
    const auto dead = unexecuted_mechanism_params(
        ok, CapabilityContext::TrackCEcologyLayer3);
    check(dead.empty(),
          "Branch C coupled mode whitelists all layer3.patch_table_v2_* keys");
    bool init_ok = true;
    try {
      ColonicChain ch;
      ch.init(ok);
    } catch (const ConfigError&) {
      init_ok = false;
    }
    check(init_ok, "Branch C coupled config initializes ColonicChain cleanly");
  }

  // 2. Inactive mode (use_patch_table_v2 = false) flags Branch C keys as dead.
  {
    SimulationConfig bad = make_track_c_cfg();
    bad.layer3.use_patch_table_v2 = false;
    bad.layer3.has_patch_table_v2_stratum_supply_mode = true;
    bad.layer3.patch_table_v2_mc_replicate_seed = 99;
    bad.layer3.has_patch_table_v2_mc_replicate_seed = true;
    bad.layer3.patch_table_v2_t_unit_scale = 1.5;
    bad.layer3.has_patch_table_v2_t_unit_scale = true;
    const auto dead = unexecuted_mechanism_params(
        bad, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, "layer3.patch_table_v2_stratum_supply_mode") &&
              contains(dead, "layer3.patch_table_v2_mc_replicate_seed") &&
              contains(dead, "layer3.patch_table_v2_t_unit_scale"),
          "Uncoupled Track C rejects all 3 layer3.patch_table_v2_* keys");
    bool threw = false;
    try {
      ColonicChain ch;
      ch.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "ColonicChain::init fails closed on Branch C keys when use_patch_table_v2=false");
  }

  // 3. Conflicting manual k_micro_per_mm2 override fails closed in coupled mode.
  for (int which = 0; which < 2; ++which) {
    SimulationConfig bad = make_track_c_cfg();
    bad.layer3.use_patch_table_v2 = true;
    bad.layer3.allow_reference_patch_table_v2 = true;
    if (which == 0) {
      bad.layer3.has_k_micro_per_mm2 = true;
    } else {
      bad.layer3.cecum.has_k_micro_per_mm2 = true;
      bad.layer3.cecum.k_micro_per_mm2 = {1.0e4, 1.0e4, 1.0e4};
    }
    const auto dead = unexecuted_mechanism_params(
        bad, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, which == 0 ? "layer3.k_micro_per_mm2"
                                    : "layer3.cecum.k_micro_per_mm2"),
          "Branch C coupled mode flags conflicting k_micro_per_mm2 override");
    bool threw = false;
    try {
      ColonicChain ch;
      ch.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "ColonicChain::init fails closed on conflicting k_micro_per_mm2 in Branch C");
  }

  // 4. Spatial-only Layer-1 knobs remain fail-closed in Branch C coupled mode.
  {
    SimulationConfig bad = make_track_c_cfg();
    bad.layer3.use_patch_table_v2 = true;
    bad.layer3.allow_reference_patch_table_v2 = true;
    bad.enabled_fixes.emplace_back("fix_mechanics");
    const auto dead = unexecuted_mechanism_params(
        bad, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, "enabled_fixes"),
          "Branch C coupled mode still rejects spatial-only enabled_fixes");
  }
}

}  // namespace

int main() {
  std::cout << "=== Layer-3 ADV-013 Capability Whitelist Tests ===\n";
  test_legacy_context_still_rejects();
  test_track_c_whitelisted_keys_pass();
  test_track_c_prophage_conditional_whitelist();
  test_track_c_spatial_only_mechanics_fail_closed();
  test_branch_c_patch_table_v2_whitelist_and_dead_knob_fail_closed();
  {
    SimulationConfig pt_only = InputParser::default_config();
    pt_only.layer3.enabled = true;
    pt_only.layer3.use_patch_table_v2 = true;
    pt_only.layer3.ecology_v2_enabled = false;
    pt_only.immigration.enabled = true;
    const auto dead = unexecuted_mechanism_params(
        pt_only, CapabilityContext::TrackCEcologyLayer3);
    check(contains(dead, "immigration.enabled"),
          "PatchTableV2-only without ecology_v2_enabled must reject immigration.enabled");
  }
  if (g_failures > 0) {
    std::cerr << g_failures << " capability whitelist check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All ADV-013 capability whitelist tests passed.\n";
  return 0;
}
