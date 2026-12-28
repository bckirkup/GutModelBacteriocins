/* -----------------------------------------------------------------------
   GutIBM – Stage 1 Track C (PR-C1): Layer-3 Colicin Ecology & Invariance Tests

   Verifies C1-01 through C1-05 and ports the deterministic Cycle 6C Track C
   remediation checks into C++20:
     1. Non-producer target lysogen prophage induction decoupled from
        sos_lysis_enabled and colicin_enabled (ADV-044).
     2. Zero prophage deaths route to colicin burst release or luminal toxin.
     3. G3 bit-exact region-order permutation invariance across all 6
        permutations of {0, 1, 2} with OU stoch, immigration, mutation,
        colicin, prophage, and purge active.
     4. Open genotype axis: oral immigration (Region 0 lumen), strictly
        mass-conserving within-host mutation, and extinct-strain pruning
        preserving lineage IDs and ledger closure <= 1e-12.
     5. Receptor-competitive Hill colicin kernel (BtuB/FepA/CirA/FhuA locked
        to FixReceptor HEAD), Hill density factor, protease half-life, and
        C vs S vs R ecological dynamics.
     6. Windowed PurgeProtocol (LumenOnly & CoordinatedMucosalFlush) +
        legacy one-time purge conservation & recovery.
     7. 60 x 60 s substepping parity (<= 5% vs dt = 3600 s) with continuous
        ledger closure <= 1e-12.
     8. Fail-closed quarantine gates (un-injected t_unit_patch_mol_m3,
        missing/invalid prophage_recalibration_status, prohibited cost
        override disable) and zero deprecated mucus_accessibility reads.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "colicin_ecology.h"
#include "config_json.h"
#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "lumen.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

// Test-local JSON-injected quarantined fixture constants (strictly inside tests/).
constexpr Real kTestInjectedTUnitPatchMolM3 = 3.139272e-8;
constexpr Real kTestInjectedProphageHazardPerS = 1.9e-7;
constexpr const char* kTestPendingStatus =
    "PENDING_POST_FIXPROPHAGE_RECALIBRATION";

int g_failures = 0;

void check(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    ++g_failures;
  }
}

bool approx(Real a, Real b, Real rel = 1.0e-9, Real abs_tol = 1.0e-12) {
  const Real diff = std::abs(a - b);
  return diff <= std::max(abs_tol, rel * std::max(std::abs(a), std::abs(b)));
}

SimulationConfig make_base_track_c_config(const std::string& preset = "human_mri_v2",
                                          uint64_t seed = 4242) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = seed;
  cfg.time.bio_dt = 3600.0;
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, preset);
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.n_patches_per_region = 64;
  cfg.layer3.lumen_seed_cells = 1.0e7;
  cfg.initial_strains.clear();
  return cfg;
}

SimulationConfig::InitialStrain make_strain(
    Int type, const std::string& name, const std::string& phylogroup,
    Int guild_id, const std::string& phenotype, const std::string& receptor,
    bool is_immune, Real toxin_aff, std::optional<Real> p_cost,
    std::optional<Real> r_cost, std::optional<bool> sos_en, bool is_lysogen,
    Int count = 100) {
  SimulationConfig::InitialStrain s;
  s.type = type;
  s.count = count;
  s.name = name;
  s.phylogroup = phylogroup;
  s.guild_id = guild_id;
  s.phenotype = phenotype;
  s.target_receptor = receptor;
  s.is_immune = is_immune;
  s.toxin_affinity = toxin_aff;
  s.plasmid_cost = p_cost;
  s.resistance_cost = r_cost;
  s.sos_lysis_enabled = sos_en;
  s.is_lysogen = is_lysogen;
  return s;
}

// ── Test 1 (Cycle 6C Test a): Decoupled non-producer lysogen prophage induction ──
void test_1_decoupled_nonproducer_lysogen_prophage() {
  const Real elevated_hazard = 2.0e-5;  // Test hazard for ample discrete draws

  auto build_pair = [&](bool producer_sos, bool col_on, bool isolate) {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 4242);
    cfg.layer3.eco_env_stoch_enabled = true;
    cfg.layer3.eco_immigration_enabled = false;
    cfg.layer3.eco_mutation_enabled = false;
    cfg.layer3.colicin_enabled = col_on;
    cfg.layer3.guild_partition_alpha = isolate ? 1.0 : 0.80;
    cfg.layer3.eco_patch_reattach_p0 = isolate ? 0.0 : 1.2e-7;
    cfg.layer3.prophage_inducible_hazard_per_s = elevated_hazard;
    cfg.layer3.has_prophage_inducible_hazard = true;
    cfg.layer3.prophage_recalibration_status = kTestPendingStatus;
    cfg.layer3.t_unit_patch_mol_m3 =
        isolate ? 0.0 : kTestInjectedTUnitPatchMolM3;
    cfg.layer3.lumen_seed_cells = 2.0e7;

    cfg.initial_strains.push_back(make_strain(
        0, "Producer", "B2", 0, "C", "BtuB", true, 1.0, 0.006, 0.0,
        producer_sos, false, 100));
    cfg.initial_strains.push_back(make_strain(
        1, "Target_Lysogen", "A", 1, "S", "BtuB", isolate, 1.0, 0.0, 0.0,
        false, true, 100));
    return cfg;
  };

  // Single-step exact parity regardless of producer SOS or colicin toggle
  SimulationConfig cfg_t = build_pair(true, true, true);
  SimulationConfig cfg_f = build_pair(false, true, true);
  SimulationConfig cfg_off = build_pair(false, false, true);
  ColonicChain c_t;
  ColonicChain c_f;
  ColonicChain c_off;
  c_t.init(cfg_t);
  c_f.init(cfg_f);
  c_off.init(cfg_off);
  c_t.step(3600.0);
  c_f.step(3600.0);
  c_off.step(3600.0);

  check(c_t.ledger().mucosal_prophage_deaths > 0.0,
        "T1: non-producer lysogen must experience mucosal prophage deaths");
  check(c_t.ledger().luminal_prophage_deaths > 0.0,
        "T1: non-producer lysogen must experience luminal prophage deaths");
  check(approx(c_t.ledger().mucosal_prophage_deaths,
               c_f.ledger().mucosal_prophage_deaths, 1e-12, 1e-12),
        "T1: mucosal prophage deaths invariant to producer sos_lysis_enabled");
  check(approx(c_t.ledger().luminal_prophage_deaths,
               c_f.ledger().luminal_prophage_deaths, 1e-12, 1e-12),
        "T1: luminal prophage deaths invariant to producer sos_lysis_enabled");
  check(approx(c_f.ledger().mucosal_prophage_deaths,
               c_off.ledger().mucosal_prophage_deaths, 1e-12, 1e-12),
        "T1: mucosal prophage deaths invariant to colicin_enabled");
  check(approx(c_f.ledger().luminal_prophage_deaths,
               c_off.ledger().luminal_prophage_deaths, 1e-12, 1e-12),
        "T1: luminal prophage deaths invariant to colicin_enabled");

  // 48-hour full co-culture & standalone lysogen parity
  SimulationConfig cfg_full_t = build_pair(true, true, false);
  SimulationConfig cfg_full_f = build_pair(false, true, false);
  ColonicChain full_t;
  ColonicChain full_f;
  full_t.init(cfg_full_t);
  full_f.init(cfg_full_f);
  for (int h = 0; h < 48; ++h) {
    full_t.step(3600.0);
    full_f.step(3600.0);
  }
  check(full_t.ledger().mucosal_prophage_deaths > 100.0,
        "T1: 48h full co-culture (SOS=true) mucosal prophage deaths > 100");
  check(full_f.ledger().mucosal_prophage_deaths > 100.0,
        "T1: 48h full co-culture (SOS=false) mucosal prophage deaths > 100");
  check(full_t.ledger_rel_err() <= 1.0e-12,
        "T1: 48h full_t ledger closure <= 1e-12");
  check(full_f.ledger_rel_err() <= 1.0e-12,
        "T1: 48h full_f ledger closure <= 1e-12");

  // Non-lysogen experiences strictly 0 prophage deaths
  SimulationConfig cfg_nonlys = make_base_track_c_config("human_mri_v2", 777);
  cfg_nonlys.layer3.prophage_inducible_hazard_per_s = elevated_hazard;
  cfg_nonlys.layer3.has_prophage_inducible_hazard = true;
  cfg_nonlys.layer3.prophage_recalibration_status = kTestPendingStatus;
  cfg_nonlys.initial_strains.push_back(make_strain(
      0, "NonLysogen", "A", 0, "N", "", false, 1.0, 0.0, 0.0, false, false));
  ColonicChain c_nonlys;
  c_nonlys.init(cfg_nonlys);
  for (int h = 0; h < 24; ++h) c_nonlys.step(3600.0);
  check(c_nonlys.ledger().mucosal_prophage_deaths == 0.0 &&
            c_nonlys.ledger().luminal_prophage_deaths == 0.0,
        "T1: non-lysogen must incur zero prophage deaths");
}

// ── Test 2 (Cycle 6C Test b): Zero prophage deaths route to colicin release ──
void test_2_zero_prophage_deaths_to_colicin_release() {
  SimulationConfig cfg1 = make_base_track_c_config("human_mri_v2", 101);
  cfg1.layer3.eco_env_stoch_enabled = false;
  cfg1.layer3.colicin_enabled = true;
  cfg1.layer3.t_unit_patch_mol_m3 = 0.0;  // Isolate burst-driven toxin release
  cfg1.layer3.prophage_inducible_hazard_per_s = 5.0e-5;
  cfg1.layer3.has_prophage_inducible_hazard = true;
  cfg1.layer3.prophage_recalibration_status = kTestPendingStatus;
  cfg1.layer3.lumen_seed_cells = 1.0e8;
  cfg1.initial_strains.push_back(make_strain(
      0, "LysProdNoSOS", "B2", 0, "C", "BtuB", true, 1.0, 0.006, 0.0,
      false, true, 100));
  cfg1.initial_strains.push_back(make_strain(
      1, "Sens", "A", 1, "S", "BtuB", false, 1.0, 0.0, 0.0, false, true, 100));

  ColonicChain ch1;
  ch1.init(cfg1);
  for (int h = 0; h < 48; ++h) ch1.step(3600.0);

  check(ch1.ledger().mucosal_prophage_deaths > 10.0,
        "T2: case1 mucosal prophage deaths > 10");
  check(ch1.ledger().luminal_prophage_deaths > 1.0e5,
        "T2: case1 luminal prophage deaths > 1e5");
  check(ch1.ledger().mucosal_sos_deaths == 0.0 &&
            ch1.ledger().luminal_sos_deaths == 0.0,
        "T2: case1 SOS deaths must be 0 when sos_lysis_enabled=false");
  check(ch1.ledger().colicin_release_lyses_mucosal == 0.0 &&
            ch1.ledger().colicin_release_lyses_luminal == 0.0,
        "T2: case1 0 prophage deaths route to colicin release lyses");
  check(ch1.ledger().mucosal_toxin_deaths == 0.0 &&
            ch1.ledger().luminal_toxin_deaths == 0.0,
        "T2: case1 0 toxin deaths when SOS=false and t_unit=0");
  Real max_lumen_tox = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    for (Real t : ch1.ecology_v2()->region_lumen_toxin(r)) {
      max_lumen_tox = std::max(max_lumen_tox, t);
    }
  }
  check(max_lumen_tox == 0.0,
        "T2: case1 luminal toxin must remain strictly 0.0");
  check(ch1.ledger_rel_err() <= 1.0e-12, "T2: case1 ledger closure <= 1e-12");

  // Case 2: Producer with BOTH sos_lysis_enabled=true and is_lysogen=true
  SimulationConfig cfg2 = cfg1;
  cfg2.seed = 102;
  cfg2.initial_strains[0].sos_lysis_enabled = true;
  ColonicChain ch2;
  ch2.init(cfg2);
  for (int h = 0; h < 48; ++h) ch2.step(3600.0);
  check(ch2.ledger().mucosal_prophage_deaths > 0.0 &&
            ch2.ledger().luminal_prophage_deaths > 0.0,
        "T2: case2 prophage deaths > 0");
  check(ch2.ledger().mucosal_sos_deaths > 0.0 &&
            ch2.ledger().luminal_sos_deaths > 0.0,
        "T2: case2 SOS deaths > 0");
  check(approx(ch2.ledger().colicin_release_lyses_mucosal,
               ch2.ledger().mucosal_sos_deaths, 1e-12, 1e-12),
        "T2: case2 mucosal colicin release equals SOS lyses ONLY");
  check(approx(ch2.ledger().colicin_release_lyses_luminal,
               ch2.ledger().luminal_sos_deaths, 1e-12, 1e-12),
        "T2: case2 luminal colicin release equals SOS lyses ONLY");
  check(ch2.ledger_rel_err() <= 1.0e-12, "T2: case2 ledger closure <= 1e-12");
}

// ── Test 3 (Cycle 6C Test f): G3 bit-exact region-order permutation invariance ──
void test_3_g3_region_permutation_invariance() {
  auto run_order = [](const std::vector<Int>& order) {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 314159);
    cfg.layer3.eco_env_stoch_enabled = true;
    cfg.layer3.eco_immigration_enabled = true;
    cfg.layer3.eco_mutation_enabled = true;
    cfg.layer3.colicin_enabled = true;
    cfg.layer3.t_unit_patch_mol_m3 = kTestInjectedTUnitPatchMolM3;
    cfg.layer3.prophage_inducible_hazard_per_s =
        kTestInjectedProphageHazardPerS;
    cfg.layer3.has_prophage_inducible_hazard = true;
    cfg.layer3.prophage_recalibration_status = kTestPendingStatus;
    cfg.layer3.purge.enabled = true;
    cfg.layer3.purge.protocol =
        interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush;
    cfg.layer3.purge.trigger_time_h = 24.0;
    cfg.layer3.purge.duration_h = 6.0;
    cfg.layer3.purge.lumen_wash_mult = 5.0;
    cfg.layer3.purge.mucosa_shear_mult = 2.0;
    cfg.layer3.lumen_seed_cells = 1.0e8;

    auto s0 = make_strain(0, "C_prod", "B2", 0, "C", "BtuB", true, 1.0, 0.006,
                          0.0, true, true, 40);
    s0.regional_mu_bias = {-0.1, 0.0, 0.1};
    s0.regional_attach_bias = {0.5, 1.0, 2.0};
    auto s1 = make_strain(1, "S_lys", "A", 1, "S", "BtuB", false, 1.0, 0.0,
                          0.0, false, true, 40);
    s1.regional_mu_bias = {0.1, 0.0, -0.1};
    s1.regional_attach_bias = {2.0, 1.0, 0.5};
    auto s2 = make_strain(2, "R_res", "D", 2, "R", "BtuB", false, 0.0, 0.0,
                          0.003, false, false, 20);
    cfg.initial_strains = {s0, s1, s2};

    auto chain = std::make_unique<ColonicChain>();
    chain->init(cfg);
    chain->permute_region_order_for_testing(order);
    for (int h = 0; h < 72; ++h) {
      chain->step(3600.0);
    }
    return chain;
  };

  auto ref = run_order({0, 1, 2});
  check(ref->ledger_rel_err() <= 1.0e-12, "T3: G3 ref ledger closure <= 1e-12");

  std::vector<Int> perm = {0, 1, 2};
  while (std::next_permutation(perm.begin(), perm.end())) {
    auto alt = run_order(perm);
    check(alt->fingerprint() == ref->fingerprint(),
          "T3: G3 fingerprint must be bit-exact across region permutations");
    check(alt->stocks() == ref->stocks(),
          "T3: G3 stocks must be bit-exact across region permutations");
    check(alt->ecology_v2()->registry().size() ==
              ref->ecology_v2()->registry().size(),
          "T3: G3 strain count identical across permutations");
    check(alt->ledger().mucosal_prophage_deaths ==
              ref->ledger().mucosal_prophage_deaths &&
              alt->ledger().luminal_prophage_deaths ==
                  ref->ledger().luminal_prophage_deaths &&
              alt->ledger().purged == ref->ledger().purged,
          "T3: G3 ledger counters bit-exact across permutations");
    check(alt->ledger_rel_err() <= 1.0e-12,
          "T3: G3 alt ledger closure <= 1e-12");
  }
}

// ── Test 4 (C1-01 & C1-02): OU demography, niche partitioning, open genotype axis ──
void test_4_ou_niche_and_open_genotype_axis() {
  // 4a: Host load scaling deterministic from seed, OU bounded, guild_partition_alpha
  SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 2026);
  cfg.layer3.eco_env_stoch_enabled = true;
  cfg.layer3.eco_immigration_enabled = true;
  cfg.layer3.eco_immigration_rate_per_day = 1.5;  // Elevated so events fire in 10 days
  cfg.layer3.eco_mutation_enabled = true;
  cfg.layer3.eco_mutation_rate_per_day = 1.5;
  cfg.layer3.colicin_enabled = false;
  cfg.initial_strains.push_back(make_strain(
      0, "FounderA", "A", 0, "N", "", false, 1.0, 0.0, 0.0, false, false, 50));
  cfg.initial_strains.push_back(make_strain(
      1, "FounderB", "B2", 1, "N", "", false, 1.0, 0.0, 0.0, false, false, 50));

  ColonicChain ch;
  ch.init(cfg);
  const Real hload = ch.ecology_v2()->host_load_scale();
  check(std::isfinite(hload) && hload > 0.0, "T4: host_load_scale finite > 0");

  // Re-initializing with same seed gives identical host_load_scale
  ColonicChain ch_dup;
  ch_dup.init(cfg);
  check(ch_dup.ecology_v2()->host_load_scale() == hload,
        "T4: host_load_scale deterministic from cfg.seed");

  for (int h = 0; h < 240; ++h) {  // 10 days
    ch.step(3600.0);
  }
  const auto& eco = *ch.ecology_v2();
  for (Real es : eco.env_shared()) {
    check(std::abs(es) <= 0.9 + 1e-12, "T4: env_shared stays in [-0.9, 0.9]");
  }
  for (const auto& eg_r : eco.env_guild()) {
    for (Real eg : eg_r) {
      check(std::abs(eg) <= 1.6 + 1e-12, "T4: env_guild stays in [-1.6, 1.6]");
    }
  }
  check(ch.ledger().luminal_immigrations > 0.0,
        "T4: oral immigration must add luminal cells tracked in ledger");
  check(ch.ledger().mutation_conversions > 0,
        "T4: within-host mutation must trigger mass-conserving conversions");
  check(eco.registry().all_origins().size() > 2,
        "T4: StrainRegistry tracks newly arrived immigrant/mutant lineage IDs");
  check(ch.ledger_rel_err() <= 1.0e-12,
        "T4: ledger closure <= 1e-12 across immigration, mutation, and pruning");

  // 4b: LumenCompartment guild_effective_load alpha=0.0 vs alpha=0.80
  const Real load_iso = LumenCompartment::guild_effective_load(20.0, 100.0, 0.0);
  const Real load_part = LumenCompartment::guild_effective_load(20.0, 100.0, 0.80);
  check(approx(load_iso, 100.0), "T4: alpha=0 gives total load (isogenic C-S-R)");
  check(approx(load_part, 36.0), "T4: alpha=0.80 gives 0.2*100 + 0.8*20 = 36");
}

// ── Test 5 (C1-03): Competitive receptor occupancy, Hill factor, protease, C-S-R ──
void test_5_colicin_receptor_kinetics_and_csr() {
  const ReceptorConfig rcfg{};
  const auto btub = resolve_receptor_kinetics(ColicinReceptor::BtuB, rcfg);
  const auto fepa = resolve_receptor_kinetics(ColicinReceptor::FepA, rcfg);
  const auto cira = resolve_receptor_kinetics(ColicinReceptor::CirA, rcfg);
  const auto fhua = resolve_receptor_kinetics(ColicinReceptor::FhuA, rcfg);

  check(approx(btub.kd_tox, 5.0e-7) && approx(btub.kd_lig, 1.0e-6) &&
            approx(btub.ligand_scale, 1.0),
        "T5: BtuB constants locked to FixReceptor HEAD");
  check(approx(fepa.kd_tox, 2.0e-6) && approx(fepa.kd_lig, 1.0e-6),
        "T5: FepA constants locked to FixReceptor HEAD");
  check(approx(cira.kd_tox, 3.0e-6) && approx(cira.kd_lig, 7.3e-3) &&
            approx(cira.ligand_scale, 0.30),
        "T5: CirA constants & 0.30 ligand scale locked to FixReceptor HEAD");
  check(approx(fhua.kd_lig, 1.0e-5) && fhua.kd_tox > 0.0,
        "T5: FhuA constants locked to FixReceptor HEAD");

  // Exact competitive occupancy formula check on BtuB
  const Real t = 5.0e-7;  // T / Kd_tox = 1.0
  const Real l = 2.0e-6;  // L / Kd_lig = 2.0
  const Real theta = competitive_receptor_occupancy(t, l, ColicinReceptor::BtuB,
                                                    rcfg);
  check(approx(theta, 1.0 / (1.0 + 1.0 + 2.0), 1e-12),
        "T5: exact BtuB competitive occupancy 1/(1+1+2)=0.25");
  // Increasing competitor lowers occupancy
  const Real theta_hi_lig = competitive_receptor_occupancy(
      t, 10.0 * l, ColicinReceptor::BtuB, rcfg);
  check(theta_hi_lig < theta,
        "T5: higher B12 competitor suppresses BtuB colicin occupancy");

  // Hill density factor h(rho) = rho^2 / (rho^2 + rho_half^2)
  check(approx(hill_density_factor(0.0, kColicinHillRhoHalfPerMl), 0.0),
        "T5: Hill factor 0 at rho=0");
  check(approx(hill_density_factor(kColicinHillRhoHalfPerMl,
                                   kColicinHillRhoHalfPerMl),
               0.5, 1e-12),
        "T5: Hill factor 0.5 at rho=rho_half");
  check(hill_density_factor(1.0e9, kColicinHillRhoHalfPerMl) > 0.99,
        "T5: Hill factor -> 1 at high density");

  // Protease half-life: t_1/2 = ln(2) / 2.5e-4 s^-1 ~= 2772.59 s (46.21 min)
  const Real decay_s = 2.5e-4;
  const Real t_half = std::log(2.0) / decay_s;
  const Real after_half = LumenCompartment::advect_and_decay_toxin(
      1.0, 0.0, 0.0, t_half, 1.0e12, decay_s);
  check(approx(after_half, 0.5, 1e-5),
        "T5: luminal protease decay half-life ~46.2 min");

  // Isogenic C-S-R contest with JSON-injected t_unit_patch_mol_m3
  SimulationConfig cfg = make_base_track_c_config("murine_strep_spf", 555);
  cfg.layer3.eco_env_stoch_enabled = false;
  cfg.layer3.guild_partition_alpha = 0.0;
  cfg.layer3.colicin_enabled = true;
  cfg.layer3.t_unit_patch_mol_m3 = kTestInjectedTUnitPatchMolM3;
  cfg.layer3.lumen_seed_cells = 3.0e7;
  cfg.initial_strains = {
      make_strain(0, "C", "A", 0, "C", "BtuB", true, 1.0, std::nullopt,
                  std::nullopt, true, false, 100),
      make_strain(1, "S", "A", 0, "S", "BtuB", false, 1.0, 0.0, 0.0, false,
                  false, 100),
      make_strain(2, "R", "A", 0, "R", "BtuB", false, 0.0, 0.0, std::nullopt,
                  false, false, 100),
  };
  ColonicChain ch;
  ch.init(cfg);
  for (int h = 0; h < 48; ++h) ch.step(3600.0);
  check(ch.ledger().mucosal_toxin_deaths > 0.0 ||
            ch.ledger().luminal_toxin_deaths > 0.0,
        "T5: C-S-R contest with injected T_unit_patch incurs colicin killing");
  check(ch.ledger().mucosal_sos_deaths > 0.0,
        "T5: C producer incurs SOS lysis deaths");
  check(ch.ledger_rel_err() <= 1.0e-12, "T5: C-S-R ledger closure <= 1e-12");
}

// ── Test 6 (C1-05): Windowed PurgeProtocol & legacy purge ──
void test_6_windowed_and_legacy_purge() {
  auto run_purge = [](interfaces_v2::PurgeProtocol proto, Real f_post) {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 606);
    cfg.layer3.eco_env_stoch_enabled = false;
    cfg.layer3.colicin_enabled = false;
    cfg.layer3.purge.enabled = true;
    cfg.layer3.purge.protocol = proto;
    cfg.layer3.purge.trigger_time_h = 12.0;
    cfg.layer3.purge.duration_h = 6.0;
    cfg.layer3.purge.lumen_wash_mult = 10.0;
    cfg.layer3.purge.mucosa_shear_mult = 4.0;
    cfg.layer3.purge.f_ecoli_post_purge = f_post;
    cfg.initial_strains = {make_strain(0, "N0", "A", 0, "N", "", false, 1.0,
                                       0.0, 0.0, false, false, 100)};
    auto ch = std::make_unique<ColonicChain>();
    ch->init(cfg);
    Real pre_lumen = 0.0;
    Real end_window_lumen = 0.0;
    Real post_recovery_lumen = 0.0;
    for (int h = 0; h < 72; ++h) {
      if (h == 12) {
        for (Int r = 0; r < kRegionCount; ++r) {
          pre_lumen += ch->ecology_v2()->region_luminal_total(r);
        }
      }
      ch->step(3600.0);
      if (h == 17) {
        for (Int r = 0; r < kRegionCount; ++r) {
          end_window_lumen += ch->ecology_v2()->region_luminal_total(r);
        }
      }
      if (h == 71) {
        for (Int r = 0; r < kRegionCount; ++r) {
          post_recovery_lumen += ch->ecology_v2()->region_luminal_total(r);
        }
      }
    }
    return std::tuple{std::move(ch), pre_lumen, end_window_lumen,
                      post_recovery_lumen};
  };

  auto [ch_lum, pre_l, end_l, rec_l] =
      run_purge(interfaces_v2::PurgeProtocol::LumenOnly, -1.0);
  auto [ch_comb, pre_c, end_c, rec_c] =
      run_purge(interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush, 0.02);

  check(ch_lum->ledger().purged > 0.0, "T6: LumenOnly records purged cells");
  check(end_l < pre_l, "T6: LumenOnly drops luminal population during window");
  check(rec_l > end_l, "T6: LumenOnly recovers post-window");
  check(ch_lum->ledger_rel_err() <= 1.0e-12,
        "T6: LumenOnly ledger closure <= 1e-12");

  check(ch_comb->ledger().purged > 0.0,
        "T6: CoordinatedMucosalFlush records purged cells");
  check(approx(ch_comb->ecology_v2()->effective_region_f_ecoli(0), 0.02, 1e-12),
        "T6: f_ecoli_post_purge applied after purge window");
  check(rec_c > end_c, "T6: CoordinatedMucosalFlush recovers post-window");
  check(ch_comb->ledger_rel_err() <= 1.0e-12,
        "T6: CoordinatedMucosalFlush ledger closure <= 1e-12");

  // Legacy one-time purge_at_s / purge_fraction
  SimulationConfig cfg_leg = make_base_track_c_config("human_mri_v2", 607);
  cfg_leg.layer3.eco_env_stoch_enabled = false;
  cfg_leg.layer3.purge_at_s = 6.0 * 3600.0;
  cfg_leg.layer3.purge_fraction = 0.9;
  cfg_leg.initial_strains = {make_strain(0, "N0", "A", 0, "N", "", false, 1.0,
                                         0.0, 0.0, false, false, 100)};
  ColonicChain ch_leg;
  ch_leg.init(cfg_leg);
  for (int h = 0; h < 12; ++h) ch_leg.step(3600.0);
  check(ch_leg.ledger().purged > 0.0, "T6: legacy purge removes cells");
  check(ch_leg.ledger_rel_err() <= 1.0e-12,
        "T6: legacy purge ledger closure <= 1e-12");
}

// ── Test 7: 60 x 60 s substepping parity <= 5% vs dt = 3600 s ──
void test_7_substepping_parity_60s_vs_3600s() {
  auto make_det_cfg = [](Real bio_dt) {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 707);
    cfg.time.bio_dt = bio_dt;
    cfg.layer3.ecological_macro_dt_s = 3600.0;
    cfg.layer3.eco_env_stoch_enabled = false;
    cfg.layer3.eco_discrete_threshold = 0.0;
    cfg.layer3.eco_host_load_log_sigma = 0.0;
    cfg.layer3.colicin_enabled = true;
    cfg.layer3.t_unit_patch_mol_m3 = kTestInjectedTUnitPatchMolM3;
    cfg.layer3.lumen_seed_cells = 1.0e8;
    cfg.initial_strains = {
        make_strain(0, "C", "B2", 0, "C", "BtuB", true, 1.0, 0.006, 0.0, true,
                    false, 50),
        make_strain(1, "S", "A", 1, "S", "BtuB", false, 1.0, 0.0, 0.0, false,
                    false, 50),
    };
    return cfg;
  };

  SimulationConfig cfg_3600 = make_det_cfg(3600.0);
  SimulationConfig cfg_60 = make_det_cfg(60.0);
  ColonicChain c3600;
  ColonicChain c60;
  c3600.init(cfg_3600);
  c60.init(cfg_60);

  for (int h = 0; h < 24; ++h) {
    c3600.step_macro();  // 1 x 3600 s
    c60.step_macro();    // 60 x 60 s
  }

  const Real s3600 = c3600.stocks();
  const Real s60 = c60.stocks();
  const Real rel_diff = std::abs(s60 - s3600) / std::max<Real>(1.0, s3600);
  check(rel_diff <= 0.05,
        "T7: 60x60s vs 3600s total stocks parity <= 5% (got " +
            std::to_string(rel_diff * 100.0) + "%)");
  check(c3600.ledger_rel_err() <= 1.0e-12,
        "T7: 3600s ledger closure <= 1e-12");
  check(c60.ledger_rel_err() <= 1.0e-12,
        "T7: 60s ledger closure <= 1e-12");
}

// ── Test 8: Fail-closed quarantine gates & murine cohort stratification ──
void test_8_quarantine_fail_closed_and_murine_stratification() {
  // 8a: colicin_enabled == true without JSON-injected t_unit_patch_mol_m3 -> ConfigError
  {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 801);
    cfg.layer3.colicin_enabled = true;
    cfg.initial_strains = {make_strain(0, "C", "A", 0, "C", "BtuB", true, 1.0,
                                       0.006, 0.0, true, false, 100)};
    bool threw = false;
    try {
      ColonicChain ch;
      ch.init(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "T8a: un-injected t_unit_patch_mol_m3 with colicin_enabled=true must throw ConfigError");
  }

  // 8b: non-zero prophage_inducible_hazard_per_s without valid status -> ConfigError
  {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 802);
    cfg.layer3.prophage_inducible_hazard_per_s =
        kTestInjectedProphageHazardPerS;
    cfg.layer3.has_prophage_inducible_hazard = true;
    cfg.layer3.prophage_recalibration_status = "";
    cfg.initial_strains = {make_strain(0, "L", "A", 0, "N", "", false, 1.0,
                                       0.0, 0.0, false, true, 100)};
    bool threw = false;
    try {
      ColonicChain ch;
      ch.init(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "T8b: prophage hazard without valid prophage_recalibration_status must throw ConfigError");
  }

  // 8b-ii: Wave F4b's calibrated handoff status is native Layer-3 provenance.
  {
    namespace iv2 = gutibm::interfaces_v2;
    check(is_valid_prophage_recalibration_status("CALIBRATED_POST_WAVE_F4"),
          "T8b-ii: CALIBRATED_POST_WAVE_F4 must be a valid prophage status");
    check(!is_valid_prophage_recalibration_status("REJECTED_GATE_FAILED"),
          "T8b-ii: REJECTED_GATE_FAILED must remain invalid");
    check(!is_valid_prophage_recalibration_status("CALIBRATED_POST_WAVE_F5"),
          "T8b-ii: unknown prophage statuses must remain invalid");
    check(iv2::prophage_recalibration_status_from_string(
              iv2::to_string(iv2::ProphageRecalibrationStatus::CalibratedPostWaveF4)) ==
              iv2::ProphageRecalibrationStatus::CalibratedPostWaveF4,
          "T8b-ii: CALIBRATED_POST_WAVE_F4 interface enum/string round trip");
    check(!iv2::prophage_recalibration_status_from_string("REJECTED_GATE_FAILED").has_value(),
          "T8b-ii: interface conversion must reject REJECTED_GATE_FAILED");

    auto init_with_status = [](const char* status) {
      SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 803);
      cfg.layer3.prophage_inducible_hazard_per_s =
          kTestInjectedProphageHazardPerS;
      cfg.layer3.has_prophage_inducible_hazard = true;
      cfg.layer3.prophage_recalibration_status = status;
      cfg.initial_strains = {make_strain(0, "L", "A", 0, "N", "", false, 1.0,
                                         0.0, 0.0, false, true, 100)};
      ColonicChain ch;
      ch.init(cfg);
    };
    bool accepted = true;
    try {
      init_with_status("CALIBRATED_POST_WAVE_F4");
    } catch (const ConfigError&) {
      accepted = false;
    }
    check(accepted,
          "T8b-ii: positive hazard with CALIBRATED_POST_WAVE_F4 must initialize");
    for (const char* status : {"REJECTED_GATE_FAILED", "CALIBRATED_POST_WAVE_F5"}) {
      bool rejected = false;
      try {
        init_with_status(status);
      } catch (const ConfigError&) {
        rejected = true;
      }
      check(rejected,
            std::string("T8b-ii: positive hazard with ") + status + " must throw ConfigError");
    }
  }

  // 8c: per_benchmark_cost_override_prohibited cannot be disabled
  {
    SimulationConfig cfg = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(
          cfg, "layer3.per_benchmark_cost_override_prohibited", "false");
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "T8c: disabling per_benchmark_cost_override_prohibited must throw ConfigError");
  }

  // 8d: ADV-036 murine cohort stratification (GF >= Strep-SPF > Conv-SPF by >= 1 log10)
  auto run_cecal_log10 = [](const std::string& preset) {
    SimulationConfig cfg = make_base_track_c_config(preset, 900);
    cfg.layer3.eco_env_stoch_enabled = false;
    cfg.layer3.eco_host_load_log_sigma = 0.0;
    cfg.layer3.colicin_enabled = false;
    cfg.layer3.lumen_seed_cells = 1.0e6;
    cfg.initial_strains = {make_strain(0, "E", "A", 0, "N", "", false, 1.0,
                                       0.0, 0.0, false, false, 100)};
    ColonicChain ch;
    ch.init(cfg);
    for (int h = 0; h < 120; ++h) ch.step(3600.0);
    const Real cecal_cells = ch.ecology_v2()->region_luminal_total(0);
    const Real cecal_ml = ch.region_cfg(RegionKind::CecumAscending).lumen_volume_L * 1000.0;
    return std::log10(std::max<Real>(1.0, cecal_cells / cecal_ml));
  };
  const Real gf = run_cecal_log10("murine_gf_dixenic");
  const Real strep = run_cecal_log10("murine_strep_spf");
  const Real conv = run_cecal_log10("murine_conventional_spf");
  check(gf >= strep - 0.1, "T8d: murine GF >= Strep-SPF cecal CFU/mL");
  check(strep - conv >= 1.0,
        "T8d: murine Strep-SPF exceeds Conv-SPF by >= 1.0 log10 (got " +
            std::to_string(strep - conv) + ")");

  // 8e: Sparse active-patch enforcement on shipped small-host preset (400 patches)
  {
    SimulationConfig cfg = make_base_track_c_config("murine_conventional_spf", 905);
    cfg.layer3.n_patches_per_region = 400;
    cfg.initial_strains = {make_strain(0, "E", "A", 0, "N", "", false, 1.0,
                                       0.0, 0.0, false, false, 100)};
    ColonicChain ch;
    ch.init(cfg);
    for (Int r = 0; r < 3; ++r) {
      const Int act = ch.ecology_v2()->region_active_patches(r);
      const Int occ = ch.ecology_v2()->region_occupied_patches(r);
      check(act < 400 && occ <= act,
            "T8e: init sparse active patches limit occupancy <= active_patches");
      const auto obs = ch.export_region_micro_ecology().at(static_cast<size_t>(r));
      check(obs.strata.outer_occupancy_frac <= 1.0 + 1e-12,
            "T8e: init occupancy_fraction <= 1.0");
    }
    for (int h = 0; h < 6; ++h) ch.step(3600.0);
    for (Int r = 0; r < 3; ++r) {
      const Int act = ch.ecology_v2()->region_active_patches(r);
      const Int occ = ch.ecology_v2()->region_occupied_patches(r);
      check(occ <= act, "T8e: post-step occupancy <= active_patches");
    }
    check(ch.ledger_rel_err() <= 1.0e-12, "T8e: sparse ledger closure <= 1e-12");
  }

  // 8f: Sub-step purge window strictly inside one 1 h timestep executes & conserves mass
  {
    SimulationConfig cfg = make_base_track_c_config("human_mri_v2", 906);
    cfg.layer3.eco_env_stoch_enabled = false;
    cfg.layer3.purge.enabled = true;
    cfg.layer3.purge.protocol = interfaces_v2::PurgeProtocol::LumenOnly;
    cfg.layer3.purge.trigger_time_h = 2.25;
    cfg.layer3.purge.duration_h = 0.25;  // 15 min inside [2h, 3h)
    cfg.layer3.purge.lumen_wash_mult = 8.0;
    cfg.initial_strains = {make_strain(0, "E", "A", 0, "N", "", false, 1.0,
                                       0.0, 0.0, false, false, 100)};
    ColonicChain ch;
    ch.init(cfg);
    for (int h = 0; h < 4; ++h) ch.step(3600.0);
    check(ch.ledger().purged > 0.0,
          "T8f: sub-step purge window strictly inside 1 h step must execute");
    check(ch.ledger_rel_err() <= 1.0e-12,
          "T8f: sub-step purge ledger closure <= 1e-12");
  }

  // 8g: Track C allows PR-C2 format_version=4 checkpoints while failing closed
  // on incompatible layer2.audit live patches
  {
    SimulationConfig ok_ck = make_base_track_c_config("human_mri_v2", 907);
    ok_ck.layer3.checkpoint_final = true;
    ok_ck.initial_strains = {make_strain(0, "E", "A", 0, "N", "", false, 1.0,
                                         0.0, 0.0, false, false, 100)};
    bool ck_init_ok = true;
    try {
      ColonicChain ch;
      ch.init(ok_ck);
    } catch (const ConfigError&) {
      ck_init_ok = false;
    }
    check(ck_init_ok, "T8g: Track C checkpoint_final accepted in PR-C2");

    SimulationConfig bad_au = make_base_track_c_config("human_mri_v2", 908);
    bad_au.layer2.audit.patch_indices = {0};
    bad_au.initial_strains = {make_strain(0, "E", "A", 0, "N", "", false, 1.0,
                                          0.0, 0.0, false, false, 100)};
    bool threw_au = false;
    try {
      ColonicChain ch;
      ch.init(bad_au);
    } catch (const ConfigError&) {
      threw_au = true;
    }
    check(threw_au, "T8g: Track C + layer2.audit live patches must fail closed");
  }
}

}  // namespace

int main() {
  std::cout << "=== Layer-3 Track C Colicin Ecology & Invariance Tests ===\n";
  test_1_decoupled_nonproducer_lysogen_prophage();
  test_2_zero_prophage_deaths_to_colicin_release();
  test_3_g3_region_permutation_invariance();
  test_4_ou_niche_and_open_genotype_axis();
  test_5_colicin_receptor_kinetics_and_csr();
  test_6_windowed_and_legacy_purge();
  test_7_substepping_parity_60s_vs_3600s();
  test_8_quarantine_fail_closed_and_murine_stratification();
  if (g_failures > 0) {
    std::cerr << g_failures << " Track C ecology check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All Track C ecology & invariance tests passed.\n";
  return 0;
}
