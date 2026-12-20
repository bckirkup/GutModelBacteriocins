/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A3):
   Unit tests for decoupled smooth mucus barrier parameters, 2D patch
   lattice dispersal, genotype-aware dual-stratum PatchTableV2 ecology,
   G3 order-invariance & exact ledger conservation, COL-06 coexistence,
   ADV-019 sparse-vs-dense sign flip, basal-area scaling, outer-stratum
   deposition contract, and config parser fail-closed validation.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "layer3_config.h"
#include "error.h"
#include "input_parser.h"
#include "patch_table_v2.h"
#include "path_utils.h"
#include "random.h"
#include "segment.h"
#include "simulation.h"
#include "types.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <numeric>
#include <ranges>
#include <string>
#include <string_view>
#include <vector>

using gutibm::Agent;
using gutibm::ColonicChain;
using gutibm::ConfigError;
using gutibm::TerminationCause;
using gutibm::Vec3;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Layer2Config;
using gutibm::MucusSegment;
using gutibm::PatchType;
using gutibm::Real;
using gutibm::RNG;
using gutibm::SegmentEcologySummary;
using gutibm::SimulationConfig;
using gutibm::StrainColicinRole;
using gutibm::layer2::PatchTableV2;

namespace {

constexpr Real kBioDt = 60.0;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

template <typename Fn>
void expect_config_error(Fn&& fn, std::string_view label) {
  bool caught = false;
  try {
    fn();
  } catch (const ConfigError&) {
    caught = true;
  }
  check(caught, label);
}

SimulationConfig::InitialStrain make_strain(Int type_id,
                                            Int count,
                                            bool producer,
                                            bool resistant) {
  SimulationConfig::InitialStrain s;
  s.type = type_id;
  s.count = count;
  s.mu_max = 3.5e-4;
  if (producer) {
    s.plasmids.emplace_back("ColE2");
  }
  s.receptor_expression["BtuB"] = resistant ? 0.0 : 1.0;
  return s;
}

SimulationConfig make_base_option_b_config(Int n_patches,
                                           bool two_strain_only) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = 424242;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = 86400.0;
  cfg.initial_strains.clear();
  cfg.initial_strains.push_back(make_strain(0, 10, true, false));
  cfg.initial_strains.push_back(make_strain(1, 10, false, false));
  if (!two_strain_only) {
    cfg.initial_strains.push_back(make_strain(2, 10, false, true));
  }

  Layer2Config& l2 = cfg.layer2;
  l2.enabled = true;
  l2.n_patches = n_patches;
  l2.patch_lateral_m = 60.0e-6;
  l2.patch_depth_m = 150.0e-6;
  l2.mucus_thickness_m = 150.0e-6;
  l2.crypt = {0.0, 0.10, 5.6e-6, 1.0};
  l2.exposed_proximal = {1.0, 0.50, 2.8e-5, 1.0};
  l2.exposed_distal = {0.0, 0.50, 5.6e-5, 1.0};
  l2.initial_patch_fraction = 1.0;
  l2.initial_founder_cells = 20;
  l2.bloom_factor = 0.0;
  l2.use_patch_table_v2 = true;
  l2.allow_reference_patch_table_v2 = true;
  l2.genotype_aware_tabulated = true;
  l2.use_dualzone_150um_stratum = true;
  l2.colicin_receptor = "BtuB";
  l2.colicin_ligand_conc_mol_m3 = 1.0e-9;
  l2.sos_basal_lysis_rate_per_s = 1.0e-5;
  l2.inner_penetration = 0.5;
  l2.outer_retention = 0.5;
  return cfg;
}

void enable_tabulated_colicin(Layer2Config& l2) {
  l2.colicin_enabled = true;
  l2.t_unit_patch_mol_m3 = 3.0e-8;
  l2.t_unit_recalibration_status = "PENDING_POST_TRACK_D_RECALIBRATION";
}

void step_n(MucusSegment& seg, Int steps, Real dt) {
  for (Int i = 0; i < steps; ++i) {
    seg.step(dt);
  }
}

// ── Test 1: DecoupledMucusNoKinkSweep ────────────────────────────────────────

void test_decoupled_mucus_no_kink_sweep() {
  std::cout << "[test] DecoupledMucusNoKinkSweep\n";

  // Verify legacy sentinel preserves legacy mucus_accessibility bit-identically.
  {
    SimulationConfig cfg = InputParser::default_config();
    cfg.layer2.enabled = true;
    cfg.layer2.n_patches = 10;
    MucusSegment seg;
    seg.init(cfg);
    check(!seg.has_decoupled_mucus(),
          "default sentinel -1 must keep legacy mucus mode");
    check(std::abs(seg.pool_exit_rate_scale() - 1.0) < 1e-12,
          "legacy neutral mucus_accessibility=0.5 must give pool_exit_scale=1");
  }

  // Sweep outer_retention across [0.0, 1.0] including fine neighborhood of 0.50.
  const std::array<Real, 9> r_grid = {0.0,  0.25, 0.45, 0.49, 0.50,
                                      0.51, 0.55, 0.75, 1.0};
  std::vector<Real> totals;
  totals.reserve(r_grid.size());

  for (const Real r_out : r_grid) {
    SimulationConfig cfg = make_base_option_b_config(4, true);
    cfg.layer2.inner_penetration = 0.5;
    cfg.layer2.outer_retention = r_out;
    cfg.layer2.contraction_rate_per_min = 0.5;
    cfg.layer2.sos_basal_lysis_rate_per_s = 0.0;
    cfg.layer2.strain_colicin_roles = {StrainColicinRole::Neutral,
                                       StrainColicinRole::Neutral};

    MucusSegment seg;
    seg.init(cfg);
    check(seg.has_decoupled_mucus(), "decoupled mucus must be active");

    // Verify locked INTERFACES_V2 C^1 smooth barrier scaling laws directly.
    using enum PatchType;
    const Real expected_exit = std::max<Real>(1.0 - 0.85 * r_out, 0.15);
    const Real expected_wash = 1.0 - 0.75 * r_out;
    const Real expected_disrupt = 1.0 - 0.80 * r_out;
    const Real expected_entrain = 1.0 - 0.85 * r_out;
    check(std::abs(seg.pool_exit_rate_scale() - expected_exit) < 1e-12,
          "pool_exit_rate_scale must equal max(1 - 0.85 * r_out, 0.15)");
    check(std::abs(seg.effective_single_cell_loss_per_s(ExposedProximal) -
                   cfg.layer2.exposed_proximal.single_cell_loss_per_s *
                       expected_wash) < 1e-12,
          "exposed single-cell loss must scale smoothly by 1 - 0.75 * r_out");
    check(std::abs(seg.effective_disruption_prob(ExposedProximal) -
                   cfg.layer2.exposed_proximal.disruption_prob *
                       expected_disrupt) < 1e-12,
          "exposed disruption_prob must scale smoothly by 1 - 0.80 * r_out");
    check(std::abs(seg.effective_agent_loss_fraction(ExposedProximal) -
                   cfg.layer2.agent_loss_fraction * expected_entrain) < 1e-12,
          "exposed agent_loss_fraction must scale smoothly by 1 - 0.85 * r_out");

    step_n(seg, 360, kBioDt);  // 6 hours
    const SegmentEcologySummary sum = seg.ecology_summary();
    check(seg.ledger_closed(), "ledger must close during decoupled sweep");
    totals.push_back(sum.inner_cells + sum.outer_cells + sum.pool_cells);
  }

  for (size_t i = 1; i < totals.size(); ++i) {
    check(totals[i] >= totals[i - 1],
          "total biomass must increase monotonically with outer_retention");
  }
  // Check C1 continuity across the former a = 0.50 kink (indices 3, 4, 5).
  const Real slope_left = (totals[4] - totals[3]) / 0.01;
  const Real slope_right = (totals[5] - totals[4]) / 0.01;
  const Real slope_ratio = slope_right / std::max<Real>(1e-9, slope_left);
  check(slope_ratio > 0.85 && slope_ratio < 1.25,
        "decoupled outer_retention sweep must have no kink at 0.50");

  // Linear steric inner_penetration sweep across [0.0, 1.0].
  const std::array<Real, 5> alpha_grid = {0.0, 0.25, 0.50, 0.75, 1.0};
  std::vector<Real> inner_totals;
  for (const Real alpha : alpha_grid) {
    SimulationConfig cfg = make_base_option_b_config(4, true);
    cfg.layer2.inner_penetration = alpha;
    cfg.layer2.outer_retention = 0.5;
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.sos_basal_lysis_rate_per_s = 0.0;
    cfg.layer2.strain_colicin_roles = {StrainColicinRole::Neutral,
                                       StrainColicinRole::Neutral};
    MucusSegment seg;
    seg.init(cfg);
    check(std::abs(seg.accessibility_penetration_scale() - alpha) < 1e-12,
          "accessibility_penetration_scale must be linear in inner_penetration");
    step_n(seg, 180, kBioDt);
    inner_totals.push_back(seg.ecology_summary().inner_cells);
  }
  check(inner_totals.front() == 0.0,
        "inner_penetration=0 must maintain sterile inner mucus");
  for (size_t i = 1; i < inner_totals.size(); ++i) {
    check(inner_totals[i] > inner_totals[i - 1],
          "inner biomass must increase monotonically with inner_penetration");
  }
  std::cout << "  PASS (slope_ratio@0.50=" << slope_ratio
            << ", inner@0=" << inner_totals.front()
            << ", inner@1=" << inner_totals.back() << ")\n";
}

// ── Test 2: G3_OrderInvarianceAndLedger ──────────────────────────────────────

void test_g3_order_invariance_and_ledger() {
  std::cout << "[test] G3_OrderInvarianceAndLedger\n";

  const auto make_lattice_cfg = [](bool periodic) {
    SimulationConfig cfg = make_base_option_b_config(36, false);
    cfg.layer2.lattice_enabled = true;
    cfg.layer2.lattice_nx = 6;
    cfg.layer2.lattice_ny = 6;
    cfg.layer2.lattice_p_local = 0.85;
    cfg.layer2.lattice_periodic_bc = periodic;
    cfg.layer2.contraction_rate_per_min = 0.2;
    cfg.layer2.crypt = {0.2, 0.10, 5.6e-6, 2.0};
    cfg.layer2.exposed_proximal = {0.5, 0.40, 2.8e-5, 1.0};
    cfg.layer2.exposed_distal = {0.3, 0.50, 5.6e-5, 0.5};
    return cfg;
  };

  const SimulationConfig cfg = make_lattice_cfg(true);
  std::vector<Int> canonical(36);
  std::iota(canonical.begin(), canonical.end(), 0);
  std::vector<Int> reversed = canonical;
  std::ranges::reverse(reversed);
  std::vector<Int> strided;
  strided.reserve(36);
  for (Int i = 0; i < 36; ++i) {
    strided.push_back((i * 7 + 5) % 36);
  }

  MucusSegment seg_canon;
  MucusSegment seg_rev;
  MucusSegment seg_stride;
  seg_canon.init(cfg);
  seg_rev.init(cfg);
  seg_stride.init(cfg);

  seg_rev.permute_patch_order_for_testing(reversed);
  seg_stride.permute_patch_order_for_testing(strided);

  step_n(seg_canon, 180, kBioDt);
  step_n(seg_rev, 180, kBioDt);
  step_n(seg_stride, 180, kBioDt);

  const uint64_t fp_canon = seg_canon.fingerprint();
  const uint64_t fp_rev = seg_rev.fingerprint();
  const uint64_t fp_stride = seg_stride.fingerprint();
  check(fp_canon == fp_rev,
        "G3 order-invariance failed between canonical and reversed order");
  check(fp_canon == fp_stride,
        "G3 order-invariance failed between canonical and strided order");
  check(seg_canon.ledger_closed(), "periodic lattice ledger must close");
  check(seg_canon.max_ledger_rel_err() < 1.0e-9,
        "periodic lattice max_ledger_rel_err must be < 1e-9");

  // Verify lattice snapshots expose all 36 patches with valid (ix, iy) coords.
  const auto snaps = seg_canon.lattice_patch_snapshots();
  check(snaps.size() == 36, "lattice_patch_snapshots must contain all patches");
  for (size_t i = 0; i < snaps.size(); ++i) {
    check(snaps[i].patch_id == static_cast<uint16_t>(i), "snapshot patch_id");
    check(snaps[i].ix == static_cast<uint8_t>(i % 6), "snapshot ix coord");
    check(snaps[i].iy == static_cast<uint8_t>(i / 6), "snapshot iy coord");
  }

  // Also verify reflective (non-periodic) BC preserves conservation & G3.
  const SimulationConfig cfg_refl = make_lattice_cfg(false);
  MucusSegment seg_refl_a;
  MucusSegment seg_refl_b;
  seg_refl_a.init(cfg_refl);
  seg_refl_b.init(cfg_refl);
  seg_refl_b.permute_patch_order_for_testing(reversed);
  step_n(seg_refl_a, 120, kBioDt);
  step_n(seg_refl_b, 120, kBioDt);
  check(seg_refl_a.fingerprint() == seg_refl_b.fingerprint(),
        "G3 order-invariance failed under reflective lattice BC");
  check(seg_refl_a.max_ledger_rel_err() < 1.0e-9,
        "reflective lattice max_ledger_rel_err must be < 1e-9");

  std::cout << "  PASS (fp=" << fp_canon
            << ", max_ledger_rel_err=" << seg_canon.max_ledger_rel_err()
            << ")\n";
}

// ── Test 3: COL06_LocalVsGlobalCoexistence ───────────────────────────────────

struct CoexistenceOutcome {
  Real f_c = 0.0;
  Real f_s = 0.0;
  Real f_r = 0.0;
  bool all_three_coexist = false;
};

CoexistenceOutcome run_col06_arm(Real p_local, uint64_t seed) {
  constexpr Int kNx = 12;
  constexpr Int kNy = 12;
  constexpr Int kPatches = kNx * kNy;

  SimulationConfig cfg = make_base_option_b_config(kPatches, false);
  enable_tabulated_colicin(cfg.layer2);
  cfg.seed = seed;
  cfg.layer2.lattice_enabled = true;
  cfg.layer2.lattice_nx = kNx;
  cfg.layer2.lattice_ny = kNy;
  cfg.layer2.lattice_p_local = p_local;
  cfg.layer2.lattice_periodic_bc = true;
  cfg.layer2.patch_lateral_m = 60.0e-6;
  cfg.layer2.inner_penetration = 0.0;  // outer-mucus 2D lawn
  cfg.layer2.outer_retention = 0.80;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.exposed_proximal = {1.0, 0.0, 6.8e-6, 3.5};
  cfg.layer2.reattach_prob_per_transit = 0.45;
  cfg.layer2.establish_prob_single = 0.10;
  cfg.layer2.establish_ratio = 10.0;
  cfg.layer2.transit_half_life_s = 3600.0;
  cfg.layer2.sos_basal_lysis_rate_per_s = 4.0e-6;
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_founder_cells = 0;

  MucusSegment seg;
  seg.init(cfg);
  seg.set_allow_empty_survival(true);

  // Place 4 clonal founder patches per strain (C, S, R) without overlap.
  RNG rng(seed);
  std::vector<Int> perm(static_cast<size_t>(kPatches));
  std::iota(perm.begin(), perm.end(), 0);
  for (size_t i = perm.size() - 1; i > 0; --i) {
    const auto j = static_cast<size_t>(rng.randint(0, static_cast<Int>(i)));
    std::swap(perm[i], perm[j]);
  }
  for (Int s = 0; s < 3; ++s) {
    std::vector n_in(3, Real{0.0});
    std::vector n_out(3, Real{0.0});
    n_out[static_cast<size_t>(s)] = 60.0;
    for (Int k = 0; k < 4; ++k) {
      seg.set_patch_strain_counts(perm[static_cast<size_t>(s * 4 + k)],
                                  n_in, n_out);
    }
  }

  // Simulate 168 h (7 days) with dt = 300 s (2016 steps).
  step_n(seg, 2016, 300.0);
  check(seg.ledger_closed(), "COL-06 conservation ledger must close");

  const SegmentEcologySummary sum = seg.ecology_summary();
  const Real tot = sum.cells_by_strain[0] + sum.cells_by_strain[1] +
                   sum.cells_by_strain[2];
  CoexistenceOutcome out;
  if (tot > 0.0) {
    out.f_c = sum.cells_by_strain[0] / tot;
    out.f_s = sum.cells_by_strain[1] / tot;
    out.f_r = sum.cells_by_strain[2] / tot;
    out.all_three_coexist =
        out.f_c > 0.01 && out.f_s > 0.01 && out.f_r > 0.01;
  }
  return out;
}

void test_col06_local_vs_global_coexistence() {
  std::cout << "[test] COL06_LocalVsGlobalCoexistence\n";
  constexpr std::array<uint64_t, 4> kSeeds = {101, 202, 303, 404};
  Int global_coexist = 0;
  Int local_coexist = 0;
  for (const uint64_t seed : kSeeds) {
    const auto g = run_col06_arm(0.0, seed);
    const auto l = run_col06_arm(0.95, seed);
    if (g.all_three_coexist) ++global_coexist;
    if (l.all_three_coexist) ++local_coexist;
  }
  check(global_coexist == 0,
        "COL-06 global mixing (p_local=0) must collapse 3-strain coexistence");
  check(local_coexist >= 2,
        "COL-06 local Moore dispersal (p_local=0.95) must sustain 3-strain "
        "coexistence");
  std::cout << "  PASS (global_coexist=" << global_coexist << "/4"
            << ", local_coexist=" << local_coexist << "/4)\n";
}

// ── Test 4: ADV019_SparseVsDenseSignFlip ─────────────────────────────────────

struct Adv019Outcome {
  Real delta_f_c = 0.0;
  Real r_kill = 0.0;
};

Adv019Outcome run_adv019_arm(Real supply_mult) {
  SimulationConfig cfg = make_base_option_b_config(4, true);
  enable_tabulated_colicin(cfg.layer2);
  cfg.layer2.exposed_proximal = {1.0, 0.0, 1.0e-5, supply_mult};
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.inner_penetration = 0.5;
  cfg.layer2.outer_retention = 0.5;
  cfg.layer2.sos_basal_lysis_rate_per_s = 1.0e-5;
  cfg.layer2.initial_founder_cells = 20;

  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 1440, kBioDt);  // 24 hours
  check(seg.ledger_closed(), "ADV-019 conservation ledger must close");

  Adv019Outcome out;
  out.delta_f_c = seg.delta_f_producer();
  out.r_kill =
      seg.cum_colicin_kills() / std::max<Real>(1e-12, seg.cum_sos_lyses());
  return out;
}

void test_adv019_sparse_vs_dense_sign_flip() {
  std::cout << "[test] ADV019_SparseVsDenseSignFlip\n";
  const auto sparse = run_adv019_arm(0.5);
  const auto dense = run_adv019_arm(3.0);

  check(sparse.delta_f_c < 0.0,
        "ADV-019 sparse arm must yield negative delta_f_producer");
  check(sparse.r_kill < 1.0,
        "ADV-019 sparse arm must yield R_kill < 1.0");
  check(dense.delta_f_c > 0.0,
        "ADV-019 dense arm must yield positive delta_f_producer");
  check(dense.r_kill > 1.0,
        "ADV-019 dense arm must yield R_kill > 1.0");
  std::cout << "  PASS (sparse df_C=" << sparse.delta_f_c
            << ", R_kill=" << sparse.r_kill
            << "; dense df_C=" << dense.delta_f_c
            << ", R_kill=" << dense.r_kill << ")\n";
}

// ── Test 5: AreaScalingAndOuterDepositionContract ────────────────────────────

void test_area_scaling_and_outer_deposition_contract() {
  std::cout << "[test] AreaScalingAndOuterDepositionContract\n";

  // (a) Depth invariance (zero volume scaling): 100 um vs 300 um depth with
  // identical basal area must yield bit-identical trajectory & ecology summary.
  SimulationConfig cfg_shallow = make_base_option_b_config(4, true);
  cfg_shallow.layer2.patch_depth_m = 100.0e-6;
  cfg_shallow.layer2.mucus_thickness_m = 100.0e-6;
  cfg_shallow.layer2.contraction_rate_per_min = 0.0;

  SimulationConfig cfg_deep = cfg_shallow;
  cfg_deep.layer2.patch_depth_m = 300.0e-6;
  cfg_deep.layer2.mucus_thickness_m = 300.0e-6;

  MucusSegment seg_shallow;
  MucusSegment seg_deep;
  seg_shallow.init(cfg_shallow);
  seg_deep.init(cfg_deep);
  step_n(seg_shallow, 360, kBioDt);
  step_n(seg_deep, 360, kBioDt);

  const SegmentEcologySummary sum_shallow = seg_shallow.ecology_summary();
  const SegmentEcologySummary sum_deep = seg_deep.ecology_summary();
  check(seg_shallow.fingerprint() == seg_deep.fingerprint(),
        "PatchTableV2 mode must be strictly invariant to patch_depth_m (zero "
        "volume scaling)");
  check(std::abs(sum_shallow.segment_area_mm2 - sum_deep.segment_area_mm2) <
            1e-12,
        "segment_area_mm2 must not depend on patch depth");

  // (b) 4x basal area (2x lateral pitch) must scale steady-state capacity ~4x
  // while keeping intensive areal density nearly invariant.
  SimulationConfig cfg_wide = cfg_shallow;
  cfg_wide.layer2.patch_lateral_m = 120.0e-6;
  cfg_wide.layer2.initial_founder_cells = 80;
  cfg_wide.layer2.sos_basal_lysis_rate_per_s = 0.0;
  cfg_wide.layer2.strain_colicin_roles = {StrainColicinRole::Neutral,
                                          StrainColicinRole::Neutral};
  cfg_wide.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;

  SimulationConfig cfg_narrow = cfg_wide;
  cfg_narrow.layer2.patch_lateral_m = 60.0e-6;
  cfg_narrow.layer2.initial_founder_cells = 20;

  MucusSegment seg_narrow;
  MucusSegment seg_wide;
  seg_narrow.init(cfg_narrow);
  seg_wide.init(cfg_wide);
  step_n(seg_narrow, 1440, kBioDt);
  step_n(seg_wide, 1440, kBioDt);

  const SegmentEcologySummary sum_narrow = seg_narrow.ecology_summary();
  const SegmentEcologySummary sum_wide = seg_wide.ecology_summary();
  const Real area_ratio =
      sum_wide.segment_area_mm2 / sum_narrow.segment_area_mm2;
  const Real cell_ratio = (sum_wide.inner_cells + sum_wide.outer_cells) /
                          (sum_narrow.inner_cells + sum_narrow.outer_cells);
  check(std::abs(area_ratio - 4.0) < 1e-12,
        "doubling lateral pitch must quadruple segment_area_mm2");
  check(std::abs(cell_ratio - 4.0) < 0.05,
        "quadrupling basal area must scale carrying capacity by 4x");

  // (c) deposit_to_outer_stratum must respect inner_penetration=0 steric barrier.
  SimulationConfig cfg_sterile = make_base_option_b_config(4, true);
  cfg_sterile.layer2.inner_penetration = 0.0;
  cfg_sterile.layer2.outer_retention = 0.6;
  cfg_sterile.layer2.contraction_rate_per_min = 0.0;
  cfg_sterile.layer2.initial_patch_fraction = 0.0;
  cfg_sterile.layer2.initial_founder_cells = 0;

  MucusSegment seg_sterile;
  seg_sterile.init(cfg_sterile);
  seg_sterile.set_allow_empty_survival(true);
  seg_sterile.deposit_to_outer_stratum({0.0, 200.0});
  step_n(seg_sterile, 120, kBioDt);
  const SegmentEcologySummary sum_sterile = seg_sterile.ecology_summary();
  check(sum_sterile.inner_cells == 0.0,
        "deposit_to_outer_stratum must never bypass inner_penetration=0");
  check(sum_sterile.outer_cells > 0.0,
        "deposited cells must persist in outer stratum");
  check(seg_sterile.max_ledger_rel_err() < 1.0e-9,
        "outer deposition must preserve exact conservation ledger");

  // With inner_penetration > 0, deposited outer cells smoothly enter inner mucus.
  SimulationConfig cfg_perm = cfg_sterile;
  cfg_perm.layer2.inner_penetration = 0.8;
  MucusSegment seg_perm;
  seg_perm.init(cfg_perm);
  seg_perm.set_allow_empty_survival(true);
  seg_perm.deposit_to_outer_stratum({0.0, 200.0});
  step_n(seg_perm, 120, kBioDt);
  check(seg_perm.ecology_summary().inner_cells > 0.0,
        "positive inner_penetration must permit outer->inner transfer");

  std::cout << "  PASS (area_ratio=" << area_ratio
            << ", cell_ratio=" << cell_ratio
            << ", sterile_inner=" << sum_sterile.inner_cells << ")\n";
}

// ── Test 6: ConfigParserAndFailClosedValidation ──────────────────────────────

void test_config_parser_and_fail_closed_validation() {
  std::cout << "[test] ConfigParserAndFailClosedValidation\n";

  // Write a temporary valid PatchTableV2 JSON file via secure_temp_file.
  const std::string tmp_table_path =
      gutibm::secure_temp_file("gutibm_pr_a3_ptv2_");
  {
    std::ofstream ofs(tmp_table_path, std::ios::trunc);
    ofs << PatchTableV2::make_reference_json_for_tests();
  }

  // Parse all new layer2.* JSON keys via InputParser::parse_json.
  const std::string json_text = std::format(
      "{{\n"
      "  \"seed\": 77,\n"
      "  \"layer2\": {{\n"
      "    \"enabled\": true,\n"
      "    \"n_patches\": 16,\n"
      "    \"inner_penetration\": 0.35,\n"
      "    \"outer_retention\": 0.72,\n"
      "    \"lattice_enabled\": true,\n"
      "    \"lattice_nx\": 4,\n"
      "    \"lattice_ny\": 4,\n"
      "    \"patch_spacing_um\": 75.0,\n"
      "    \"lattice_p_local\": 0.88,\n"
      "    \"lattice_periodic_bc\": false,\n"
      "    \"use_patch_table_v2\": true,\n"
      "    \"patch_table_v2_path\": \"{}\",\n"
      "    \"allow_reference_patch_table_v2\": false,\n"
      "    \"genotype_aware_tabulated\": true,\n"
      "    \"colicin_receptor\": \"FepA\",\n"
      "    \"colicin_ligand_conc_mol_m3\": 2.5e-8,\n"
      "    \"sos_basal_lysis_rate_per_s\": 1.5e-5,\n"
      "    \"use_dualzone_150um_stratum\": true\n"
      "  }}\n"
      "}}\n",
      tmp_table_path);

  const std::string tmp_cfg_path =
      gutibm::secure_temp_file("gutibm_pr_a3_cfg_");
  {
    std::ofstream ofs(tmp_cfg_path, std::ios::trunc);
    ofs << json_text;
  }
  const SimulationConfig parsed = InputParser::parse(tmp_cfg_path);
  {
    std::error_code rm_ec;
    std::filesystem::remove(tmp_cfg_path, rm_ec);
  }
  const Layer2Config& l2 = parsed.layer2;
  check(std::abs(l2.inner_penetration - 0.35) < 1e-12, "inner_penetration");
  check(std::abs(l2.outer_retention - 0.72) < 1e-12, "outer_retention");
  check(l2.lattice_enabled, "lattice_enabled");
  check(l2.lattice_nx == 4 && l2.lattice_ny == 4, "lattice_nx/ny");
  check(std::abs(l2.patch_spacing_um - 75.0) < 1e-12, "patch_spacing_um");
  check(std::abs(l2.lattice_p_local - 0.88) < 1e-12, "lattice_p_local");
  check(!l2.lattice_periodic_bc, "lattice_periodic_bc");
  check(l2.use_patch_table_v2, "use_patch_table_v2");
  check(l2.patch_table_v2_path == tmp_table_path, "patch_table_v2_path");
  check(l2.colicin_receptor == "FepA", "colicin_receptor");
  check(std::abs(l2.colicin_ligand_conc_mol_m3 - 2.5e-8) < 1e-16,
        "colicin_ligand_conc_mol_m3");
  check(std::abs(l2.sos_basal_lysis_rate_per_s - 1.5e-5) < 1e-16,
        "sos_basal_lysis_rate_per_s");
  check(l2.use_dualzone_150um_stratum, "use_dualzone_150um_stratum");

  // Verify loading the external PatchTableV2 file succeeds and reports v2.0.0.
  {
    MucusSegment seg;
    seg.init(parsed);
    const SegmentEcologySummary sum = seg.ecology_summary();
    check(sum.patch_table_version == "2.0.0",
          "external PatchTableV2 must report schema_version 2.0.0");
    check(sum.max_negative_o2_excursions == 0,
          "verified PatchTableV2 must report 0 negative O2 excursions");
    check(seg.live_slot_count() == 0, "no live slots configured");
    check(seg.live_slot_simulation(0) == nullptr, "out-of-range live slot");
  }

  // Verify fail-closed provenance mismatch when yield_carbon differs from table.
  expect_config_error(
      [&parsed]() {
        SimulationConfig bad = parsed;
        bad.fixes.metabolism.yield_carbon = 9.99;
        MucusSegment seg;
        seg.init(bad);
      },
      "mismatched yield_carbon must fail closed against PatchTableV2");

  // Fail-closed: use_patch_table_v2 without path or allow_reference flag.
  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.use_patch_table_v2 = true;
        bad.layer2.patch_table_v2_path.clear();
        bad.layer2.allow_reference_patch_table_v2 = false;
        MucusSegment seg;
        seg.init(bad);
      },
      "use_patch_table_v2 without path or allow_reference must throw");

  // Fail-closed: invalid inner_penetration / outer_retention / lattice / receptor.
  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.inner_penetration = -0.25;
        MucusSegment seg;
        seg.init(bad);
      },
      "inner_penetration=-0.25 must throw ConfigError");

  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.outer_retention = 1.25;
        MucusSegment seg;
        seg.init(bad);
      },
      "outer_retention=1.25 must throw ConfigError");

  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(10, true);
        bad.layer2.lattice_enabled = true;
        bad.layer2.lattice_nx = 3;
        bad.layer2.lattice_ny = 3;
        MucusSegment seg;
        seg.init(bad);
      },
      "lattice_nx * lattice_ny != n_patches must throw ConfigError");

  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.colicin_receptor = "OmpF";
        MucusSegment seg;
        seg.init(bad);
      },
      "invalid colicin_receptor must throw ConfigError");

  // Clean up temporary file.
  std::error_code ec;
  std::filesystem::remove(tmp_table_path, ec);

  // Verify live-slot read-only accessors when 1 live slot is configured.
  {
    SimulationConfig cfg_live = make_base_option_b_config(4, true);
    cfg_live.layer2.audit.patch_index = 1;
    cfg_live.layer2.audit.halt_on_exceed = false;
    cfg_live.layer2.patch_lateral_m = 40.0e-6;
    cfg_live.layer2.patch_depth_m = 40.0e-6;
    cfg_live.domain.grid_dx = 10.0e-6;
    MucusSegment seg;
    seg.init(cfg_live);
    check(seg.live_slot_count() == 1, "live_slot_count must equal 1");
    check(seg.live_slot_patch_id(0) == 1, "live_slot_patch_id(0) must be 1");
    check(seg.live_slot_simulation(0) != nullptr,
          "live_slot_simulation(0) must be non-null");
    seg.step(kBioDt);
    check(seg.live_shadow_parity_ratio() > 0.0,
          "live_shadow_parity_ratio must be positive");
  }

  std::cout << "  PASS\n";
}


// ---------------------------------------------------------------------------
// 7. Devin #1: Live audits gate on active V2 genotype shadow & window reset
// ---------------------------------------------------------------------------
void test_devin1_live_audit_uses_v2_shadow() {
  std::cout << "[test] Devin1_LiveAuditUsesV2Shadow\n";

  // Part A: V2 shadow tracks live slot, receives matching pulse perturbations,
  // records V2 audit entries, and resets from live state on audit rollover.
  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.interval_s = 120.0;
  cfg.layer2.audit.tolerance = 0.50;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 40.0e-6;
  cfg.domain.grid_dx = 10.0e-6;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.pulses.emplace_back(120.0, 0.5, 0.0, std::vector<PatchType>{});

  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 4, 60.0);
  check(!seg.audit_records().empty(),
        "audit_check must emit records in genotype_aware_tabulated mode");
  const auto& rec = seg.audit_records().front();
  check(rec.patch_id == 0 && rec.n_shadow > 0,
        "V2 audit record must compare against non-zero V2 genotype shadow");
  check(seg.live_shadow_parity_ratio() > 0.25 &&
            seg.live_shadow_parity_ratio() < 4.0,
        "live_shadow_parity_ratio must remain well-calibrated after pulse");

  // Part B: With zero tolerance and halt_on_exceed=true, live vs V2 shadow
  // divergence triggers TerminationCause::AuditDivergence.
  SimulationConfig cfg_halt = cfg;
  cfg_halt.layer2.audit.interval_s = 60.0;
  cfg_halt.layer2.audit.tolerance = 1.0e-6;
  cfg_halt.layer2.audit.halt_on_exceed = true;
  cfg_halt.layer2.pulses.clear();
  cfg_halt.layer2.crypt.supply_mult = 5.0;
  cfg_halt.layer2.exposed_proximal.supply_mult = 5.0;
  cfg_halt.layer2.exposed_distal.supply_mult = 5.0;
  MucusSegment seg_halt;
  seg_halt.init(cfg_halt);
  step_n(seg_halt, 12, 60.0);
  check(seg_halt.termination_cause() == TerminationCause::AuditDivergence,
        "V2 live audit must halt on AuditDivergence when tolerance exceeded");

  std::cout << "  PASS (records=" << seg.audit_records().size()
            << ", parity=" << seg.live_shadow_parity_ratio() << ")\n";
}

// ---------------------------------------------------------------------------
// 8. Devin #2: Reseeds & try_deposit route into genotype patch outer stratum
// ---------------------------------------------------------------------------
void test_devin2_reseed_and_try_deposit_into_genotype_patch() {
  std::cout << "[test] Devin2_ReseedAndTryDepositIntoGenotypePatch\n";

  SimulationConfig cfg = make_base_option_b_config(4, false);
  cfg.layer2.inner_penetration = 0.0;
  cfg.layer2.outer_retention = 0.5;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 10;
  cfg.layer2.initial_pool_cells = 0;

  MucusSegment seg;
  seg.init(cfg);
  const SegmentEcologySummary before = seg.ecology_summary();

  // Valid strain (type == 1 -> strain index 1) enters outer stratum only.
  Agent valid = Agent::create_default(9001, 1, Vec3{1e-5, 1e-5, 1e-5}, 3.5e-4);
  check(seg.try_deposit(std::move(valid), 12345ULL),
        "try_deposit must accept configured strain type");
  const SegmentEcologySummary after_valid = seg.ecology_summary();
  check(std::abs((after_valid.outer_cells - before.outer_cells) - 1.0) < 1e-9,
        "try_deposit must increment genotype outer_cells by +1");
  check(after_valid.inner_cells == 0.0,
        "try_deposit must not bypass inner_penetration=0");
  check(std::abs((after_valid.cells_by_strain[1] - before.cells_by_strain[1]) -
                 1.0) < 1e-9,
        "try_deposit must credit exact strain bucket");
  for (const auto& patch : seg.patches()) {
    check(patch.colonists.empty(),
          "genotype patch colonists must remain empty after try_deposit");
  }

  // Unmapped strain (type == 999) MUST be rejected without mutating stocks.
  Agent unknown =
      Agent::create_default(9002, 999, Vec3{1e-5, 1e-5, 1e-5}, 3.5e-4);
  check(!seg.try_deposit(std::move(unknown), 67890ULL),
        "try_deposit must reject unmapped strain ID");
  const SegmentEcologySummary after_unknown = seg.ecology_summary();
  check(std::abs(after_unknown.outer_cells - after_valid.outer_cells) < 1e-12,
        "rejected try_deposit must not mutate outer_cells");

  // Conservation ledger must remain closed after subsequent steps.
  step_n(seg, 15, 60.0);
  check(seg.ledger_closed(),
        "conservation ledger must remain closed after try_deposit");

  // Live-slot packet reseed into genotype tabulated patches via pool_phase.
  SimulationConfig cfg_live = make_base_option_b_config(4, true);
  cfg_live.layer2.audit.patch_index = 0;
  cfg_live.layer2.audit.halt_on_exceed = false;
  cfg_live.layer2.patch_lateral_m = 40.0e-6;
  cfg_live.layer2.patch_depth_m = 40.0e-6;
  cfg_live.domain.grid_dx = 10.0e-6;
  cfg_live.layer2.initial_founder_cells = 20;
  cfg_live.layer2.contraction_rate_per_min = 6.0;
  cfg_live.layer2.crypt.disruption_prob = 0.9;
  cfg_live.layer2.exposed_proximal.disruption_prob = 0.9;
  cfg_live.layer2.exposed_distal.disruption_prob = 0.9;
  cfg_live.layer2.agent_loss_fraction = 0.5;
  cfg_live.layer2.reattach_prob_per_transit = 0.95;
  cfg_live.layer2.establish_prob_single = 0.95;
  cfg_live.layer2.establish_ratio = 1.0;

  MucusSegment seg_live;
  seg_live.init(cfg_live);
  step_n(seg_live, 12, 60.0);
  check(seg_live.ledger_closed(),
        "ledger must close when live-slot packets reseed genotype patches");
  for (const auto& patch : seg_live.patches()) {
    if (!patch.live) {
      check(patch.colonists.empty(),
            "live-slot reseeds must enter n_outer_by_strain, not colonists");
    }
  }

  std::cout << "  PASS (max_err=" << seg.max_ledger_rel_err()
            << ", live_err=" << seg_live.max_ledger_rel_err() << ")\n";
}

// ---------------------------------------------------------------------------
// 9. Devin #3: Partial receptor map checks ONLY the selected colicin receptor
// ---------------------------------------------------------------------------
void test_devin3_selected_receptor_partial_map() {
  std::cout << "[test] Devin3_SelectedReceptorPartialMap\n";

  SimulationConfig cfg = make_base_option_b_config(4, false);
  enable_tabulated_colicin(cfg.layer2);
  cfg.layer2.colicin_receptor = "BtuB";
  cfg.layer2.colicin_ligand_conc_mol_m3 = 1.0e-9;
  cfg.layer2.use_dualzone_150um_stratum = true;
  cfg.layer2.inner_penetration = 0.2;
  cfg.layer2.outer_retention = 0.8;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;

  // Strain 0: BtuB-targeting producer
  SimulationConfig::InitialStrain s_prod;
  s_prod.type = 0;
  s_prod.count = 10;
  s_prod.mu_max = 3.5e-4;
  s_prod.plasmids.emplace_back("ColE2");

  // Strain 1: Partial receptor map with ONLY FepA knocked down (BtuB omitted ->
  // default expression 1.0 -> MUST remain BtuB-sensitive!).
  SimulationConfig::InitialStrain s_fepa_only;
  s_fepa_only.type = 1;
  s_fepa_only.count = 10;
  s_fepa_only.mu_max = 3.5e-4;
  s_fepa_only.receptor_expression["FepA"] = 0.0;

  // Strain 2: True BtuB-resistant mutant.
  SimulationConfig::InitialStrain s_btub_res;
  s_btub_res.type = 2;
  s_btub_res.count = 10;
  s_btub_res.mu_max = 3.5e-4;
  s_btub_res.receptor_expression["BtuB"] = 0.0;

  cfg.initial_strains = {s_prod, s_fepa_only, s_btub_res};

  MucusSegment seg;
  seg.init(cfg);
  using enum StrainColicinRole;
  const auto& roles = seg.strain_roles();
  check(roles.size() == 3, "expected 3 inferred strain roles");
  check(roles[0] == Producer, "strain 0 must be Producer");
  check(roles[1] == Sensitive,
        "FepA-only knockdown must remain Sensitive to BtuB colicin");
  check(roles[2] == Resistant,
        "BtuB knockdown must be Resistant to BtuB colicin");

  for (Int pid = 0; pid < 4; ++pid) {
    seg.set_patch_strain_counts(pid, {0.0, 0.0, 0.0}, {100.0, 100.0, 100.0});
  }
  step_n(seg, 120, 300.0);
  const SegmentEcologySummary sum = seg.ecology_summary();
  check(sum.cum_colicin_kills > 1.0,
        "FepA-only strain must experience active BtuB colicin killing");
  check(sum.cells_by_strain[1] < sum.cells_by_strain[2],
        "BtuB-sensitive (FepA-knockdown) strain must decline below BtuB-resistant");

  std::cout << "  PASS (kills=" << sum.cum_colicin_kills
            << ", s_fepa_only=" << sum.cells_by_strain[1]
            << ", s_btub_res=" << sum.cells_by_strain[2] << ")\n";
}

// ---------------------------------------------------------------------------
// 10. Devin #4: Sub-0.5 fractional stocks across patches must not falsely go extinct
// ---------------------------------------------------------------------------
void test_devin4_fractional_stocks_not_extinct() {
  std::cout << "[test] Devin4_FractionalStocksNotExtinct\n";

  SimulationConfig cfg = make_base_option_b_config(10, true);
  cfg.layer2.inner_penetration = 0.0;
  cfg.layer2.outer_retention = 0.9;
  cfg.layer2.initial_pool_cells = 0;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;

  MucusSegment seg;
  seg.init(cfg);
  for (Int pid = 0; pid < 10; ++pid) {
    // 0.30 cells per patch rounds to 0 per patch, but sums to 3.0 > 0 cells!
    seg.set_patch_strain_counts(pid, {0.0, 0.0}, {0.15, 0.15});
  }
  step_n(seg, 10, 60.0);
  check(seg.termination_cause() == TerminationCause::IncompleteUnknown,
        "positive fractional stocks summing >= 1 must not trigger PopulationStop");
  check(seg.ecology_summary().outer_cells > 0.0,
        "fractional stocks must remain alive");

  // True zero stock still triggers PopulationStop cleanly.
  MucusSegment seg_zero;
  seg_zero.init(cfg);
  for (Int pid = 0; pid < 10; ++pid) {
    seg_zero.set_patch_strain_counts(pid, {0.0, 0.0}, {0.0, 0.0});
  }
  seg_zero.step(60.0);
  check(seg_zero.termination_cause() == TerminationCause::PopulationStop,
        "exact zero total stock must still trigger PopulationStop");

  std::cout << "  PASS (outer_cells=" << seg.ecology_summary().outer_cells
            << ")\n";
}

// ---------------------------------------------------------------------------
// 11. Devin #5: Separate single vs fragment pool establishment probabilities
// ---------------------------------------------------------------------------
Real run_single_pool_establishment(Real establish_ratio) {
  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.inner_penetration = 0.0;
  cfg.layer2.outer_retention = 0.5;
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_founder_cells = 0;
  cfg.layer2.initial_pool_cells = 100;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
  cfg.layer2.reattach_prob_per_transit = 0.2;
  cfg.layer2.establish_prob_single = 0.05;
  cfg.layer2.establish_ratio = establish_ratio;

  MucusSegment seg;
  seg.init(cfg);
  check(seg.pool_fragment_by_strain()[0] == 0.0,
        "initial seeded singles must not enter fragment pool");
  step_n(seg, 10, 60.0);
  return seg.ecology_summary().outer_cells;
}

std::pair<Real, Real> run_fragment_pool_establishment(Real establish_ratio) {
  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.inner_penetration = 0.0;
  cfg.layer2.outer_retention = 0.5;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 40;
  cfg.layer2.initial_pool_cells = 0;
  cfg.layer2.contraction_rate_per_min = 4.0;
  cfg.layer2.crypt.disruption_prob = 0.5;
  cfg.layer2.exposed_proximal.disruption_prob = 0.5;
  cfg.layer2.exposed_distal.disruption_prob = 0.5;
  cfg.layer2.agent_loss_fraction = 0.3;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
  cfg.layer2.reattach_prob_per_transit = 0.25;
  cfg.layer2.establish_prob_single = 0.05;
  cfg.layer2.establish_ratio = establish_ratio;

  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 30, 60.0);
  const Real frag_pool = seg.pool_fragment_by_strain()[0] +
                         seg.pool_fragment_by_strain()[1];
  const Real sing_pool =
      seg.pool_single_by_strain()[0] + seg.pool_single_by_strain()[1];
  check(sing_pool == 0.0 && frag_pool > 0.0,
        "contraction sloughing must populate fragment pool only");
  return {seg.ecology_summary().outer_cells, frag_pool};
}

void test_blocked_neighbor_fallback_preserves_fragment_channel() {
  std::cout << "[test] BlockedNeighborFallbackPreservesFragmentChannel\n";

  SimulationConfig cfg = make_base_option_b_config(9, true);
  cfg.layer2.lattice_enabled = true;
  cfg.layer2.lattice_nx = 3;
  cfg.layer2.lattice_ny = 3;
  cfg.layer2.lattice_p_local = 1.0;
  cfg.layer2.lattice_periodic_bc = false;
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_founder_cells = 0;
  cfg.layer2.crypt = {0.0, 1.0, 1.0e-3, 1.0};
  cfg.layer2.exposed_proximal = {1.0, 1.0, 1.0e-3, 1.0};
  cfg.layer2.exposed_distal = {0.0, 1.0, 1.0e-3, 1.0};
  cfg.layer2.contraction_rate_per_min = 60.0;
  cfg.layer2.agent_loss_fraction = 0.5;
  cfg.layer2.transit_half_life_s = 1.0e12;
  cfg.layer2.reattach_prob_per_transit = 0.0;

  MucusSegment seg;
  seg.init(cfg);
  seg.set_allow_empty_survival(true);
  constexpr Int center = 4;
  for (Int patch = 0; patch < 9; ++patch) {
    if (patch != center) {
      seg.set_patch_status_for_testing(patch, gutibm::PatchStatus::SpatialHalted);
    }
  }
  seg.set_patch_strain_counts(center, {0.0, 0.0}, {100.0, 0.0});
  seg.step(kBioDt);

  check(seg.pool_single_by_strain()[0] > 0.0,
        "blocked lattice neighbors must still export single-cell packets");
  check(seg.pool_fragment_by_strain()[0] > 0.0,
        "blocked lattice neighbors must preserve the contraction-fragment "
        "channel instead of relabeling every fallback cell as single");
  std::cout << "  PASS (single=" << seg.pool_single_by_strain()[0]
            << ", fragment=" << seg.pool_fragment_by_strain()[0] << ")\n";
}

void test_patch_table_v2_edge_shedding_reaches_single_pool() {
  std::cout << "[test] PatchTableV2EdgeSheddingReachesSinglePool\n";

  auto make_edge_config = [](Real edge_fraction) {
    SimulationConfig cfg = make_base_option_b_config(1, true);
    cfg.layer2.initial_patch_fraction = 0.0;
    cfg.layer2.initial_founder_cells = 0;
    cfg.layer2.initial_pool_cells = 0;
    cfg.layer2.crypt = {1.0, 1.0, 0.0, 1.0};
    cfg.layer2.exposed_proximal = {0.0, 0.0, 0.0, 1.0};
    cfg.layer2.exposed_distal = {0.0, 0.0, 0.0, 1.0};
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.sos_basal_lysis_rate_per_s = 0.0;
    cfg.layer2.edge_shed_fraction = edge_fraction;
    return cfg;
  };

  const SimulationConfig cfg_no_edge = make_edge_config(0.0);
  const SimulationConfig cfg_edge = make_edge_config(1.0);
  MucusSegment no_edge;
  MucusSegment edge;
  no_edge.init(cfg_no_edge);
  edge.init(cfg_edge);
  no_edge.set_patch_strain_counts(0, {0.0, 0.0}, {1.0, 0.0});
  edge.set_patch_strain_counts(0, {0.0, 0.0}, {1.0, 0.0});
  no_edge.step(kBioDt);
  edge.step(kBioDt);

  check(edge.pool_single_by_strain()[0] >
            no_edge.pool_single_by_strain()[0] + 1.0e-9,
        "PatchTableV2 growth-edge shedding must reach the single-cell pool");
  check(edge.patches()[0].n_outer_by_strain[0] <
            no_edge.patches()[0].n_outer_by_strain[0],
        "shed newborns must leave the source patch");
  std::cout << "  PASS (pool=" << edge.pool_single_by_strain()[0]
            << ", patch=" << edge.patches()[0].n_outer_by_strain[0] << ")\n";
}

void test_live_patch_included_in_genotype_census() {
  std::cout << "[test] LivePatchIncludedInGenotypeCensus\n";

  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 40.0e-6;
  cfg.domain.grid_dx = 10.0e-6;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 5;
  cfg.layer2.initial_pool_cells = 0;
  cfg.layer2.occupancy_min_agents = 4;

  MucusSegment seg;
  seg.init(cfg);
  const SegmentEcologySummary sum = seg.ecology_summary();
  const Real census = sum.inner_cells + sum.outer_cells + sum.pool_cells;
  check(std::abs(census - seg.total_exact_mucosal_cells()) < 1.0e-9,
        "genotype census must include live audit cells");
  check(std::abs(sum.inner_occupancy_frac - 0.25) < 1.0e-12,
        "live audit patch must count toward stratum occupancy");
  std::cout << "  PASS (census=" << census
            << ", exact=" << seg.total_exact_mucosal_cells() << ")\n";
}

void test_live_census_uses_reference_inner_boundary() {
  std::cout << "[test] LiveCensusUsesReferenceInnerBoundary\n";

  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.use_dualzone_150um_stratum = false;
  cfg.layer2.inner_penetration = 0.0;
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 80.0e-6;
  cfg.domain.grid_dx = 10.0e-6;
  cfg.initial_population.placement = "z_slab";
  cfg.initial_population.z_min = 35.0e-6;
  cfg.initial_population.z_max = 39.0e-6;
  cfg.layer2.crypt.fraction = 0.0;
  cfg.layer2.exposed_proximal.fraction = 1.0;
  cfg.layer2.exposed_distal.fraction = 0.0;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 5;
  cfg.layer2.initial_pool_cells = 0;

  MucusSegment seg;
  seg.init(cfg);
  const SegmentEcologySummary sum = seg.ecology_summary();
  check(sum.inner_thickness_um == 30.0,
        "cecal reference table must define a 30 um inner stratum");
  check(sum.inner_cells == 0.0,
        "live cells outside the 30 um reference inner stratum must census as outer");
  check(std::abs(sum.outer_cells - seg.total_exact_mucosal_cells()) < 1.0e-9,
        "all configured cells must remain in the outer census for this probe");
  const auto snapshots = seg.lattice_patch_snapshots();
  check(snapshots[0].n_inner_c + snapshots[0].n_inner_s +
            snapshots[0].n_inner_r == 0,
        "live lattice snapshot must use the same reference inner boundary");
  check(snapshots[0].n_outer_c + snapshots[0].n_outer_s +
            snapshots[0].n_outer_r == 5,
        "live lattice snapshot must retain all live founders in outer mucus");
  std::cout << "  PASS (inner=" << sum.inner_cells
            << ", outer=" << sum.outer_cells << ")\n";
}

void test_genotype_pulse_preserves_fractional_loss_accounting() {
  std::cout << "[test] GenotypePulsePreservesFractionalLossAccounting\n";

  SimulationConfig cfg = make_base_option_b_config(1, true);
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_founder_cells = 0;
  cfg.layer2.crypt = {1.0, 0.0, 0.0, 1.0};
  cfg.layer2.exposed_proximal = {0.0, 0.0, 0.0, 1.0};
  cfg.layer2.exposed_distal = {0.0, 0.0, 0.0, 1.0};
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.sos_basal_lysis_rate_per_s = 0.0;
  cfg.layer2.pulses.push_back({0.0, 0.5, 0.25, {}});

  MucusSegment seg;
  seg.init(cfg);
  seg.set_patch_strain_counts(0, {0.0, 0.0}, {1.5, 0.0});
  seg.step(1.0e-9);

  check(std::abs(seg.ledger().pulse_washout - 0.75) < 1.0e-6,
        "fractional pulse washout must not be rounded to whole cells");
  check(std::abs(seg.ledger().pulse_deaths - 0.375) < 1.0e-6,
        "fractional pulse mortality must not be rounded to whole cells");
  check(std::abs(seg.pulse_events().front().washed_out - 0.75) < 1.0e-6,
        "pulse event census must retain fractional washout");
  std::cout << "  PASS (washed=" << seg.ledger().pulse_washout
            << ", killed=" << seg.ledger().pulse_deaths << ")\n";
}

void test_devin5_single_vs_fragment_pool_establishment() {
  std::cout << "[test] Devin5_SingleVsFragmentPoolEstablishment\n";

  const Real singles_r1 = run_single_pool_establishment(1.0);
  const Real singles_r8 = run_single_pool_establishment(8.0);
  check(singles_r1 > 0.0, "seeded singles must reattach to outer mucus");
  check(std::abs(singles_r1 - singles_r8) < 1e-12,
        "single-cell pool establishment must NOT scale with establish_ratio");

  const auto [frag_outer_r1, frag_pool_r1] = run_fragment_pool_establishment(1.0);
  const auto [frag_outer_r8, frag_pool_r8] = run_fragment_pool_establishment(8.0);
  check(frag_outer_r8 > frag_outer_r1 && frag_pool_r8 < frag_pool_r1,
        "fragment pool establishment must increase with establish_ratio");

  std::cout << "  PASS (singles_r1=" << singles_r1 << ", singles_r8="
            << singles_r8 << ", frag_outer_r1=" << frag_outer_r1
            << ", frag_outer_r8=" << frag_outer_r8 << ")\n";
}

// ---------------------------------------------------------------------------
// 12. Devin #6 & #7: Genotype-aware Layer-3 ColonicChain closure & contract
// ---------------------------------------------------------------------------
void test_devin6_7_chain_closure_and_contract() {
  std::cout << "[test] Devin6_7_ChainClosureAndContract\n";

  // With PR-A4b (#565) and PR-A5 (#566) merged into this branch, ColonicChain
  // runs genotype_aware_tabulated / PatchTableV2 end-to-end with Outer
  // deposition and exact chain-level ledger closure, while InnerDirect fails
  // closed.
  SimulationConfig chain_cfg = make_base_option_b_config(4, true);
  chain_cfg.layer3.enabled = true;
  chain_cfg.layer3.use_patch_table_v2 = true;
  chain_cfg.layer3.allow_reference_patch_table_v2 = true;
  chain_cfg.layer3.deposit_stratum = gutibm::DepositStratum::Outer;

  ColonicChain chain;
  chain.init(chain_cfg);
  for (int step = 0; step < 5; ++step) {
    chain.step(300.0);
    check(chain.termination_cause() == TerminationCause::IncompleteUnknown,
          "genotype-aware ColonicChain must remain active without closure fault");
    check(chain.ledger_closed(),
          "genotype-aware ColonicChain ledger must remain closed");
  }
  check(chain.stocks() > 0.0,
        "genotype-aware ColonicChain must retain positive stocks");

  expect_config_error(
      [&chain_cfg]() {
        SimulationConfig bad_cfg = chain_cfg;
        bad_cfg.layer3.deposit_stratum = gutibm::DepositStratum::InnerDirect;
        ColonicChain bad_chain;
        bad_chain.init(bad_cfg);
      },
      "ColonicChain must fail closed on InnerDirect in genotype-aware mode");

  std::cout << "  PASS (stocks=" << chain.stocks() << ")\n";
}

void test_colicin_enabled_off_switch_and_omitted_key() {
  std::cout << "[test] ColicinEnabledOffSwitchAndOmittedKey\n";

  auto run_arm = [](bool enable) {
    SimulationConfig cfg = make_base_option_b_config(4, true);
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
    cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
    cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
    if (enable) {
      enable_tabulated_colicin(cfg.layer2);
    }
    MucusSegment seg;
    seg.init(cfg);
    check(cfg.layer2.colicin_enabled == enable,
          "omitted colicin_enabled must stay false unless explicitly enabled");
    for (Int pid = 0; pid < 4; ++pid) {
      seg.set_patch_strain_counts(pid, {0.0, 0.0}, {120.0, 120.0});
    }
    step_n(seg, 120, kBioDt);
    check(seg.ledger_closed(), "colicin on/off arms must close the ledger");
    return seg.ecology_summary();
  };

  const SegmentEcologySummary off = run_arm(false);
  const SegmentEcologySummary on = run_arm(true);
  check(off.cum_colicin_kills == 0.0,
        "omitted/false colicin_enabled must skip colicin killing");
  check(on.cum_colicin_kills > 1.0,
        "colicin_enabled=true with injected T_unit must kill sensitive cells");
  check(on.cells_by_strain[1] < off.cells_by_strain[1],
        "enabling colicin must reduce sensitive survivors relative to the off arm");
  std::cout << "  PASS (off_kills=" << off.cum_colicin_kills
            << ", on_kills=" << on.cum_colicin_kills << ")\n";
}

void test_legacy_v1_table_init_and_checkpoint_restore() {
  std::cout << "[test] LegacyV1TableInitAndCheckpointRestore\n";

  const std::string table_path =
      gutibm::secure_temp_file("gutibm_pr_b1_legacy_ptv2_");
  {
    std::ofstream ofs(table_path, std::ios::trunc);
    ofs << PatchTableV2::make_legacy_v1_json_for_tests();
  }

  SimulationConfig cfg = make_base_option_b_config(4, true);
  cfg.layer2.allow_reference_patch_table_v2 = false;
  cfg.layer2.patch_table_v2_path = table_path;
  cfg.layer2.allow_legacy_v1_schema = true;
  cfg.layer2.live_oxygen_preset = "tissue_robin_healthy_dtn";
  cfg.hdf5.enabled = false;

  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 10, kBioDt);
  check(seg.ledger_closed(), "legacy v1 table init must close the ledger");

  const std::string ckpt =
      gutibm::resolve_test_h5_path(nullptr, "l2_legacy_v1_ckpt");
  seg.write_checkpoint(ckpt);
  MucusSegment restored;
  restored.init_from_checkpoint(cfg, ckpt);
  check(restored.ledger_closed(),
        "legacy v1 checkpoint restore must reload the historical table");

  std::error_code ec;
  std::filesystem::remove(table_path, ec);
  std::filesystem::remove(ckpt, ec);
  std::cout << "  PASS\n";
}

void test_checkpoint_rejects_changed_lattice_dimensions() {
  std::cout << "[test] CheckpointRejectsChangedLatticeDimensions\n";

  SimulationConfig cfg = make_base_option_b_config(36, true);
  cfg.layer2.lattice_enabled = true;
  cfg.layer2.lattice_nx = 6;
  cfg.layer2.lattice_ny = 6;
  MucusSegment seg;
  seg.init(cfg);

  const std::string path =
      gutibm::resolve_test_h5_path(nullptr, "l2_lattice_resize_ckpt");
  seg.write_checkpoint(path);

  SimulationConfig smaller = cfg;
  smaller.layer2.n_patches = 16;
  smaller.layer2.lattice_nx = 4;
  smaller.layer2.lattice_ny = 4;
  bool caught = false;
  try {
    MucusSegment restored;
    restored.init_from_checkpoint(smaller, path);
  } catch (const gutibm::HDF5Error&) {
    caught = true;
  }
  check(caught,
        "checkpoint with 36 patches must not resume into a 4x4 lattice");
  std::error_code ec;
  std::filesystem::remove(path, ec);
  std::cout << "  PASS\n";
}


void test_pr_b1_dtn_regimes_three_strata_and_colicin_quarantine() {
  std::cout << "[test] PR_B1_DtNRegimesThreeStrataAndColicinQuarantine\n";

  // 1. Verify P1-4 resolution: tissue_robin_antibiotic_dtn is distinct from
  // tissue_robin_healthy_dtn, tissue_robin_inflamed_dtn, and anoxic.
  auto run_preset = [](const std::string& preset) {
    SimulationConfig cfg = make_base_option_b_config(4, true);
    cfg.layer2.live_oxygen_preset = preset;
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.sos_basal_lysis_rate_per_s = 0.0;
    cfg.layer2.strain_colicin_roles = {StrainColicinRole::Neutral,
                                       StrainColicinRole::Neutral};
    MucusSegment seg;
    seg.init(cfg);
    step_n(seg, 360, kBioDt);
    check(seg.ledger_closed(), "DtN preset segment ledger must remain closed");
    return seg.ecology_summary().outer_cells;
  };
  const Real bio_anoxic = run_preset("anoxic");
  const Real bio_healthy = run_preset("tissue_robin_healthy_dtn");
  const Real bio_abx = run_preset("tissue_robin_antibiotic_dtn");
  const Real bio_inflamed = run_preset("tissue_robin_inflamed_dtn");
  check(bio_anoxic < bio_healthy && bio_healthy < bio_abx &&
            bio_abx < bio_inflamed,
        "4 Stage 0 DtN oxygen regimes must yield strictly ordered biomass");

  // 2. Verify all 3 strata (Crypt, ExposedProximal, ExposedDistal) run cleanly
  // in a mixed-stratum MucusSegment under Schema v2.
  {
    SimulationConfig cfg = make_base_option_b_config(6, true);
    cfg.layer2.crypt = {0.34, 0.10, 5.6e-6, 1.0};
    cfg.layer2.exposed_proximal = {0.33, 0.50, 2.8e-5, 1.0};
    cfg.layer2.exposed_distal = {0.33, 0.50, 5.6e-5, 1.0};
    cfg.layer2.live_oxygen_preset = "tissue_robin_antibiotic_dtn";
    MucusSegment seg;
    seg.init(cfg);
    step_n(seg, 60, kBioDt);
    check(seg.ledger_closed(), "3-stratum Schema v2 segment ledger must close");
    check(seg.ecology_summary().outer_cells > 0.0,
          "3-stratum Schema v2 segment must retain positive biomass");
  }

  // 3. Verify quarantined colicin_enabled fail-closed behavior and JSON parsing.
  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.colicin_enabled = true;
        // allow_reference_patch_table_v2 without explicit patch_table_v2_path or
        // t_unit_patch_mol_m3 must fail closed when colicin_enabled == true.
        bad.layer2.patch_table_v2_path.clear();
        MucusSegment seg;
        seg.init(bad);
      },
      "colicin_enabled=true without JSON-injected T_unit_patch must fail closed");

  expect_config_error(
      []() {
        SimulationConfig bad = make_base_option_b_config(4, true);
        bad.layer2.colicin_enabled = true;
        bad.layer2.t_unit_patch_mol_m3 = 3.0e-8;
        bad.layer2.t_unit_recalibration_status.clear();
        MucusSegment seg;
        seg.init(bad);
      },
      "t_unit_patch_mol_m3 without t_unit_recalibration_status must fail closed");

  // Parse new PR-B1 layer2.* JSON keys via InputParser and run cleanly.
  const std::string json_text =
      "{\n"
      "  \"seed\": 91,\n"
      "  \"layer2\": {\n"
      "    \"enabled\": true,\n"
      "    \"n_patches\": 4,\n"
      "    \"use_patch_table_v2\": true,\n"
      "    \"allow_reference_patch_table_v2\": true,\n"
      "    \"allow_legacy_v1_schema\": false,\n"
      "    \"genotype_aware_tabulated\": true,\n"
      "    \"colicin_enabled\": true,\n"
      "    \"t_unit_patch_mol_m3\": 3.0e-8,\n"
      "    \"t_unit_recalibration_status\": \"PENDING_POST_TRACK_D_RECALIBRATION\",\n"
      "    \"live_oxygen_preset\": \"tissue_robin_antibiotic_dtn\"\n"
      "  }\n"
      "}\n";
  const std::string tmp_cfg_path =
      gutibm::secure_temp_file("gutibm_pr_b1_cfg_");
  {
    std::ofstream ofs(tmp_cfg_path, std::ios::trunc);
    ofs << json_text;
  }
  const SimulationConfig parsed = InputParser::parse(tmp_cfg_path);
  {
    std::error_code rm_ec;
    std::filesystem::remove(tmp_cfg_path, rm_ec);
  }
  check(!parsed.layer2.allow_legacy_v1_schema, "allow_legacy_v1_schema=false");
  check(parsed.layer2.colicin_enabled, "colicin_enabled=true");
  check(std::abs(parsed.layer2.t_unit_patch_mol_m3 - 3.0e-8) < 1e-18,
        "t_unit_patch_mol_m3 parsed");
  check(parsed.layer2.t_unit_recalibration_status ==
            "PENDING_POST_TRACK_D_RECALIBRATION",
        "t_unit_recalibration_status parsed");
  {
    SimulationConfig run_cfg = parsed;
    run_cfg.initial_strains = {make_strain(0, 10, true, false),
                               make_strain(1, 10, false, false)};
    MucusSegment seg;
    seg.init(run_cfg);
    step_n(seg, 30, kBioDt);
    check(seg.ledger_closed(), "colicin_enabled with JSON T_unit_patch must close");
  }

  std::cout << "  PASS (anoxic=" << bio_anoxic << ", healthy=" << bio_healthy
            << ", antibiotic=" << bio_abx << ", inflamed=" << bio_inflamed
            << ")\n";
}

}  // namespace

int main() {
  test_decoupled_mucus_no_kink_sweep();
  test_g3_order_invariance_and_ledger();
  test_col06_local_vs_global_coexistence();
  test_adv019_sparse_vs_dense_sign_flip();
  test_area_scaling_and_outer_deposition_contract();
  test_config_parser_and_fail_closed_validation();
  test_devin1_live_audit_uses_v2_shadow();
  test_devin2_reseed_and_try_deposit_into_genotype_patch();
  test_devin3_selected_receptor_partial_map();
  test_devin4_fractional_stocks_not_extinct();
  test_blocked_neighbor_fallback_preserves_fragment_channel();
  test_patch_table_v2_edge_shedding_reaches_single_pool();
  test_live_patch_included_in_genotype_census();
  test_live_census_uses_reference_inner_boundary();
  test_genotype_pulse_preserves_fractional_loss_accounting();
  test_devin5_single_vs_fragment_pool_establishment();
  test_devin6_7_chain_closure_and_contract();
  test_pr_b1_dtn_regimes_three_strata_and_colicin_quarantine();
  test_colicin_enabled_off_switch_and_omitted_key();
  test_legacy_v1_table_init_and_checkpoint_restore();
  test_checkpoint_rejects_changed_lattice_dimensions();
  std::cout << "ALL layer2_lattice_colicin TESTS PASSED\n";
  return 0;
}
