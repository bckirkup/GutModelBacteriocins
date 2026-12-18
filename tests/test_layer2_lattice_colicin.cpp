/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A3):
   Unit tests for decoupled smooth mucus barrier parameters, 2D patch
   lattice dispersal, genotype-aware dual-stratum PatchTableV2 ecology,
   G3 order-invariance & exact ledger conservation, COL-06 coexistence,
   ADV-019 sparse-vs-dense sign flip, basal-area scaling, outer-stratum
   deposition contract, and config parser fail-closed validation.
   ----------------------------------------------------------------------- */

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
#include <string>
#include <string_view>
#include <vector>

using gutibm::ConfigError;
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
    s.plasmids.push_back("ColE2");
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

    // Verify smooth analytic barrier scaling laws directly.
    const Real expected_exit = 1.0 - 0.85 * r_out;
    const Real expected_shear = 1.0 - 0.70 * r_out;
    check(std::abs(seg.pool_exit_rate_scale() - expected_exit) < 1e-12,
          "pool_exit_rate_scale must equal 1 - 0.85 * r_out");
    check(std::abs(seg.effective_single_cell_loss_per_s(
                       PatchType::ExposedProximal) -
                   cfg.layer2.exposed_proximal.single_cell_loss_per_s *
                       expected_shear) < 1e-12,
          "exposed single-cell loss must scale smoothly by 1 - 0.70 * r_out");
    check(std::abs(seg.effective_disruption_prob(PatchType::ExposedProximal) -
                   cfg.layer2.exposed_proximal.disruption_prob *
                       expected_shear) < 1e-12,
          "exposed disruption_prob must scale smoothly by 1 - 0.70 * r_out");
    check(std::abs(seg.effective_agent_loss_fraction(
                       PatchType::ExposedProximal) -
                   cfg.layer2.agent_loss_fraction * expected_shear) < 1e-12,
          "exposed agent_loss_fraction must scale smoothly by 1 - 0.70 * r_out");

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
  std::reverse(reversed.begin(), reversed.end());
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
    std::vector<Real> n_in(3, 0.0);
    std::vector<Real> n_out(3, 0.0);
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

  // Write a temporary valid PatchTableV2 JSON file via a private temp path.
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

  const std::string tmp_cfg_path = gutibm::secure_temp_file("gutibm_pr_a3_cfg_");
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

}  // namespace

int main() {
  test_decoupled_mucus_no_kink_sweep();
  test_g3_order_invariance_and_ledger();
  test_col06_local_vs_global_coexistence();
  test_adv019_sparse_vs_dense_sign_flip();
  test_area_scaling_and_outer_deposition_contract();
  test_config_parser_and_fail_closed_validation();
  std::cout << "ALL layer2_lattice_colicin TESTS PASSED\n";
  return 0;
}
