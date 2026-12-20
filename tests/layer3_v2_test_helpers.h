/* -----------------------------------------------------------------------
   GutIBM – Shared test helpers for Stage 1 (PR-B2) INTERFACES_V2 Layer-3
   unit, murine-preset, and handshake-equivalence CTests.
   ----------------------------------------------------------------------- */
#pragma once

#include "chain.h"
#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "layer3_config.h"
#include "types.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm::test_v2 {

inline constexpr Real kBioDt = 60.0;

inline void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

inline void check_near(Real got, Real expected, Real tol,
                       std::string_view label) {
  if (!std::isfinite(got) || std::abs(got - expected) > tol) {
    std::cerr << std::format(
        "FAIL: {} (got {:.12g}, expected {:.12g}, tol {:.3g})\n",
        label, got, expected, tol);
    std::exit(1);
  }
}

template <typename Fn>
inline void expect_config_error(Fn&& fn, std::string_view label) {
  bool caught = false;
  try {
    fn();
  } catch (const ConfigError&) {
    caught = true;
  }
  check(caught, label);
}

inline Real median_of(std::vector<Real> vals) {
  check(!vals.empty(), "median_of requires non-empty vector");
  std::ranges::sort(vals);
  const size_t n = vals.size();
  return (n % 2 == 1) ? vals[n / 2] : 0.5 * (vals[n / 2 - 1] + vals[n / 2]);
}

inline bool contains_substring(std::string_view haystack,
                               std::string_view needle) {
  return !std::ranges::search(haystack, needle).empty();
}

inline std::string read_text_file(const std::filesystem::path& path) {
  std::ifstream in(path);
  check(in.good(), "failed to open file for reading");
  return {std::istreambuf_iterator<char>(in),
          std::istreambuf_iterator<char>()};
}

struct TempFileGuard {
  std::filesystem::path path;
  explicit TempFileGuard(std::filesystem::path p) : path(std::move(p)) {}
  ~TempFileGuard() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
  TempFileGuard(const TempFileGuard&) = delete;
  TempFileGuard& operator=(const TempFileGuard&) = delete;
  TempFileGuard(TempFileGuard&&) = delete;
  TempFileGuard& operator=(TempFileGuard&&) = delete;
};

inline SimulationConfig make_v2_chain_config(
    std::string_view preset_name,
    bool with_plasmid,
    Real total_time_s,
    uint64_t seed = 20261220,
    Int n_patches_per_region = 20,
    Real initial_patch_fraction = 0.15) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = seed;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = total_time_s;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain s;
  s.type = 1;
  s.count = 20;
  s.mu_max = 5.0e-4;
  if (with_plasmid) {
    s.plasmids.emplace_back("ColE2");
  }
  cfg.initial_strains.push_back(std::move(s));

  cfg.layer2.enabled = true;
  cfg.layer2.patch_lateral_m = 300.0e-6;
  cfg.layer2.patch_depth_m = 150.0e-6;
  cfg.layer2.crypt = {0.10, 0.07, 5.6e-6, 2.0};
  cfg.layer2.exposed_proximal = {0.45, 0.50, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.45, 0.50, 5.6e-5, 0.5};
  cfg.layer2.agent_loss_fraction = 0.2;
  cfg.layer2.initial_patch_fraction = initial_patch_fraction;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.bloom_factor = 0.0;
  cfg.layer2.invalid_patch_fraction_stop = 1.0;

  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = n_patches_per_region;
  cfg.layer3.lumen_seed_cells = 3000.0;
  cfg.layer3.purge_at_s = -1.0;
  apply_layer3_host_preset(cfg.layer3, preset_name);
  return cfg;
}

}  // namespace gutibm::test_v2
