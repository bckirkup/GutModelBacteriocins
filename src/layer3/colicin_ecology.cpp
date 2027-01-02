/* -----------------------------------------------------------------------
   GutIBM – Stage 1 Track C (PR-C1): Layer-3 Colicin Ecology & Demography
   ----------------------------------------------------------------------- */

#include "colicin_ecology.h"

#include "error.h"
#include "h5_util.h"
#include "input_parser.h"
#include "metabolic_mode.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace gutibm {

namespace {

constexpr Real kPatchMuMaxPerS = 5.0e-4;
constexpr Real kLumenMuMaxBasePerS = 5.0e-4;
constexpr Real kLumenKmCarbonMolM3 = 1.0e-3;
constexpr Real kBurstMolPerLysedCell = 1.66e-19;
constexpr Real kHumanRefWashPerS = 1.0 / (10.0 * 3600.0);

constexpr std::array<Real, 6> kPatchLadderSupply{
    0.05, 0.15, 0.35, 0.70, 1.00, 1.50};
constexpr std::array<Real, 6> kPatchLadderPeak{
    420.0, 1150.0, 2100.0, 3200.0, 4100.0, 5000.0};
constexpr std::array<Real, 6> kPatchLadderMuFrac{
    0.22, 0.38, 0.56, 0.74, 0.86, 0.94};

constexpr std::array<std::array<Real, kEcologyGuildCount>, kRegionCount>
    kDefaultGuildWeights{{
        {0.44, 0.24, 0.08, 0.24},  // Cecum
        {0.20, 0.38, 0.18, 0.24},  // Transverse
        {0.08, 0.20, 0.46, 0.26},  // Descending
    }};

constexpr uint64_t kSaltHostLoad = 0x484F53544C4F4144ULL;
constexpr uint64_t kSaltInitRegion = 0x1A171A1700000100ULL;
constexpr uint64_t kSaltGlobalStep = 0x676C6F62616C5354ULL;
constexpr uint64_t kSaltOuRegion = 0x4F55524547494F4EULL;
constexpr uint64_t kSaltDemoRegion = 0x44454D4F52454700ULL;
constexpr uint64_t kSaltSosMucosal = 0x534F534D55430001ULL;
constexpr uint64_t kSaltSosLuminal = 0x534F534C554D0002ULL;
constexpr uint64_t kSaltToxMucosal = 0x544F584D55430003ULL;
constexpr uint64_t kSaltToxLuminal = 0x544F584C554D0004ULL;
constexpr uint64_t kSaltProphageMuc = 0x50524F504D554305ULL;
constexpr uint64_t kSaltProphageLum = 0x50524F504C554D06ULL;
constexpr uint64_t kSaltLumenBirths = 0x4C554D42ULL;

uint64_t splitmix64_step(uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

[[nodiscard]] layer2::OxygenRegime resolve_ecology_oxygen_regime(
    std::string_view preset) noexcept {
  using enum layer2::OxygenRegime;
  if (preset == "anoxic" || preset == "o2_off") {
    return Anoxic;
  }
  if (preset == "tissue_robin_antibiotic_dtn" ||
      preset == "tissue_robin_antibiotic") {
    return TissueRobinAntibiotic;
  }
  if (preset == "tissue_robin_inflamed" ||
      preset == "tissue_robin_inflamed_dtn") {
    return TissueRobinInflamed;
  }
  return TissueRobinHealthy;
}

constexpr std::array<layer2::GeometryStratum, kPatchStratumCount>
    kCanonicalGeometryStrata{
        layer2::GeometryStratum::Crypt,
        layer2::GeometryStratum::ExposedProximal,
        layer2::GeometryStratum::ExposedDistal,
    };

Real patch_table_interp(Real supply_mult,
                        const std::array<Real, 6>& ys) noexcept {
  const Real lx = std::log(std::max<Real>(supply_mult, 1.0e-9));
  const Real lo = std::log(kPatchLadderSupply.front());
  const Real hi = std::log(kPatchLadderSupply.back());
  if (lx <= lo) return ys.front();
  if (lx >= hi) return ys.back();
  for (size_t i = 0; i + 1 < kPatchLadderSupply.size(); ++i) {
    const Real x0 = std::log(kPatchLadderSupply[i]);
    const Real x1 = std::log(kPatchLadderSupply[i + 1]);
    if (lx >= x0 && lx <= x1) {
      const Real frac = (lx - x0) / std::max<Real>(x1 - x0, 1.0e-12);
      return ys[i] + frac * (ys[i + 1] - ys[i]);
    }
  }
  return ys.back();
}

Real draw_poisson_real(RNG& rng, Real mean) {
  if (!std::isfinite(mean) || mean <= 1.0e-12) return 0.0;
  if (mean < 1.0e4) {
    std::poisson_distribution<int64_t> dist(mean);
    return static_cast<Real>(dist(rng.engine()));
  }
  return std::max<Real>(0.0, mean + std::sqrt(mean) * rng.gaussian(0.0, 1.0));
}

size_t draw_categorical(RNG& rng, const std::vector<Real>& weights) {
  if (weights.empty()) return 0;
  Real total = 0.0;
  for (const Real w : weights) {
    if (w > 0.0) total += w;
  }
  if (total <= 0.0) return 0;
  const Real u = rng.uniform() * total;
  Real acc = 0.0;
  for (size_t i = 0; i < weights.size(); ++i) {
    if (weights[i] > 0.0) acc += weights[i];
    if (u <= acc) return i;
  }
  return weights.size() - 1;
}

ColicinReceptor infer_receptor_from_plasmids(
    const std::vector<std::string>& plasmids) noexcept {
  for (const std::string& p : plasmids) {
    if (p.find("ColE") != std::string::npos || p == "BtuB") {
      return ColicinReceptor::BtuB;
    }
    if (p.find("ColB") != std::string::npos || p.find("ColD") != std::string::npos ||
        p == "FepA") {
      return ColicinReceptor::FepA;
    }
    if (p.find("ColIa") != std::string::npos || p.find("ColIb") != std::string::npos ||
        p == "CirA") {
      return ColicinReceptor::CirA;
    }
    if (p.find("ColM") != std::string::npos || p == "FhuA") {
      return ColicinReceptor::FhuA;
    }
  }
  return ColicinReceptor::None;
}

Real resolve_effective_inner_penetration(const Layer3RegionConfig& rc) noexcept {
  if (rc.inner_penetration >= 0.0) {
    return std::clamp(rc.inner_penetration, 0.0, 1.0);
  }
  return 0.15;
}

Real resolve_effective_outer_retention(const Layer3RegionConfig& rc) noexcept {
  if (rc.outer_retention >= 0.0) {
    return std::clamp(rc.outer_retention, 0.0, 1.0);
  }
  return 0.50;
}

Real resolve_region_lumen_ecoli_cap_per_L(const Layer3Config& c,
                                          const Layer3RegionConfig& rc) noexcept {
  // Host-stratified luminal E. coli carrying density (cells/L) matching
  // Cycle 6C layer3_ecology_prototype_v2.py, scaled by region lumen_k_scale.
  const Real k_scale =
      std::max<Real>((rc.lumen_k_scale > 0.0) ? rc.lumen_k_scale : c.lumen_k_scale,
                     1.0e-9);
  Real base_per_L = 1.2e9;
  if (c.host_preset == "murine_gf_dixenic") {
    base_per_L = 6.0e10;
  } else if (c.host_preset == "murine_strep_spf") {
    base_per_L = 4.8e10;
  } else if (c.host_preset == "murine_conventional_spf") {
    // Preset lumen_k_scale = 0.15 => 4.0e9 * 0.15 = 6.0e8 cells/L.
    base_per_L = 4.0e9;
  } else if (c.host_preset == "murine_consistent") {
    base_per_L = 6.0e8;
  } else if (c.host_preset == "rat_consistent") {
    base_per_L = 8.0e8;
  } else if (c.host_preset == "porcine_consistent") {
    base_per_L = 1.0e9;
  } else if (c.host_preset == "carnivore_fast") {
    base_per_L = 4.0e8;
  }
  return base_per_L * k_scale;
}

uint64_t hash_real(uint64_t h, Real v) noexcept {
  const auto bits = std::bit_cast<uint64_t>(static_cast<double>(v));
  return splitmix64_step(h ^ bits);
}

}  // namespace

std::string_view to_string(StrainOrigin origin) noexcept {
  switch (origin) {
    case StrainOrigin::Seed: return "seed";
    case StrainOrigin::Immigrant: return "immigrant";
    case StrainOrigin::Mutant: return "mutant";
  }
  return "seed";
}

std::string_view to_string(ColicinPhenotype pheno) noexcept {
  switch (pheno) {
    case ColicinPhenotype::Neutral: return "N";
    case ColicinPhenotype::Producer: return "C";
    case ColicinPhenotype::Killer: return "K";
    case ColicinPhenotype::Sensitive: return "S";
    case ColicinPhenotype::Resistant: return "R";
  }
  return "N";
}

std::optional<ColicinPhenotype> colicin_phenotype_from_string(
    std::string_view name) noexcept {
  if (name == "N" || name == "neutral") return ColicinPhenotype::Neutral;
  if (name == "C" || name == "producer") return ColicinPhenotype::Producer;
  if (name == "K" || name == "killer") return ColicinPhenotype::Killer;
  if (name == "S" || name == "sensitive") return ColicinPhenotype::Sensitive;
  if (name == "R" || name == "resistant") return ColicinPhenotype::Resistant;
  return std::nullopt;
}

std::string_view to_string(ColicinReceptor rec) noexcept {
  switch (rec) {
    case ColicinReceptor::BtuB: return "BtuB";
    case ColicinReceptor::FepA: return "FepA";
    case ColicinReceptor::CirA: return "CirA";
    case ColicinReceptor::FhuA: return "FhuA";
    case ColicinReceptor::None: return "none";
  }
  return "none";
}

std::optional<ColicinReceptor> colicin_receptor_from_string(
    std::string_view name) noexcept {
  if (name.empty() || name == "none" || name == "None") {
    return ColicinReceptor::None;
  }
  if (name == "BtuB" || name == "btub") return ColicinReceptor::BtuB;
  if (name == "FepA" || name == "fepa") return ColicinReceptor::FepA;
  if (name == "CirA" || name == "cira") return ColicinReceptor::CirA;
  if (name == "FhuA" || name == "fhua") return ColicinReceptor::FhuA;
  return std::nullopt;
}

ReceptorKineticEntry resolve_receptor_kinetics(
    ColicinReceptor receptor, const ReceptorConfig& rcfg) noexcept {
  ReceptorKineticEntry out;
  out.kill_rate = rcfg.kill_rate_colicin;
  switch (receptor) {
    case ColicinReceptor::BtuB:
      out.kd_tox = rcfg.kd_colicinE_btuB;
      out.kd_lig = rcfg.kd_b12_btuB;
      out.ligand_scale = 1.0;
      break;
    case ColicinReceptor::FepA:
      out.kd_tox = rcfg.kd_colicinB_fepA;
      out.kd_lig = rcfg.kd_enterobactin;
      out.ligand_scale = 1.0;
      break;
    case ColicinReceptor::CirA:
      out.kd_tox = rcfg.kd_colicinIa_cirA;
      out.kd_lig = rcfg.kd_lin_enterobactin;
      out.ligand_scale = rcfg.cirA_linearized_fraction;
      break;
    case ColicinReceptor::FhuA:
      out.kd_tox = rcfg.kd_colicinM_fhuA;
      out.kd_lig = rcfg.kd_ferrichrome;
      out.ligand_scale = 1.0;
      break;
    case ColicinReceptor::None:
      break;
  }
  return out;
}

Real competitive_receptor_occupancy(Real tox_conc, Real lig_conc,
                                    ColicinReceptor receptor,
                                    const ReceptorConfig& rcfg,
                                    Real receptor_expr, Real toxin_aff,
                                    Real ligand_aff) noexcept {
  if (tox_conc <= 0.0 || receptor == ColicinReceptor::None ||
      receptor_expr <= 0.0) {
    return 0.0;
  }
  const ReceptorKineticEntry rp = resolve_receptor_kinetics(receptor, rcfg);
  if (rp.kd_tox <= 0.0 || rp.kd_lig <= 0.0) return 0.0;
  const Real eff_kd_tox = rp.kd_tox / std::max<Real>(toxin_aff, 1.0e-6);
  const Real eff_kd_lig = rp.kd_lig / std::max<Real>(ligand_aff, 1.0e-6);
  const Real tox_term = tox_conc / eff_kd_tox;
  const Real lig_term =
      std::max<Real>(0.0, lig_conc) * rp.ligand_scale / eff_kd_lig;
  return std::clamp(receptor_expr * tox_term / (1.0 + tox_term + lig_term),
                    0.0, 1.0);
}

Real hill_density_factor(Real rho, Real rho_half) noexcept {
  if (rho <= 0.0) return 0.0;
  if (rho_half <= 0.0) return 1.0;
  const Real rho2 = rho * rho;
  const Real half2 = rho_half * rho_half;
  return rho2 / (rho2 + half2);
}

bool is_valid_prophage_recalibration_status(std::string_view status) noexcept {
  return status == "PENDING_POST_FIXPROPHAGE_RECALIBRATION" ||
         status == "CALIBRATED_POST_WAVE_F0" ||
         status == "CALIBRATED_POST_PR_S0_3" ||
         status == "CALIBRATED_POST_WAVE_F4";
}

uint64_t ecology_mix_seed(uint64_t seed, uint64_t a, uint64_t b, uint64_t c,
                          uint64_t d) noexcept {
  uint64_t h = splitmix64_step(seed ^ a);
  h = splitmix64_step(h ^ b);
  h = splitmix64_step(h ^ c);
  return splitmix64_step(h ^ d);
}

Real draw_stochastic_removal(RNG& rng, Real count, Real prob,
                             Real discrete_threshold) {
  if (count <= 0.0 || prob <= 0.0) return 0.0;
  const Real p = std::clamp(prob, 0.0, 1.0);
  if (p >= 1.0) return count;
  if (count < discrete_threshold) {
    const Real fl = std::floor(count);
    const auto n_int = static_cast<int64_t>(fl);
    const Real rem = count - fl;
    Real d_int = 0.0;
    if (n_int > 0) {
      std::binomial_distribution<int64_t> bdist(n_int, p);
      d_int = static_cast<Real>(bdist(rng.engine()));
    }
    return std::min(count, d_int + rem * p);
  }
  const Real mean = count * p;
  const Real sd = std::sqrt(std::max<Real>(mean * (1.0 - p), 0.0));
  return std::clamp(mean + sd * rng.gaussian(0.0, 1.0), 0.0, count);
}

// ── StrainRegistry ──────────────────────────────────────────────────────

void StrainRegistry::clear() {
  strains_.clear();
  all_origins_.clear();
  all_phenotypes_.clear();
  all_names_.clear();
  next_strain_id_ = 0;
}

void StrainRegistry::init(const std::vector<StrainSpecV2>& initial) {
  clear();
  strains_ = initial;
  Int max_id = -1;
  for (const StrainSpecV2& s : strains_) {
    all_origins_[s.strain_id] = s.origin;
    all_phenotypes_[s.strain_id] = s.phenotype;
    all_names_[s.strain_id] = s.name;
    if (s.strain_id > max_id) max_id = s.strain_id;
  }
  next_strain_id_ = max_id + 1;
}

Int StrainRegistry::append(StrainSpecV2 spec) {
  const Int idx = static_cast<Int>(strains_.size());
  all_origins_[spec.strain_id] = spec.origin;
  all_phenotypes_[spec.strain_id] = spec.phenotype;
  all_names_[spec.strain_id] = spec.name;
  if (spec.strain_id >= next_strain_id_) {
    next_strain_id_ = spec.strain_id + 1;
  }
  strains_.push_back(std::move(spec));
  return idx;
}

void StrainRegistry::retain_indices(const std::vector<size_t>& keep) {
  std::vector<StrainSpecV2> next;
  next.reserve(keep.size());
  for (const size_t i : keep) {
    next.push_back(std::move(strains_[i]));
  }
  strains_ = std::move(next);
}

void StrainRegistry::restore(std::vector<StrainSpecV2> strains,
                             std::map<Int, StrainOrigin> all_origins,
                             std::map<Int, ColicinPhenotype> all_phenotypes,
                             std::map<Int, std::string> all_names,
                             Int next_strain_id) {
  strains_ = std::move(strains);
  all_origins_ = std::move(all_origins);
  all_phenotypes_ = std::move(all_phenotypes);
  all_names_ = std::move(all_names);
  for (const StrainSpecV2& s : strains_) {
    all_origins_[s.strain_id] = s.origin;
    all_phenotypes_[s.strain_id] = s.phenotype;
    all_names_[s.strain_id] = s.name;
  }
  next_strain_id_ = next_strain_id;
}

// ── ColicinEcologyEngine ────────────────────────────────────────────────

std::vector<uint8_t> build_prefix_balanced_strata(
    Int n_patches, const std::array<Real, kPatchStratumCount>& fracs) {
  const auto n = static_cast<size_t>(std::max<Int>(0, n_patches));
  std::array<Real, kPatchStratumCount> w{
      std::max<Real>(0.0, fracs[0]),
      std::max<Real>(0.0, fracs[1]),
      std::max<Real>(0.0, fracs[2]),
  };
  if (const Real w_sum = w[0] + w[1] + w[2]; w_sum > 0.0) {
    for (size_t j = 0; j < kPatchStratumCount; ++j) {
      w[j] /= w_sum;
    }
  } else {
    w = {0.10, 0.45, 0.45};
  }

  std::vector<uint8_t> out(n, 0);
  std::array<Int, kPatchStratumCount> counts{0, 0, 0};
  for (size_t p = 0; p < n; ++p) {
    const auto k = static_cast<Real>(p + 1);
    size_t best_j = 0;
    Real best_deficit = -std::numeric_limits<Real>::infinity();
    for (size_t j = 0; j < kPatchStratumCount; ++j) {
      if (w[j] <= 0.0) {
        continue;
      }
      const Real deficit = k * w[j] - static_cast<Real>(counts[j]);
      if (deficit > best_deficit + 1.0e-12) {
        best_deficit = deficit;
        best_j = j;
      }
    }
    out[p] = static_cast<uint8_t>(best_j);
    ++counts[best_j];
  }
  return out;
}

bool ColicinEcologyEngine::any_stratum_t_unit_from_measured_knot()
    const noexcept {
  if (!patch_table_v2_coupled_) {
    return false;
  }
  for (Int r = 0; r < kRegionCount; ++r) {
    for (size_t st = 0; st < kPatchStratumCount; ++st) {
      if (stratum_cache_[static_cast<size_t>(r)][st]
              .t_unit_from_measured_knot) {
        return true;
      }
    }
  }
  return false;
}

namespace {

[[nodiscard]] interfaces_v2::TUnitRecalibrationStatus
resolve_effective_t_unit_status(
    const Layer3Config& c,
    interfaces_v2::TUnitRecalibrationStatus table_default) {
  auto eff_status = table_default;
  if (!c.t_unit_recalibration_status.empty()) {
    const auto parsed = interfaces_v2::t_unit_recalibration_status_from_string(
        c.t_unit_recalibration_status);
    if (!parsed.has_value() ||
        *parsed == interfaces_v2::TUnitRecalibrationStatus::Unset) {
      throw ConfigError("invalid layer3.t_unit_recalibration_status: '" +
                        c.t_unit_recalibration_status + "'");
    }
    eff_status = *parsed;
  }
  if (eff_status == interfaces_v2::TUnitRecalibrationStatus::Unset) {
    eff_status =
        interfaces_v2::TUnitRecalibrationStatus::PendingPostTrackDRecalibration;
  }
  return eff_status;
}

}  // namespace

void ColicinEcologyEngine::init_patch_table_v2_coupling(
    const SimulationConfig& cfg,
    std::shared_ptr<const layer2::PatchTableV2> shared_table_v2) {
  const Layer3Config& c = cfg.layer3;
  patch_table_v2_coupled_ = c.use_patch_table_v2;
  patch_table_v2_mc_seed_ = 0;
  patch_table_v2_supply_mode_ = c.patch_table_v2_stratum_supply_mode;
  patch_table_v2_t_unit_scale_ = c.patch_table_v2_t_unit_scale;
  table_v2_.reset();
  patch_stratum_.clear();
  stratum_weights_ = {0.10, 0.45, 0.45};
  stratum_cache_ = {};
  region_lumen_t_unit_.fill(
      std::isfinite(c.t_unit_patch_mol_m3) ? c.t_unit_patch_mol_m3 : 0.0);
  region_inner_thickness_um_.fill(100.0);
  region_outer_thickness_um_.fill(50.0);

  if (!patch_table_v2_coupled_) {
    return;
  }

  layer2::PatchTableV2 working;
  if (shared_table_v2 != nullptr) {
    working = *shared_table_v2;
  } else if (!c.patch_table_v2_path.empty()) {
    working = layer2::PatchTableV2::load_and_verify(
        c.patch_table_v2_path, cfg.fixes.metabolism.yield_carbon,
        cfg.fixes.metabolism.acid_inhibition_enabled,
        layer2::PatchTableV2::kReferenceOxygenPresetHash, false,
        cfg.layer2.allow_legacy_v1_schema);
  } else if (c.allow_reference_patch_table_v2) {
    working = layer2::PatchTableV2::make_reference_default_for_tests();
  } else {
    throw ConfigError(
        "ColicinEcologyEngine requires layer3.patch_table_v2_path when "
        "layer3.use_patch_table_v2 = true");
  }

  if (c.prophage_inducible_hazard_per_s > 0.0 &&
      working.colicin_defaults().prophage_recalibration_status ==
          interfaces_v2::ProphageRecalibrationStatus::Unset) {
    throw ConfigError(
        "PatchTableV2 colicin_defaults.prophage_recalibration_status must "
        "not be Unset when layer3.prophage_inducible_hazard_per_s > 0");
  }

  if (std::isfinite(c.t_unit_patch_mol_m3) && c.t_unit_patch_mol_m3 > 0.0) {
    const auto eff_status = resolve_effective_t_unit_status(
        c, working.colicin_defaults().t_unit_recalibration_status);
    working.override_t_unit_patch(c.t_unit_patch_mol_m3, eff_status);
  }

  patch_table_v2_mc_seed_ = c.patch_table_v2_mc_replicate_seed;
  if (patch_table_v2_mc_seed_ != 0) {
    working = working.sample_mc_replicate(patch_table_v2_mc_seed_);
  }
  table_v2_ = std::make_shared<const layer2::PatchTableV2>(std::move(working));

  const std::array<Real, kPatchStratumCount> raw_w{
      std::max<Real>(0.0, cfg.layer2.crypt.fraction),
      std::max<Real>(0.0, cfg.layer2.exposed_proximal.fraction),
      std::max<Real>(0.0, cfg.layer2.exposed_distal.fraction),
  };
  if (const Real w_sum = raw_w[0] + raw_w[1] + raw_w[2]; w_sum > 0.0) {
    for (size_t j = 0; j < kPatchStratumCount; ++j) {
      stratum_weights_[j] = raw_w[j] / w_sum;
    }
  }
  patch_stratum_ = build_prefix_balanced_strata(n_patches_, stratum_weights_);
}

void ColicinEcologyEngine::populate_region_stratum_cache(
    size_t idx, const Layer3RegionConfig& rc, const Layer3Config& c,
    layer2::OxygenRegime o2_regime,
    const std::array<Real, kPatchStratumCount>& stratum_supply_mult,
    Real patch_area_mm2, bool explicit_zero_t_unit) {
  Real w_k_sum = 0.0;
  Real w_mu_sum = 0.0;
  Real w_t_unit_sum = 0.0;
  Real w_inner_um = 0.0;
  Real w_outer_um = 0.0;
  for (size_t st = 0; st < kPatchStratumCount; ++st) {
    const layer2::GeometryStratum geom_st = kCanonicalGeometryStrata[st];
    const Real s_eff =
        std::max<Real>(1.0e-9, rc.patch_supply_scale * stratum_supply_mult[st]);
    const layer2::PatchTableEntryV2 entry =
        table_v2_->lookup(s_eff, o2_regime, geom_st);
    const bool measured_t_unit =
        table_v2_->has_measured_colicin_t_unit(geom_st, o2_regime);

    PatchStratumParamsV2 sp;
    sp.K_cells = std::max<Real>(
        1.0, entry.k_micro_per_mm2_stat.mean * patch_area_mm2);
    sp.mu_gross_per_s = std::max<Real>(0.0, entry.mu_gross_stat.mean);
    sp.shed_passive_per_s =
        std::max<Real>(0.0, entry.shed_rate_per_s_stat.mean);
    sp.supply_mult_effective = s_eff;
    if (!explicit_zero_t_unit) {
      Real t_val = std::isfinite(entry.T_unit_patch_mol_m3)
                       ? std::max<Real>(0.0, entry.T_unit_patch_mol_m3)
                       : 0.0;
      if (measured_t_unit) {
        t_val *= c.patch_table_v2_t_unit_scale;
      }
      sp.t_unit_patch_mol_m3 = t_val;
      sp.t_unit_from_measured_knot = measured_t_unit;
    }
    stratum_cache_[idx][st] = sp;
    const Real w_st = stratum_weights_[st];
    w_k_sum += w_st * sp.K_cells;
    w_mu_sum += w_st * sp.mu_gross_per_s;
    w_t_unit_sum += w_st * sp.t_unit_patch_mol_m3;
    w_inner_um += w_st * entry.inner_thickness_um;
    w_outer_um += w_st * entry.outer_thickness_um;
  }
  patch_K_[idx] = std::max<Real>(1.0, w_k_sum);
  patch_mu_[idx] = std::max<Real>(0.0, w_mu_sum);
  region_lumen_t_unit_[idx] = std::max<Real>(0.0, w_t_unit_sum);
  region_inner_thickness_um_[idx] = w_inner_um;
  region_outer_thickness_um_[idx] = w_outer_um;
}

void ColicinEcologyEngine::init(
    const SimulationConfig& cfg,
    const std::vector<Layer3RegionConfig>& resolved_regions,
    std::shared_ptr<const layer2::PatchTableV2> shared_table_v2) {
  cfg_ = &cfg;
  regions_cfg_ = resolved_regions;
  base_seed_ = cfg.seed;
  const Layer3Config& c = cfg.layer3;
  n_patches_ = c.n_patches_per_region;
  time_s_ = 0.0;
  step_count_ = 0;
  post_purge_f_ecoli_applied_ = false;

  // C1-01: Draw host load log-normal multiplier once at init() from cfg.seed.
  if (c.eco_host_load_log_sigma > 0.0) {
    RNG host_rng(ecology_mix_seed(base_seed_, kSaltHostLoad));
    host_load_scale_ =
        std::exp(host_rng.gaussian(0.0, c.eco_host_load_log_sigma));
  } else {
    host_load_scale_ = 1.0;
  }

  // Build initial StrainSpecV2 list from cfg.initial_strains.
  std::vector<StrainSpecV2> initial_specs;
  initial_specs.reserve(cfg.initial_strains.size());
  for (size_t i = 0; i < cfg.initial_strains.size(); ++i) {
    const auto& src = cfg.initial_strains[i];
    StrainSpecV2 spec;
    spec.strain_id = static_cast<Int>(i);
    spec.name = src.name.empty() ? ("strain_" + std::to_string(i)) : src.name;
    spec.origin = StrainOrigin::Seed;
    spec.parent_id = -1;
    spec.arrival_day = 0.0;
    spec.phylogroup = src.phylogroup.empty() ? "A" : src.phylogroup;
    Int gid = src.guild_id;
    if (i < c.guild_id_by_strain.size()) {
      gid = static_cast<Int>(c.guild_id_by_strain[i]);
    }
    spec.guild_id = std::clamp(gid, 0, kEcologyGuildCount - 1);
    spec.regional_mu_bias = src.regional_mu_bias;
    spec.regional_attach_bias = src.regional_attach_bias;

    if (const auto ph = colicin_phenotype_from_string(src.phenotype);
        ph.has_value()) {
      spec.phenotype = *ph;
    } else if (!src.plasmids.empty()) {
      spec.phenotype = ColicinPhenotype::Producer;
    } else {
      spec.phenotype = ColicinPhenotype::Neutral;
    }

    if (const auto rec = colicin_receptor_from_string(src.target_receptor);
        rec.has_value() && *rec != ColicinReceptor::None) {
      spec.target_receptor = *rec;
    } else {
      spec.target_receptor = infer_receptor_from_plasmids(src.plasmids);
    }

    spec.is_immune = src.is_immune ||
                     (spec.phenotype == ColicinPhenotype::Producer &&
                      spec.target_receptor != ColicinReceptor::None);
    spec.toxin_affinity = src.toxin_affinity;
    if (spec.phenotype == ColicinPhenotype::Resistant &&
        src.toxin_affinity == 1.0) {
      spec.toxin_affinity = 0.0;
    }
    if (src.plasmid_cost.has_value()) {
      spec.plasmid_cost = *src.plasmid_cost;
    } else if (spec.phenotype == ColicinPhenotype::Producer) {
      spec.plasmid_cost = c.plasmid_carriage_cost;
    }
    if (src.resistance_cost.has_value()) {
      spec.resistance_cost = *src.resistance_cost;
    } else if (spec.phenotype == ColicinPhenotype::Resistant) {
      spec.resistance_cost = c.resistance_cost;
    }
    if (src.sos_lysis_enabled.has_value()) {
      spec.sos_lysis_enabled = *src.sos_lysis_enabled;
    } else {
      spec.sos_lysis_enabled = (spec.phenotype == ColicinPhenotype::Producer);
    }
    const bool lys_from_prev =
        src.lysogen_prevalence.has_value() && *src.lysogen_prevalence > 0.0 &&
        src.active_inducible_fraction.value_or(1.0) > 0.0;
    spec.is_lysogen = src.is_lysogen || lys_from_prev;
    initial_specs.push_back(std::move(spec));
  }
  registry_.init(initial_specs);

  const auto& barrier = interfaces_v2::kLockedC1MucusWeights;
  const Real patch_area_m2 =
      cfg.layer2.patch_lateral_m * cfg.layer2.patch_lateral_m;
  const Real patch_area_mm2 = layer2::PatchTableV2::patch_area_mm2_from_meters(
      cfg.layer2.patch_lateral_m, cfg.layer2.patch_lateral_m);
  const bool sparse_v2 =
      c.is_interfaces_v2_active() &&
      c.coupling_mode ==
          interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;

  // Branch C (v2.2.0): Resolve optional PatchTableV2 coupling and stratum
  // apportionment schedule once at initialization.
  init_patch_table_v2_coupling(cfg, std::move(shared_table_v2));

  const layer2::OxygenRegime o2_regime =
      resolve_ecology_oxygen_regime(cfg.layer2.live_oxygen_preset);
  const std::array<Real, kPatchStratumCount> stratum_supply_mult =
      (c.patch_table_v2_stratum_supply_mode ==
       PatchTableV2StratumSupplyMode::UniformRegional)
          ? std::array<Real, kPatchStratumCount>{1.0, 1.0, 1.0}
          : std::array<Real, kPatchStratumCount>{
                cfg.layer2.crypt.supply_mult,
                cfg.layer2.exposed_proximal.supply_mult,
                cfg.layer2.exposed_distal.supply_mult,
            };
  const bool explicit_zero_t_unit =
      std::isfinite(c.t_unit_patch_mol_m3) && c.t_unit_patch_mol_m3 == 0.0;

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const Layer3RegionConfig& rc = regions_cfg_[idx];
    transit_s_[idx] = std::max<Real>(rc.transit_h, 1.0e-6) * 3600.0;
    vol_L_[idx] = std::max<Real>(rc.lumen_volume_L, 1.0e-9);
    vol_m3_[idx] = vol_L_[idx] * 1.0e-3;
    out_surv_[idx] = std::clamp(rc.outflow_survival, 0.0, 1.0);
    region_f_ecoli_[idx] = (rc.f_ecoli > 0.0) ? rc.f_ecoli : c.f_ecoli;

    if (sparse_v2) {
      const auto sc = interfaces_v2::compute_focal_exit_scaling(
          region_f_ecoli_[idx], rc.mucosal_area_m2, patch_area_m2, n_patches_);
      exit_scale_[idx] = sc.exit_scale;
      active_patch_counts_[idx] = sc.n_active_patches;
    } else {
      const Real area_frac = std::clamp(
          static_cast<Real>(n_patches_) * patch_area_m2 /
              std::max<Real>(rc.mucosal_area_m2, 1.0e-12),
          0.0, 1.0);
      exit_scale_[idx] = c.scale_pool_exit_by_area_fraction
                             ? (area_frac > 0.0 ? 1.0 / area_frac : 1.0)
                             : 1.0;
      active_patch_counts_[idx] = n_patches_;
    }

    const Real inner_pen = resolve_effective_inner_penetration(rc);
    const Real outer_ret = resolve_effective_outer_retention(rc);
    const Real inner_w = std::max<Real>(inner_pen, 0.0);
    const Real outer_w = 1.0 + std::max<Real>(outer_ret, 0.0);
    region_inner_frac_[idx] =
        (inner_w + outer_w > 0.0) ? (inner_w / (inner_w + outer_w)) : 0.0;
    const Real pool_exit_atten = barrier.pool_exit_scale(outer_ret);
    reattach_acc_f_[idx] =
        std::clamp(0.45 + 0.55 * outer_ret + 0.25 * inner_pen, 0.20, 1.60);
    shed_mult_r_[idx] = std::max<Real>(
        0.25, (1.0 + 0.55 * (10.0 / std::max<Real>(rc.transit_h, 0.5) - 1.0)) *
                  pool_exit_atten);

    if (patch_table_v2_coupled_) {
      populate_region_stratum_cache(idx, rc, c, o2_regime, stratum_supply_mult,
                                    patch_area_mm2, explicit_zero_t_unit);
    } else {
      patch_K_[idx] = patch_table_interp(rc.patch_supply_scale, kPatchLadderPeak);
      patch_mu_[idx] =
          patch_table_interp(rc.patch_supply_scale, kPatchLadderMuFrac) *
          kPatchMuMaxPerS;
    }
    lumen_K_[idx] = vol_L_[idx] * resolve_region_lumen_ecoli_cap_per_L(c, rc) *
                    std::max<Real>(c.eco_lumen_bloom_density_scale, 1.0e-6) *
                    host_load_scale_;

    const bool apply_mucosal_acid =
        cfg.fixes.metabolism.acid_inhibition_enabled &&
        (!patch_table_v2_coupled_ ||
         !table_v2_->provenance().acid_inhibition_enabled);
    if (cfg.fixes.metabolism.acid_inhibition_enabled) {
      const Real block_l = metabolic_mode::acid_inhibition(
          rc.background_scfa_mol_m3, rc.ph, cfg.fixes.metabolism.acetate_pKa,
          cfg.fixes.metabolism.acid_inhibition_Ki,
          cfg.fixes.metabolism.acid_inhibition_max);
      acid_fac_[idx] = 1.0 - block_l;
      if (apply_mucosal_acid) {
        const Real ph_muc =
            (c.mucosal_ph_mode ==
             interfaces_v2::MucosalPhMode::JuxtamucosalHco3Buffered)
                ? ((rc.mucosal_ph_buffered > 0.0) ? rc.mucosal_ph_buffered
                                                  : c.mucosal_ph_buffered)
                : rc.ph;
        const Real block_m = metabolic_mode::acid_inhibition(
            rc.background_scfa_mol_m3, ph_muc, cfg.fixes.metabolism.acetate_pKa,
            cfg.fixes.metabolism.acid_inhibition_Ki,
            cfg.fixes.metabolism.acid_inhibition_max);
        mucosal_acid_fac_[idx] = 1.0 - block_m;
      } else {
        mucosal_acid_fac_[idx] = 1.0;
      }
    } else {
      acid_fac_[idx] = 1.0;
      mucosal_acid_fac_[idx] = 1.0;
    }

    const Real monod =
        rc.lumen_carbon_mol_m3 / (kLumenKmCarbonMolM3 + rc.lumen_carbon_mol_m3);
    mu_base_l_[idx] = kLumenMuMaxBasePerS *
                      cfg.chem_env.oxygen.anaerobic_mu_factor * monod *
                      acid_fac_[idx];

    Real w_sum = 0.0;
    for (int g = 0; g < kEcologyGuildCount; ++g) {
      guild_weights_[idx][static_cast<size_t>(g)] =
          kDefaultGuildWeights[idx][static_cast<size_t>(g)];
      w_sum += guild_weights_[idx][static_cast<size_t>(g)];
    }
    for (int g = 0; g < kEcologyGuildCount; ++g) {
      guild_weights_[idx][static_cast<size_t>(g)] /= std::max<Real>(w_sum, 1e-12);
      guild_K_[idx][static_cast<size_t>(g)] =
          lumen_K_[idx] * guild_weights_[idx][static_cast<size_t>(g)];
    }
  }

  // Initialize luminal and mucosal patch populations per region.
  const size_t n_s = registry_.size();
  bool any_positive_count = false;
  for (const auto& src : cfg.initial_strains) {
    if (src.count > 0) {
      any_positive_count = true;
      break;
    }
  }
  Real total_count_weight = 0.0;
  for (const auto& src : cfg.initial_strains) {
    const Int w = any_positive_count ? std::max<Int>(0, src.count)
                                     : std::max<Int>(1, src.count);
    total_count_weight += static_cast<Real>(w);
  }
  const Real seed_base = std::max<Real>(c.lumen_seed_cells, 0.0);
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    lumen_[idx].assign(n_s, 0.0);
    const Real vol_ratio = vol_L_[idx] / std::max<Real>(vol_L_[0], 1.0e-12);
    for (size_t g = 0; g < n_s; ++g) {
      const Int w = any_positive_count
                        ? std::max<Int>(0, cfg.initial_strains[g].count)
                        : std::max<Int>(1, cfg.initial_strains[g].count);
      const Real frac =
          static_cast<Real>(w) / std::max<Real>(total_count_weight, 1.0);
      lumen_[idx][g] = seed_base * frac * vol_ratio;
    }

    patches_[idx].assign(static_cast<size_t>(n_patches_) * n_s, 0.0);
    const Int active_p = std::clamp(active_patch_counts_[idx], 1, n_patches_);
    const Real inner_pen = resolve_effective_inner_penetration(regions_cfg_[idx]);
    const Real outer_ret = resolve_effective_outer_retention(regions_cfg_[idx]);
    const Real init_occ =
        std::clamp(0.18 + 0.35 * outer_ret + 0.15 * inner_pen, 0.05, 0.85);
    const Int n_occ = std::clamp(
        static_cast<Int>(std::llround(init_occ * static_cast<Real>(active_p))),
        1, active_p);

    RNG rng_r(ecology_mix_seed(base_seed_, kSaltInitRegion,
                               static_cast<uint64_t>(r)));
    std::vector<Int> patch_indices(static_cast<size_t>(active_p));
    std::iota(patch_indices.begin(), patch_indices.end(), 0);
    for (Int k = 0; k < n_occ; ++k) {
      const Int pick = rng_r.randint(k, active_p - 1);
      std::swap(patch_indices[static_cast<size_t>(k)],
                patch_indices[static_cast<size_t>(pick)]);
    }

    std::vector<Real> founder_w(n_s, 0.0);
    for (size_t g = 0; g < n_s; ++g) {
      const auto& sp = registry_.at(g);
      const Real gw = guild_weights_[idx][static_cast<size_t>(sp.guild_id)];
      const bool active = !any_positive_count || cfg.initial_strains[g].count > 0;
      founder_w[g] =
          active ? (std::max<Real>(lumen_[idx][g], 1.0) *
                    sp.regional_attach_bias[idx] * gw)
                 : 0.0;
    }
    const Real init_cells_per_patch = std::round(0.65 * patch_K_[idx]);
    for (Int k = 0; k < n_occ; ++k) {
      const size_t p = static_cast<size_t>(patch_indices[static_cast<size_t>(k)]);
      const size_t founder = draw_categorical(rng_r, founder_w);
      const Real init_cells_p =
          patch_table_v2_coupled_
              ? std::round(0.65 * stratum_cache_[idx][patch_stratum_[p]].K_cells)
              : init_cells_per_patch;
      patches_[idx][p * n_s + founder] = init_cells_p;
    }

    lumen_toxin_[idx].fill(0.0);
    env_shared_[idx] = 0.0;
    env_guild_[idx].fill(0.0);
    region_mucosal_births_[idx] = 0.0;
    strain_toxin_deaths_[idx].clear();
    strain_sos_deaths_[idx].clear();
    strain_prophage_deaths_[idx].clear();
    last_shed_rate_[idx] = 0.0;
    last_colicin_kill_rate_[idx] = 0.0;
    last_sos_lysis_rate_[idx] = 0.0;
    last_mean_mu_[idx] = 0.0;
  }
  last_step_stool_by_strain_.clear();

  ledger_ = {};
  ledger_.init_expected(stocks());
  rebuild_traits();
}

void ColicinEcologyEngine::rebuild_traits() {
  const size_t n_s = registry_.size();
  const ReceptorConfig& rcfg = cfg_->fixes.receptor;
  guild_ids_.assign(n_s, 0);
  cost_mult_.assign(n_s, 1.0);
  sos_enabled_.assign(n_s, 0);
  is_lysogen_.assign(n_s, 0);
  prod_rec_.assign(n_s, -1);

  for (int k = 0; k < kColicinReceptorCount; ++k) {
    imm_mask_[static_cast<size_t>(k)].assign(n_s, 1.0);
    tox_aff_[static_cast<size_t>(k)].assign(n_s, 1.0);
  }

  for (size_t g = 0; g < n_s; ++g) {
    const StrainSpecV2& s = registry_.at(g);
    guild_ids_[g] = std::clamp(s.guild_id, 0, kEcologyGuildCount - 1);
    cost_mult_[g] =
        std::max<Real>(0.01, 1.0 - s.plasmid_cost - s.resistance_cost);
    sos_enabled_[g] = s.sos_lysis_enabled ? 1 : 0;
    is_lysogen_[g] = s.is_lysogen ? 1 : 0;

    const int ri = static_cast<int>(s.target_receptor);
    if (s.phenotype == ColicinPhenotype::Producer && ri >= 0 &&
        ri < kColicinReceptorCount) {
      prod_rec_[g] = ri;
      if (s.is_immune) {
        imm_mask_[static_cast<size_t>(ri)][g] = rcfg.immunity_factor;
      }
    } else if (s.phenotype == ColicinPhenotype::Killer && ri >= 0 &&
               ri < kColicinReceptorCount && s.is_immune) {
      imm_mask_[static_cast<size_t>(ri)][g] = rcfg.immunity_factor;
    }

    if (ri >= 0 && ri < kColicinReceptorCount) {
      tox_aff_[static_cast<size_t>(ri)][g] = s.toxin_affinity;
    } else if (s.phenotype == ColicinPhenotype::Resistant) {
      tox_aff_[0][g] = 0.0;
    }
  }

  for (int k = 0; k < kColicinReceptorCount; ++k) {
    const auto rec = static_cast<ColicinReceptor>(k);
    const ReceptorKineticEntry rp = resolve_receptor_kinetics(rec, rcfg);
    kill_rates_[static_cast<size_t>(k)] = rp.kill_rate;
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto r_idx = static_cast<size_t>(r);
      const Layer3RegionConfig& rc = regions_cfg_[r_idx];
      Real lig_conc = 1.0e-6;
      if (rec == ColicinReceptor::BtuB) {
        lig_conc = (rcfg.btuB_competitor_conc >= 0.0)
                       ? rcfg.btuB_competitor_conc
                       : (rc.ligand_b12_mol_m3 * rcfg.b12_free_fraction);
      } else if (rec == ColicinReceptor::FepA || rec == ColicinReceptor::CirA) {
        lig_conc = rc.ligand_iron_mol_m3;
      }
      const Real comp =
          1.0 + (std::max<Real>(0.0, lig_conc) * rp.ligand_scale) /
                    std::max<Real>(rp.kd_lig, 1.0e-18);
      app_kd_[r_idx][static_cast<size_t>(k)].assign(n_s, 1.0);
      for (size_t g = 0; g < n_s; ++g) {
        const Real aff =
            std::max<Real>(tox_aff_[static_cast<size_t>(k)][g], 1.0e-6);
        const Real eff_kd = rp.kd_tox / aff;
        app_kd_[r_idx][static_cast<size_t>(k)][g] = eff_kd * comp;
      }
    }
  }
}

void ColicinEcologyEngine::append_strain_storage(StrainSpecV2 spec,
                                                 Real init_lumen_r0) {
  const size_t old_n = registry_.size();
  const size_t new_n = old_n + 1;
  registry_.append(std::move(spec));
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    lumen_[idx].push_back((r == 0) ? init_lumen_r0 : 0.0);
    std::vector<Real> grown(static_cast<size_t>(n_patches_) * new_n, 0.0);
    for (Int p = 0; p < n_patches_; ++p) {
      const size_t up = static_cast<size_t>(p);
      for (size_t g = 0; g < old_n; ++g) {
        grown[up * new_n + g] = patches_[idx][up * old_n + g];
      }
    }
    patches_[idx] = std::move(grown);
  }
  rebuild_traits();
}

void ColicinEcologyEngine::prune_extinct() {
  const size_t n_s = registry_.size();
  if (n_s <= 4) return;
  std::vector<size_t> keep;
  keep.reserve(n_s);
  for (size_t g = 0; g < n_s; ++g) {
    Real sum = 0.0;
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto idx = static_cast<size_t>(r);
      sum += lumen_[idx][g];
      for (Int p = 0; p < n_patches_; ++p) {
        sum += patches_[idx][static_cast<size_t>(p) * n_s + g];
      }
    }
    if (sum > 0.0) keep.push_back(g);
  }
  if (keep.empty() || keep.size() == n_s) return;

  const size_t new_n = keep.size();
  registry_.retain_indices(keep);
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    std::vector<Real> next_l(new_n, 0.0);
    for (size_t k = 0; k < new_n; ++k) {
      next_l[k] = lumen_[idx][keep[k]];
    }
    lumen_[idx] = std::move(next_l);

    std::vector<Real> next_p(static_cast<size_t>(n_patches_) * new_n, 0.0);
    for (Int p = 0; p < n_patches_; ++p) {
      const size_t up = static_cast<size_t>(p);
      for (size_t k = 0; k < new_n; ++k) {
        next_p[up * new_n + k] = patches_[idx][up * n_s + keep[k]];
      }
    }
    patches_[idx] = std::move(next_p);
  }
  rebuild_traits();
}

void ColicinEcologyEngine::apply_open_genotype_events(Real dt, RNG& grng) {
  const Layer3Config& c = cfg_->layer3;
  const Real day_now = (time_s_ + dt) / 86400.0;
  const bool imm_enabled =
      c.eco_immigration_enabled || cfg_->immigration.enabled;

  if (imm_enabled && c.eco_immigration_rate_per_day > 0.0) {
    const Real p_imm =
        1.0 - std::exp(-c.eco_immigration_rate_per_day * dt / 86400.0);
    if (grng.bernoulli(p_imm)) {
      const Int sid = registry_.allocate_strain_id();
      const Int gid = grng.randint(0, kEcologyGuildCount - 1);
      StrainSpecV2 spec;
      spec.strain_id = sid;
      spec.name = "imm_" + std::to_string(sid);
      spec.origin = StrainOrigin::Immigrant;
      spec.parent_id = -1;
      spec.arrival_day = day_now;
      spec.phylogroup = "A";
      spec.guild_id = gid;
      spec.phenotype = ColicinPhenotype::Neutral;
      if (!c.eco_neutral_immigrant_regions) {
        const Real base_fit = grng.gaussian(c.eco_immigrant_fitness_mean,
                                            c.eco_immigrant_fitness_sd);
        Real mean_gw = 0.0;
        for (Int r = 0; r < kRegionCount; ++r) {
          mean_gw += guild_weights_[static_cast<size_t>(r)]
                                   [static_cast<size_t>(gid)];
        }
        mean_gw /= static_cast<Real>(kRegionCount);
        for (Int r = 0; r < kRegionCount; ++r) {
          const auto idx = static_cast<size_t>(r);
          const Real gw = guild_weights_[idx][static_cast<size_t>(gid)];
          spec.regional_mu_bias[idx] =
              0.28 * (gw - mean_gw) + base_fit + grng.gaussian(0.0, 0.02);
          const Real att_proto = gw / std::max<Real>(mean_gw, 1.0e-6);
          spec.regional_attach_bias[idx] =
              att_proto * std::exp(grng.gaussian(0.0, 0.20));
        }
      }
      const Real bolus =
          std::max<Real>(1.0, std::round(c.eco_immigration_bolus_cells));
      append_strain_storage(std::move(spec), bolus);
      ledger_.luminal_immigrations += bolus;
      ledger_.add_net(bolus);
    }
  }

  if (c.eco_mutation_enabled && c.eco_mutation_rate_per_day > 0.0) {
    const Real p_mut =
        1.0 - std::exp(-c.eco_mutation_rate_per_day * dt / 86400.0);
    if (grng.bernoulli(p_mut)) {
      const size_t n_s = registry_.size();
      std::vector<Real> tot_s(n_s, 0.0);
      Real tot_all = 0.0;
      for (size_t g = 0; g < n_s; ++g) {
        for (Int r = 0; r < kRegionCount; ++r) {
          const auto idx = static_cast<size_t>(r);
          tot_s[g] += lumen_[idx][g];
          for (Int p = 0; p < n_patches_; ++p) {
            tot_s[g] += patches_[idx][static_cast<size_t>(p) * n_s + g];
          }
        }
        tot_all += tot_s[g];
      }
      if (tot_all > 1.0e4) {
        const size_t p_idx = draw_categorical(grng, tot_s);
        std::vector<Real> rc_lum(kRegionCount, 0.0);
        Real rc_sum = 0.0;
        for (Int r = 0; r < kRegionCount; ++r) {
          rc_lum[static_cast<size_t>(r)] =
              lumen_[static_cast<size_t>(r)][p_idx];
          rc_sum += rc_lum[static_cast<size_t>(r)];
        }
        if (rc_sum > 2.0e5) {
          const size_t r_pick = draw_categorical(grng, rc_lum);
          const Real bolus =
              std::max<Real>(1.0, std::round(c.eco_immigration_bolus_cells));
          const Real conv = std::min(bolus, 0.05 * lumen_[r_pick][p_idx]);
          if (conv >= 1.0) {
            const StrainSpecV2 par = registry_.at(p_idx);
            StrainSpecV2 mut = par;
            mut.strain_id = registry_.allocate_strain_id();
            mut.name = "mut_" + std::to_string(mut.strain_id);
            mut.origin = StrainOrigin::Mutant;
            mut.parent_id = par.strain_id;
            mut.arrival_day = day_now;
            const Real dfit = grng.gaussian(c.eco_mutant_fitness_mean,
                                            c.eco_mutant_fitness_sd);
            for (Int r = 0; r < kRegionCount; ++r) {
              const auto idx = static_cast<size_t>(r);
              mut.regional_mu_bias[idx] =
                  par.regional_mu_bias[idx] + dfit + grng.gaussian(0.0, 0.02);
              mut.regional_attach_bias[idx] =
                  par.regional_attach_bias[idx] *
                  std::exp(grng.gaussian(0.0, 0.12));
            }
            const size_t new_idx = registry_.size();
            append_strain_storage(std::move(mut), 0.0);
            // Strictly mass-conserving cell conversion (zero net cell creation).
            lumen_[r_pick][p_idx] -= conv;
            lumen_[r_pick][new_idx] += conv;
            ++ledger_.mutation_conversions;
          }
        }
      }
    }
  }
}

bool ColicinEcologyEngine::purge_window_active() const noexcept {
  if (cfg_ == nullptr || !cfg_->layer3.purge.enabled) return false;
  const Real start_s = cfg_->layer3.purge.trigger_time_h * 3600.0;
  const Real end_s = start_s + cfg_->layer3.purge.duration_h * 3600.0;
  return time_s_ >= start_s && time_s_ < end_s;
}

Real ColicinEcologyEngine::purge_overlap_fraction(Real dt) const noexcept {
  if (cfg_ == nullptr || !cfg_->layer3.purge.enabled || dt <= 0.0) return 0.0;
  const Real start_s = cfg_->layer3.purge.trigger_time_h * 3600.0;
  const Real end_s = start_s + cfg_->layer3.purge.duration_h * 3600.0;
  const Real overlap = std::min(time_s_ + dt, end_s) - std::max(time_s_, start_s);
  return (overlap > 0.0) ? std::clamp(overlap / dt, 0.0, 1.0) : 0.0;
}

void ColicinEcologyEngine::update_purge_f_ecoli_if_needed() {
  const auto& p = cfg_->layer3.purge;
  if (!p.enabled || post_purge_f_ecoli_applied_ ||
      p.f_ecoli_post_purge <= 0.0) {
    return;
  }
  const Real end_s = (p.trigger_time_h + p.duration_h) * 3600.0;
  if (time_s_ < end_s) return;
  post_purge_f_ecoli_applied_ = true;
  const Real patch_area_m2 =
      cfg_->layer2.patch_lateral_m * cfg_->layer2.patch_lateral_m;
  const bool sparse_v2 =
      cfg_->layer3.is_interfaces_v2_active() &&
      cfg_->layer3.coupling_mode ==
          interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  const size_t n_s = registry_.size();
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    region_f_ecoli_[idx] = p.f_ecoli_post_purge;
    if (sparse_v2) {
      const Int old_active = std::clamp(active_patch_counts_[idx], 1, n_patches_);
      const auto sc = interfaces_v2::compute_focal_exit_scaling(
          region_f_ecoli_[idx], regions_cfg_[idx].mucosal_area_m2,
          patch_area_m2, n_patches_);
      exit_scale_[idx] = sc.exit_scale;
      active_patch_counts_[idx] = sc.n_active_patches;
      const Int new_active = std::clamp(active_patch_counts_[idx], 1, n_patches_);
      for (Int k = new_active; k < old_active; ++k) {
        const size_t base = static_cast<size_t>(k) * n_s;
        for (size_t g = 0; g < n_s; ++g) {
          const Real p_rem = patches_[idx][base + g];
          ledger_.purged += p_rem;
          ledger_.add_net(-p_rem);
          patches_[idx][base + g] = 0.0;
        }
      }
    }
  }
}

ColicinEcologyEngine::RegionStepOutput
ColicinEcologyEngine::compute_region_step(
    Int r, Real dt, Real hapc_boost, Real purge_overlap,
    const std::array<std::array<Real, kColicinReceptorCount>, kRegionCount>&
        prev_lumen_toxin) {
  const auto idx = static_cast<size_t>(r);
  const Layer3Config& c = cfg_->layer3;
  const size_t n_s = registry_.size();
  const auto u_step = static_cast<uint64_t>(step_count_);
  const auto u_r = static_cast<uint64_t>(r);

  // Per-(seed, region, step) deterministic RNGs for exact G3 invariance.
  RNG ou_rng(ecology_mix_seed(base_seed_, kSaltOuRegion, u_step, u_r));
  RNG rng_r(ecology_mix_seed(base_seed_, kSaltDemoRegion, u_step, u_r));
  RNG sos_muc_rng(ecology_mix_seed(base_seed_, kSaltSosMucosal, u_step, u_r));
  RNG sos_lum_rng(ecology_mix_seed(base_seed_, kSaltSosLuminal, u_step, u_r));
  RNG tox_muc_rng(ecology_mix_seed(base_seed_, kSaltToxMucosal, u_step, u_r));
  RNG tox_lum_rng(ecology_mix_seed(base_seed_, kSaltToxLuminal, u_step, u_r));

  // (B) Per-region OU environmental update (C1-01)
  if (c.eco_env_stoch_enabled) {
    const Real tau_s = std::max<Real>(c.eco_env_tau_days, 1.0e-6) * 86400.0;
    const Real phi = std::exp(-dt / tau_s);
    const Real sd_scale = std::sqrt(std::max<Real>(1.0 - phi * phi, 0.0));
    env_shared_[idx] = std::clamp(
        phi * env_shared_[idx] +
            c.eco_env_sigma_shared * sd_scale * ou_rng.gaussian(0.0, 1.0),
        -0.9, 0.9);
    if (c.eco_env_sigma_guild > 0.0) {
      for (int g = 0; g < kEcologyGuildCount; ++g) {
        env_guild_[idx][static_cast<size_t>(g)] = std::clamp(
            phi * env_guild_[idx][static_cast<size_t>(g)] +
                c.eco_env_sigma_guild * sd_scale * ou_rng.gaussian(0.0, 1.0),
            -1.6, 1.6);
      }
    } else {
      env_guild_[idx].fill(0.0);
    }
  }

  const Real k_wash_base = (1.0 / transit_s_[idx]) *
                           std::exp(-0.18 * env_shared_[idx]) *
                           (1.0 + 0.35 * (hapc_boost - 1.0));
  const Real purge_wash_mult =
      1.0 + purge_overlap * (std::max<Real>(1.0, c.purge.lumen_wash_mult) - 1.0);
  const Real purge_shear_mult =
      (purge_overlap > 0.0 &&
       c.purge.protocol ==
           interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush)
          ? (1.0 + purge_overlap *
                       (std::max<Real>(1.0, c.purge.mucosa_shear_mult) - 1.0))
          : 1.0;

  const Real sos_basal_eff =
      cfg_->fixes.bacteriocin.sos_basal_rate * c.sos_basal_vivo_scale;
  const Real sos_prob_div =
      (c.sos_lysis_prob_div != 0.01) ? c.sos_lysis_prob_div
                                     : cfg_->fixes.bacteriocin.sos_lysis_prob;
  const Real h_prophage = std::max<Real>(0.0, c.prophage_inducible_hazard_per_s);
  const Real toxin_decay =
      c.toxin_protease_decay_s + cfg_->fixes.bacteriocin.exogenous_decay_rate;

  RegionStepOutput out;
  out.patches_flat = patches_[idx];
  out.lumen_res.assign(n_s, 0.0);
  out.out_plan.assign(n_s, 0.0);
  out.d_strain_tox.assign(n_s, 0.0);
  out.d_strain_sos.assign(n_s, 0.0);
  out.d_strain_prophage.assign(n_s, 0.0);

  // Precompute strain-level patch growth rates (scalar ladder or 3-stratum cache).
  std::vector<Real> mu_patch_s(n_s, 0.0);
  std::array<std::vector<Real>, kPatchStratumCount> mu_patch_st_s;
  if (patch_table_v2_coupled_) {
    for (size_t st = 0; st < kPatchStratumCount; ++st) {
      mu_patch_st_s[st].assign(n_s, 0.0);
    }
    for (size_t g = 0; g < n_s; ++g) {
      const auto gid = static_cast<size_t>(guild_ids_[g]);
      const Real env_cost =
          mucosal_acid_fac_[idx] *
          std::exp(registry_.at(g).regional_mu_bias[idx] +
                   0.25 * env_shared_[idx] + 0.22 * env_guild_[idx][gid]) *
          cost_mult_[g];
      for (size_t st = 0; st < kPatchStratumCount; ++st) {
        mu_patch_st_s[st][g] = stratum_cache_[idx][st].mu_gross_per_s * env_cost;
      }
    }
  } else {
    for (size_t g = 0; g < n_s; ++g) {
      const auto gid = static_cast<size_t>(guild_ids_[g]);
      mu_patch_s[g] =
          patch_mu_[idx] * mucosal_acid_fac_[idx] *
          std::exp(registry_.at(g).regional_mu_bias[idx] +
                   0.25 * env_shared_[idx] + 0.22 * env_guild_[idx][gid]) *
          cost_mult_[g];
    }
  }

  // (C1) Mucosal patches (active subset [0, active_p)): births -> decoupled
  // prophage -> SOS + colicin -> shed.
  const Int active_p = std::clamp(active_patch_counts_[idx], 1, n_patches_);
  std::vector<Real> p_cur(out.patches_flat.size(), 0.0);
  std::vector<Real> eff_mu_p(out.patches_flat.size(), 0.0);
  for (Int p = 0; p < active_p; ++p) {
    const auto up = static_cast<size_t>(p);
    const size_t base = up * n_s;
    Real p_tot = 0.0;
    for (size_t g = 0; g < n_s; ++g) p_tot += out.patches_flat[base + g];
    const size_t st = patch_table_v2_coupled_ ? patch_stratum_[up] : 0;
    const Real K_p =
        patch_table_v2_coupled_ ? stratum_cache_[idx][st].K_cells : patch_K_[idx];
    const Real crowd = std::max<Real>(0.0, 1.0 - p_tot / K_p);
    for (size_t g = 0; g < n_s; ++g) {
      const Real cur = out.patches_flat[base + g];
      const Real mu_base =
          patch_table_v2_coupled_ ? mu_patch_st_s[st][g] : mu_patch_s[g];
      const Real mu_pg = crowd * mu_base;
      eff_mu_p[base + g] = mu_pg;
      const Real mean_b =
          cur * std::max<Real>(std::expm1(mu_pg * dt), 0.0);
      const Real births = draw_poisson_real(rng_r, mean_b);
      out.d_m_births += births;
      p_cur[base + g] = cur + births;
    }
  }

  // C1.1: Strictly decoupled prophage induction (ADV-044).
  // Fires on EVERY strain with is_lysogen == true regardless of sos_enabled or
  // colicin_enabled; uses isolated per-(compartment, region, strain_id) PRNG;
  // routes ZERO deaths to colicin burst release.
  if (h_prophage > 0.0) {
    const Real p_pro = 1.0 - std::exp(-h_prophage * dt);
    if (p_pro > 1.0e-12) {
      for (size_t g = 0; g < n_s; ++g) {
        if (is_lysogen_[g] == 0) continue;
        const auto sid = static_cast<uint64_t>(registry_.at(g).strain_id);
        RNG prng(ecology_mix_seed(base_seed_, kSaltProphageMuc, u_step,
                                  (u_r << 32) | sid));
        for (Int p = 0; p < active_p; ++p) {
          const size_t off = static_cast<size_t>(p) * n_s + g;
          if (p_cur[off] > 0.5) {
            const Real d =
                draw_stochastic_removal(prng, p_cur[off], p_pro, 1.0e18);
            p_cur[off] -= d;
            out.d_m_prophage += d;
            out.d_strain_prophage[g] += d;
          }
        }
      }
    }
  }

  // C1.2: Colicin producer SOS lysis + mucosal competitive colicin killing.
  std::array<Real, kColicinReceptorCount> patch_lysed_k{0.0, 0.0, 0.0, 0.0};
  if (c.colicin_enabled) {
    std::vector<Real> sos_d_p(p_cur.size(), 0.0);
    for (Int p = 0; p < active_p; ++p) {
      const size_t base = static_cast<size_t>(p) * n_s;
      for (size_t g = 0; g < n_s; ++g) {
        if (sos_enabled_[g] == 0 || p_cur[base + g] <= 0.5) continue;
        const Real h_sos =
            sos_basal_eff +
            0.5 * sos_prob_div * std::max<Real>(eff_mu_p[base + g], 0.0);
        const Real p_sos = 1.0 - std::exp(-h_sos * dt);
        if (p_sos > 1.0e-12) {
          const Real d =
              draw_stochastic_removal(sos_muc_rng, p_cur[base + g], p_sos, 1.0e18);
          sos_d_p[base + g] = d;
          p_cur[base + g] -= d;
          out.d_m_sos += d;
          out.d_strain_sos[g] += d;
        }
      }
    }

    const Real shear_ratio = k_wash_base / kHumanRefWashPerS;
    const Real clearance_atten =
        1.0 / (1.0 + 0.85 * std::max<Real>(shear_ratio - 1.0, 0.0));
    std::vector<Real> tot_khaz_p(p_cur.size(), 0.0);
    for (int k = 0; k < kColicinReceptorCount; ++k) {
      bool has_prod = false;
      for (size_t g = 0; g < n_s; ++g) {
        if (prod_rec_[g] == k) {
          has_prod = true;
          break;
        }
      }
      if (!has_prod) continue;
      for (Int p = 0; p < active_p; ++p) {
        const size_t base = static_cast<size_t>(p) * n_s;
        Real prod_cells = 0.0;
        for (size_t g = 0; g < n_s; ++g) {
          if (prod_rec_[g] == k) {
            patch_lysed_k[static_cast<size_t>(k)] += sos_d_p[base + g];
            prod_cells += p_cur[base + g];
          }
        }
        const size_t st =
            patch_table_v2_coupled_ ? patch_stratum_[static_cast<size_t>(p)] : 0;
        const Real K_p = patch_table_v2_coupled_
                             ? stratum_cache_[idx][st].K_cells
                             : patch_K_[idx];
        const Real t_unit_p = patch_table_v2_coupled_
                                  ? stratum_cache_[idx][st].t_unit_patch_mol_m3
                                  : c.t_unit_patch_mol_m3;
        const Real prod_occ = prod_cells / std::max<Real>(K_p, 1.0);
        const Real t_loc = prev_lumen_toxin[idx][static_cast<size_t>(k)] +
                           t_unit_p * prod_occ * clearance_atten;
        if (t_loc > 0.0) {
          const auto uk = static_cast<size_t>(k);
          for (size_t g = 0; g < n_s; ++g) {
            const Real occ = t_loc / (app_kd_[idx][uk][g] + t_loc);
            tot_khaz_p[base + g] += kill_rates_[uk] * c.spatial_hetero_overlap *
                                    occ * imm_mask_[uk][g] * dt;
          }
        }
      }
      out.d_rel_m += patch_lysed_k[static_cast<size_t>(k)];
    }

    for (size_t i = 0; i < p_cur.size(); ++i) {
      if (p_cur[i] <= 0.5 || tot_khaz_p[i] <= 0.0) continue;
      const Real p_kill = 1.0 - std::exp(-tot_khaz_p[i]);
      if (p_kill > 1.0e-12) {
        const Real d =
            draw_stochastic_removal(tox_muc_rng, p_cur[i], p_kill, 1.0e18);
        p_cur[i] -= d;
        out.d_m_tox += d;
        out.d_strain_tox[i % n_s] += d;
      }
    }
  }

  // C1.3: Mucosal shedding to lumen (with optional CoordinatedMucosalFlush shear).
  // Branch C additive shedding law: preserve Layer-3 mucosal turnover shedding
  // and add Layer-1 single-cell passive shedding (0.0 in locked v2 table).
  const Real k_shed_turnover = (c.eco_patch_shed_base_per_h / 3600.0) *
                               shed_mult_r_[idx] * hapc_boost * purge_shear_mult;
  const Real p_shed_legacy = 1.0 - std::exp(-k_shed_turnover * dt);
  std::array<Real, kPatchStratumCount> p_shed_st{};
  if (patch_table_v2_coupled_) {
    for (size_t st = 0; st < kPatchStratumCount; ++st) {
      const Real k_shed_st =
          k_shed_turnover + stratum_cache_[idx][st].shed_passive_per_s;
      p_shed_st[st] = 1.0 - std::exp(-k_shed_st * dt);
    }
  }
  std::vector<Real> shed_s(n_s, 0.0);
  for (Int p = 0; p < active_p; ++p) {
    const auto up = static_cast<size_t>(p);
    const size_t base = up * n_s;
    const Real p_shed =
        patch_table_v2_coupled_ ? p_shed_st[patch_stratum_[up]] : p_shed_legacy;
    for (size_t g = 0; g < n_s; ++g) {
      if (p_cur[base + g] <= 0.5) continue;
      const Real d =
          draw_stochastic_removal(rng_r, p_cur[base + g], p_shed, 1.0e18);
      p_cur[base + g] -= d;
      shed_s[g] += d;
      out.d_shed_cells += d;
    }
  }
  std::vector<Real> mucosal_to_lumen(n_s, 0.0);
  for (size_t g = 0; g < n_s; ++g) {
    if (exit_scale_[idx] != 1.0) {
      out.d_m_upscale += shed_s[g] * (exit_scale_[idx] - 1.0);
    }
    mucosal_to_lumen[g] = shed_s[g] * exit_scale_[idx];
  }

  // (C2) Stochastic Lumen with guild partitioning (C1-01)
  const std::vector<Real>& l_pre = lumen_[idx];
  Real l_tot = 0.0;
  std::array<Real, kEcologyGuildCount> l_guild{0.0, 0.0, 0.0, 0.0};
  for (size_t g = 0; g < n_s; ++g) {
    l_tot += l_pre[g];
    l_guild[static_cast<size_t>(guild_ids_[g])] += l_pre[g];
  }

  const Real alpha = std::clamp(c.guild_partition_alpha, 0.0, 1.0);
  const Real k_eff_shared =
      std::max<Real>(lumen_K_[idx] * std::exp(0.45 * env_shared_[idx]), 1.0);
  std::array<Real, kEcologyGuildCount> k_eff_guild{};
  for (int q = 0; q < kEcologyGuildCount; ++q) {
    const auto uq = static_cast<size_t>(q);
    k_eff_guild[uq] =
        std::max<Real>(guild_K_[idx][uq] * std::exp(env_guild_[idx][uq]), 1.0);
  }

  const Real mu_max_r = std::max<Real>(mu_base_l_[idx], 3.2 * k_wash_base);
  std::vector<Real> mu_l(n_s, 0.0);
  std::vector<Real> starve_l(n_s, 0.0);
  std::vector<Real> l_cur(n_s, 0.0);
  Real mu_weighted = 0.0;
  Real grown_sum = 0.0;
  for (size_t g = 0; g < n_s; ++g) {
    const auto gid = static_cast<size_t>(guild_ids_[g]);
    const Real g_crowd = l_guild[gid] / k_eff_guild[gid];
    const Real crowd_eff =
        (1.0 - alpha) * (l_tot / k_eff_shared) + alpha * g_crowd;
    mu_l[g] = mu_max_r *
              std::exp(registry_.at(g).regional_mu_bias[idx] +
                       0.14 * env_guild_[idx][gid]) *
              cost_mult_[g] * std::max<Real>(0.0, 1.0 - 0.68 * crowd_eff);
    starve_l[g] = std::max<Real>(0.0, 0.25 * mu_max_r * (0.68 * crowd_eff - 1.0));
    const Real mean_b = l_pre[g] * std::max<Real>(std::expm1(mu_l[g] * dt), 0.0);
    const auto sid_lb = static_cast<uint64_t>(registry_.at(g).strain_id);
    RNG lb_rng(ecology_mix_seed(base_seed_, kSaltLumenBirths, u_step,
                                (u_r << 32) | sid_lb));
    const Real births = draw_poisson_real(lb_rng, mean_b);
    out.d_l_births += births;
    l_cur[g] = l_pre[g] + births;
    mu_weighted += mu_l[g] * l_cur[g];
    grown_sum += l_cur[g];
  }
  out.mean_mu = (grown_sum > 0.0) ? (mu_weighted / grown_sum) : 0.0;

  // C2.1: Decoupled luminal prophage induction (ADV-044).
  if (h_prophage > 0.0) {
    const Real p_pro = 1.0 - std::exp(-h_prophage * dt);
    if (p_pro > 1.0e-12) {
      for (size_t g = 0; g < n_s; ++g) {
        if (is_lysogen_[g] == 0 || l_cur[g] <= 0.0) continue;
        const auto sid = static_cast<uint64_t>(registry_.at(g).strain_id);
        RNG prng(ecology_mix_seed(base_seed_, kSaltProphageLum, u_step,
                                  (u_r << 32) | sid));
        const Real d = draw_stochastic_removal(prng, l_cur[g], p_pro,
                                               c.eco_discrete_threshold);
        l_cur[g] -= d;
        out.d_l_prophage += d;
        out.d_strain_prophage[g] += d;
      }
    }
  }

  // C2.2: Luminal producer SOS lysis + toxin advection + protease decay + killing.
  if (c.colicin_enabled) {
    std::vector<Real> lum_sos_d(n_s, 0.0);
    for (size_t g = 0; g < n_s; ++g) {
      if (sos_enabled_[g] == 0 || l_cur[g] <= 0.0) continue;
      const Real h_sos =
          sos_basal_eff + 0.5 * sos_prob_div * std::max<Real>(mu_l[g], 0.0);
      const Real p_sos = 1.0 - std::exp(-h_sos * dt);
      const Real d = draw_stochastic_removal(sos_lum_rng, l_cur[g], p_sos,
                                             c.eco_discrete_threshold);
      lum_sos_d[g] = d;
      l_cur[g] -= d;
      out.d_l_sos += d;
      out.d_strain_sos[g] += d;
    }

    const Real k_wash_eff = k_wash_base * purge_wash_mult;
    const Real lum_wash_atten =
        1.0 / (1.0 + 1.10 * std::max<Real>(k_wash_eff / kHumanRefWashPerS - 1.0,
                                           0.0));
    const Real lumen_dens_ml =
        l_tot / std::max<Real>(vol_L_[idx] * 1000.0, 1.0e-6);
    const Real dens_fac =
        hill_density_factor(lumen_dens_ml, kColicinHillRhoHalfPerMl);

    std::vector<Real> tot_khaz_l(n_s, 0.0);
    for (int k = 0; k < kColicinReceptorCount; ++k) {
      const auto uk = static_cast<size_t>(k);
      Real lysed_l = 0.0;
      Real prod_cells_l = 0.0;
      bool has_prod = false;
      for (size_t g = 0; g < n_s; ++g) {
        if (prod_rec_[g] == k) {
          has_prod = true;
          lysed_l += lum_sos_d[g];
          prod_cells_l += l_cur[g];
        }
      }
      out.d_rel_l += lysed_l;
      const Real lysed_m = patch_lysed_k[uk] * exit_scale_[idx] * 0.25;
      const Real prod_rate = kBurstMolPerLysedCell * (lysed_l + lysed_m) /
                             std::max<Real>(dt * vol_m3_[idx], 1.0e-18);
      Real up_in = 0.0;
      if (r > 0) {
        const auto up = static_cast<size_t>(r - 1);
        up_in = (vol_m3_[up] / transit_s_[up]) / vol_m3_[idx] *
                prev_lumen_toxin[up][uk];
      }
      const Real k_tot = std::max<Real>(k_wash_eff + toxin_decay, 1.0e-12);
      const Real e_t = std::exp(-k_tot * dt);
      const Real new_tox = prev_lumen_toxin[idx][uk] * e_t +
                           ((prod_rate + up_in) / k_tot) * (1.0 - e_t);
      out.new_lumen_toxin[uk] = new_tox;

      if (has_prod || new_tox > 0.0) {
        const Real prod_f =
            has_prod ? (prod_cells_l / std::max<Real>(l_tot, 1.0)) : 0.0;
        const Real t_unit_lum = patch_table_v2_coupled_
                                    ? region_lumen_t_unit_[idx]
                                    : c.t_unit_patch_mol_m3;
        const Real t_eff =
            new_tox +
            0.55 * t_unit_lum * prod_f * dens_fac * lum_wash_atten;
        for (size_t g = 0; g < n_s; ++g) {
          const Real occ = t_eff / (app_kd_[idx][uk][g] + t_eff);
          tot_khaz_l[g] += kill_rates_[uk] * occ * imm_mask_[uk][g] * dt;
        }
      }
    }

    for (size_t g = 0; g < n_s; ++g) {
      if (l_cur[g] <= 0.0 || tot_khaz_l[g] <= 0.0) continue;
      const Real p_kill = 1.0 - std::exp(-tot_khaz_l[g]);
      const Real d = draw_stochastic_removal(tox_lum_rng, l_cur[g], p_kill,
                                             c.eco_discrete_threshold);
      l_cur[g] -= d;
      out.d_l_tox += d;
      out.d_strain_tox[g] += d;
    }
  } else {
    // Decay residual toxin even if colicin is toggled off.
    const Real k_tot = std::max<Real>(k_wash_base * purge_wash_mult + toxin_decay,
                                      1.0e-12);
    const Real e_t = std::exp(-k_tot * dt);
    for (int k = 0; k < kColicinReceptorCount; ++k) {
      const auto uk = static_cast<size_t>(k);
      out.new_lumen_toxin[uk] = prev_lumen_toxin[idx][uk] * e_t;
    }
  }

  // Starvation removal
  for (size_t g = 0; g < n_s; ++g) {
    if (starve_l[g] <= 0.0 || l_cur[g] <= 0.0) continue;
    const Real d = draw_stochastic_removal(
        rng_r, l_cur[g], 1.0 - std::exp(-starve_l[g] * dt),
        c.eco_discrete_threshold);
    l_cur[g] -= d;
    out.d_l_starve += d;
  }

  // C1-05: Windowed purge excess luminal flush conserved directly in ledger_.purged.
  if (purge_overlap > 0.0 && purge_wash_mult > 1.0) {
    const Real k_purge_excess = k_wash_base * (purge_wash_mult - 1.0);
    const Real p_purge = 1.0 - std::exp(-k_purge_excess * dt);
    for (size_t g = 0; g < n_s; ++g) {
      if (l_cur[g] <= 0.0) continue;
      const Real d = draw_stochastic_removal(rng_r, l_cur[g], p_purge,
                                             c.eco_discrete_threshold);
      l_cur[g] -= d;
      out.d_purged += d;
    }
  }

  // Normal transit outflow
  const Real p_out = 1.0 - std::exp(-k_wash_base * dt);
  for (size_t g = 0; g < n_s; ++g) {
    const Real d = draw_stochastic_removal(rng_r, l_cur[g], p_out,
                                           c.eco_discrete_threshold);
    out.out_plan[g] = d;
    l_cur[g] -= d;
  }

  // C2.3: Mucosal reattachment (strictly across active patches [0, active_p))
  std::vector<Real> recept(static_cast<size_t>(active_p), 0.0);
  Real tot_recept = 0.0;
  for (Int p = 0; p < active_p; ++p) {
    const auto up = static_cast<size_t>(p);
    const size_t base = up * n_s;
    Real p_tot = 0.0;
    for (size_t g = 0; g < n_s; ++g) p_tot += p_cur[base + g];
    const Real K_p = patch_table_v2_coupled_
                         ? stratum_cache_[idx][patch_stratum_[up]].K_cells
                         : patch_K_[idx];
    if (p_tot < K_p) {
      const Real occ = std::clamp(p_tot / K_p, 0.0, 1.0);
      const Real r_val =
          std::max<Real>(0.0, 1.0 - c.eco_patch_priority_strength * occ);
      recept[up] = r_val;
      tot_recept += r_val;
    }
  }
  if (tot_recept > 0.0) {
    const Real mean_recept = tot_recept / static_cast<Real>(active_p);
    for (size_t g = 0; g < n_s; ++g) {
      if (l_cur[g] < 1.0) continue;
      const Real rate_att = c.eco_patch_reattach_p0 * reattach_acc_f_[idx] *
                            registry_.at(g).regional_attach_bias[idx] *
                            mean_recept;
      const Real p_att = std::clamp(1.0 - std::exp(-rate_att * dt), 0.0, 0.1);
      const Real mean_att = l_cur[g] * p_att;
      const Real ka_real =
          std::min(draw_poisson_real(rng_r, mean_att), std::floor(l_cur[g]));
      const auto ka = static_cast<int64_t>(ka_real);
      if (ka <= 0) continue;
      // Distribute attaching cells across receptive patches.
      for (int64_t a = 0; a < ka; ++a) {
        const size_t p_dest = draw_categorical(rng_r, recept);
        p_cur[p_dest * n_s + g] += 1.0;
      }
      l_cur[g] -= static_cast<Real>(ka);
    }
  }

  for (size_t g = 0; g < n_s; ++g) {
    l_cur[g] += mucosal_to_lumen[g];
  }

  // Low-count stochastic integer rounding (0 < count < 1)
  for (size_t g = 0; g < n_s; ++g) {
    if (l_cur[g] > 0.0 && l_cur[g] < 1.0) {
      const Real val = l_cur[g];
      const Real rounded = rng_r.bernoulli(val) ? 1.0 : 0.0;
      const Real diff = rounded - val;
      if (diff > 0.0) {
        out.d_l_births += diff;
      } else {
        out.d_l_extinct += -diff;
      }
      l_cur[g] = rounded;
    }
  }

  out.patches_flat = std::move(p_cur);
  out.lumen_res = std::move(l_cur);
  return out;
}

void ColicinEcologyEngine::step(Real dt,
                                const std::vector<Int>& region_eval_order) {
  if (cfg_ == nullptr || dt <= 0.0) return;

  const Real purge_overlap = purge_overlap_fraction(dt);
  update_purge_f_ecoli_if_needed();

  // (A) Global HAPC + open genotype axis (seeded by step_count_)
  RNG grng(ecology_mix_seed(base_seed_, kSaltGlobalStep,
                            static_cast<uint64_t>(step_count_)));
  const Real p_hapc =
      1.0 - std::exp(-cfg_->layer3.hapc_rate_per_day * dt / 86400.0);
  const Real hapc_boost = grng.bernoulli(p_hapc) ? 2.2 : 1.0;
  apply_open_genotype_events(dt, grng);

  // Snapshot pre-step luminal toxin for exact G3 permutation invariance.
  const auto prev_lumen_toxin = lumen_toxin_;
  std::array<RegionStepOutput, kRegionCount> region_out;

  for (const Int r : region_eval_order) {
    region_out[static_cast<size_t>(r)] =
        compute_region_step(r, dt, hapc_boost, purge_overlap, prev_lumen_toxin);
  }

  // Commit in canonical r = 0, 1, 2 order for bit-exact G3 invariance.
  const size_t n_s = registry_.size();
  const Real inv_dt = 1.0 / dt;
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    patches_[idx] = std::move(region_out[idx].patches_flat);
    lumen_[idx] = std::move(region_out[idx].lumen_res);
    lumen_toxin_[idx] = region_out[idx].new_lumen_toxin;
    last_shed_rate_[idx] = region_out[idx].d_shed_cells * inv_dt;
    last_colicin_kill_rate_[idx] =
        (region_out[idx].d_m_tox + region_out[idx].d_l_tox) * inv_dt;
    last_sos_lysis_rate_[idx] =
        (region_out[idx].d_m_sos + region_out[idx].d_l_sos) * inv_dt;
    last_mean_mu_[idx] = region_out[idx].mean_mu;
  }

  // Inter-region luminal advection (r = 0 -> 1 -> 2 -> stool)
  last_step_stool_by_strain_.clear();
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const Real surv_f = out_surv_[idx];
    for (size_t g = 0; g < n_s; ++g) {
      const Real out_g = region_out[idx].out_plan[g];
      const Real surv_g = out_g * surv_f;
      const Real lost_g = out_g - surv_g;
      ledger_.luminal_transfer_deaths += lost_g;
      ledger_.add_net(-lost_g);
      if (r + 1 < kRegionCount) {
        lumen_[static_cast<size_t>(r + 1)][g] += surv_g;
      } else {
        ledger_.stool_exports += surv_g;
        ledger_.add_net(-surv_g);
        if (surv_g > 0.0) {
          last_step_stool_by_strain_.emplace_back(registry_.at(g).strain_id,
                                                  surv_g);
        }
      }
    }
  }

  // Canonical-order ledger and per-strain death telemetry accumulation
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const auto& ro = region_out[idx];
    region_mucosal_births_[idx] += ro.d_m_births;
    for (size_t g = 0; g < n_s; ++g) {
      const Int sid = registry_.at(g).strain_id;
      if (ro.d_strain_tox[g] > 0.0) {
        strain_toxin_deaths_[idx][sid] += ro.d_strain_tox[g];
      }
      if (ro.d_strain_sos[g] > 0.0) {
        strain_sos_deaths_[idx][sid] += ro.d_strain_sos[g];
      }
      if (ro.d_strain_prophage[g] > 0.0) {
        strain_prophage_deaths_[idx][sid] += ro.d_strain_prophage[g];
      }
    }
    ledger_.mucosal_births += ro.d_m_births;
    ledger_.luminal_births += ro.d_l_births;
    ledger_.mucosal_exit_upscale += ro.d_m_upscale;
    ledger_.mucosal_sos_deaths += ro.d_m_sos;
    ledger_.mucosal_prophage_deaths += ro.d_m_prophage;
    ledger_.mucosal_toxin_deaths += ro.d_m_tox;
    ledger_.luminal_sos_deaths += ro.d_l_sos;
    ledger_.luminal_prophage_deaths += ro.d_l_prophage;
    ledger_.luminal_toxin_deaths += ro.d_l_tox;
    ledger_.luminal_transfer_deaths += ro.d_l_starve;
    ledger_.luminal_extinction_deaths += ro.d_l_extinct;
    ledger_.purged += ro.d_purged;
    ledger_.add_net(ro.d_m_births);
    ledger_.add_net(ro.d_l_births);
    ledger_.add_net(ro.d_m_upscale);
    ledger_.add_net(-ro.d_m_sos);
    ledger_.add_net(-ro.d_m_prophage);
    ledger_.add_net(-ro.d_m_tox);
    ledger_.add_net(-ro.d_l_sos);
    ledger_.add_net(-ro.d_l_prophage);
    ledger_.add_net(-ro.d_l_tox);
    ledger_.add_net(-ro.d_l_starve);
    ledger_.add_net(-ro.d_l_extinct);
    ledger_.add_net(-ro.d_purged);
    ledger_.colicin_release_lyses_mucosal += ro.d_rel_m;
    ledger_.colicin_release_lyses_luminal += ro.d_rel_l;
  }

  time_s_ += dt;
  ++step_count_;
  update_purge_f_ecoli_if_needed();

  if (step_count_ % 8 == 0) {
    prune_extinct();
  }
}

Real ColicinEcologyEngine::apply_legacy_purge(Real fraction) {
  const Real f = std::clamp(fraction, 0.0, 1.0);
  Real removed = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    for (Real& count : lumen_[static_cast<size_t>(r)]) {
      const Real d = count * f;
      count -= d;
      removed += d;
    }
  }
  ledger_.purged += removed;
  ledger_.add_net(-removed);
  return removed;
}

const StrainSpecV2* ColicinEcologyEngine::find_strain(
    Int strain_id) const noexcept {
  for (const StrainSpecV2& s : registry_.strains()) {
    if (s.strain_id == strain_id) {
      return &s;
    }
  }
  return nullptr;
}

void ColicinEcologyEngine::inject_coprophagy_cells(
    const StrainSpecV2& donor_spec, Real count) {
  if (count <= 0.0 || !std::isfinite(count)) return;
  const auto& strains = registry_.strains();
  for (size_t g = 0; g < strains.size(); ++g) {
    const StrainSpecV2& s = strains[g];
    const bool match_seed = (donor_spec.origin == StrainOrigin::Seed &&
                             s.origin == StrainOrigin::Seed &&
                             s.strain_id == donor_spec.strain_id);
    const bool match_dyn = (donor_spec.origin != StrainOrigin::Seed &&
                            s.origin == donor_spec.origin &&
                            s.name == donor_spec.name &&
                            s.phenotype == donor_spec.phenotype &&
                            s.target_receptor == donor_spec.target_receptor &&
                            s.guild_id == donor_spec.guild_id);
    if (match_seed || match_dyn) {
      lumen_[0][g] += count;
      ledger_.coprophagy_ingested_cells += count;
      ledger_.add_net(count);
      return;
    }
  }
  StrainSpecV2 arrived = donor_spec;
  if (arrived.origin != StrainOrigin::Seed) {
    arrived.strain_id = registry_.allocate_strain_id();
    arrived.arrival_day = time_s_ / 86400.0;
  }
  append_strain_storage(std::move(arrived), count);
  ledger_.coprophagy_ingested_cells += count;
  ledger_.add_net(count);
}

void ColicinEcologyEngine::record_coprophagy_export(Real count) noexcept {
  if (count > 0.0 && std::isfinite(count)) {
    ledger_.coprophagy_exported_cells += count;
  }
}

Real ColicinEcologyEngine::purge_strain(Int strain_id) {
  const auto& strains = registry_.strains();
  const size_t n_s = strains.size();
  size_t target_g = n_s;
  for (size_t g = 0; g < n_s; ++g) {
    if (strains[g].strain_id == strain_id) {
      target_g = g;
      break;
    }
  }
  if (target_g == n_s) return 0.0;

  Real removed = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    auto& flat = patches_[idx];
    for (Int p = 0; p < n_patches_; ++p) {
      Real& m = flat[static_cast<size_t>(p) * n_s + target_g];
      removed += m;
      m = 0.0;
    }
    Real& l = lumen_[idx][target_g];
    removed += l;
    l = 0.0;
  }
  ledger_.purged += removed;
  ledger_.add_net(-removed);
  return removed;
}

void ColicinEcologyEngine::immigrate_strain(const StrainSpecV2& spec,
                                            Real count) {
  if (count <= 0.0 || !std::isfinite(count)) return;
  const auto& strains = registry_.strains();
  for (size_t g = 0; g < strains.size(); ++g) {
    if (strains[g].strain_id == spec.strain_id) {
      lumen_[0][g] += count;
      ledger_.luminal_immigrations += count;
      ledger_.add_net(count);
      return;
    }
  }
  StrainSpecV2 arrived = spec;
  append_strain_storage(std::move(arrived), count);
  ledger_.luminal_immigrations += count;
  ledger_.add_net(count);
}

Real ColicinEcologyEngine::region_mucosal_total(Int r) const noexcept {
  Real s = 0.0;
  for (const Real v : patches_[static_cast<size_t>(r)]) s += v;
  return s;
}

Real ColicinEcologyEngine::region_luminal_total(Int r) const noexcept {
  Real s = 0.0;
  for (const Real v : lumen_[static_cast<size_t>(r)]) s += v;
  return s;
}

std::vector<Real> ColicinEcologyEngine::region_mucosal_by_strain(Int r) const {
  const size_t n_s = registry_.size();
  std::vector<Real> out(n_s, 0.0);
  const auto& flat = patches_[static_cast<size_t>(r)];
  for (Int p = 0; p < n_patches_; ++p) {
    const size_t base = static_cast<size_t>(p) * n_s;
    for (size_t g = 0; g < n_s; ++g) {
      out[g] += flat[base + g];
    }
  }
  return out;
}

std::vector<Real> ColicinEcologyEngine::region_luminal_by_strain(Int r) const {
  return lumen_[static_cast<size_t>(r)];
}

Int ColicinEcologyEngine::region_occupied_patches(Int r) const noexcept {
  const size_t n_s = registry_.size();
  const auto idx = static_cast<size_t>(r);
  const auto& flat = patches_[idx];
  const Int active_p = std::clamp(active_patch_counts_[idx], 1, n_patches_);
  Int occ = 0;
  for (Int p = 0; p < active_p; ++p) {
    const size_t base = static_cast<size_t>(p) * n_s;
    Real sum = 0.0;
    for (size_t g = 0; g < n_s; ++g) sum += flat[base + g];
    if (sum > 0.0) ++occ;
  }
  return occ;
}

Real ColicinEcologyEngine::stocks() const noexcept {
  Real s = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    s += region_mucosal_total(r) + region_luminal_total(r);
  }
  return s;
}

Real ColicinEcologyEngine::ledger_rel_err() const noexcept {
  const Real exp_s = ledger_.expected_stocks();
  return std::abs(stocks() - exp_s) / std::max<Real>(1.0, std::abs(exp_s));
}

uint64_t ColicinEcologyEngine::fingerprint() const noexcept {
  uint64_t h = 0x545241434B435632ULL;
  h = splitmix64_step(h ^ static_cast<uint64_t>(registry_.size()));
  for (const auto& s : registry_.strains()) {
    h = splitmix64_step(h ^ static_cast<uint64_t>(s.strain_id));
  }
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    h = hash_real(h, env_shared_[idx]);
    for (const Real eg : env_guild_[idx]) h = hash_real(h, eg);
    for (const Real t : lumen_toxin_[idx]) h = hash_real(h, t);
    for (const Real lc : lumen_[idx]) h = hash_real(h, lc);
    for (const Real pc : patches_[idx]) h = hash_real(h, pc);
  }
  h = hash_real(h, ledger_.initial_cells);
  h = hash_real(h, ledger_.mucosal_births);
  h = hash_real(h, ledger_.luminal_births);
  h = hash_real(h, ledger_.luminal_immigrations);
  h = hash_real(h, ledger_.stool_exports);
  h = hash_real(h, ledger_.mucosal_prophage_deaths);
  h = hash_real(h, ledger_.luminal_prophage_deaths);
  h = hash_real(h, ledger_.mucosal_sos_deaths);
  h = hash_real(h, ledger_.luminal_sos_deaths);
  h = hash_real(h, ledger_.mucosal_toxin_deaths);
  h = hash_real(h, ledger_.luminal_toxin_deaths);
  h = hash_real(h, ledger_.purged);
  if (ledger_.coprophagy_ingested_cells > 0.0 ||
      ledger_.coprophagy_exported_cells > 0.0) {
    h = hash_real(h, ledger_.coprophagy_ingested_cells);
    h = hash_real(h, ledger_.coprophagy_exported_cells);
  }
  if (patch_table_v2_coupled_) {
    h = splitmix64_step(h ^ 0x50545632434F5550ULL);
    h = splitmix64_step(h ^ patch_table_v2_mc_seed_);
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto idx = static_cast<size_t>(r);
      for (size_t st = 0; st < kPatchStratumCount; ++st) {
        const auto& sp = stratum_cache_[idx][st];
        h = hash_real(h, sp.K_cells);
        h = hash_real(h, sp.mu_gross_per_s);
        h = hash_real(h, sp.shed_passive_per_s);
        h = hash_real(h, sp.t_unit_patch_mol_m3);
        h = hash_real(h, sp.supply_mult_effective);
      }
    }
  }
  return h;
}

Real ColicinEcologyEngine::strain_toxin_deaths(Int r,
                                               Int strain_id) const noexcept {
  const auto& m = strain_toxin_deaths_[static_cast<size_t>(r)];
  const auto it = m.find(strain_id);
  return (it != m.end()) ? it->second : 0.0;
}

Real ColicinEcologyEngine::strain_sos_deaths(Int r,
                                             Int strain_id) const noexcept {
  const auto& m = strain_sos_deaths_[static_cast<size_t>(r)];
  const auto it = m.find(strain_id);
  return (it != m.end()) ? it->second : 0.0;
}

Real ColicinEcologyEngine::strain_prophage_deaths(
    Int r, Int strain_id) const noexcept {
  const auto& m = strain_prophage_deaths_[static_cast<size_t>(r)];
  const auto it = m.find(strain_id);
  return (it != m.end()) ? it->second : 0.0;
}

#ifdef GUTIBM_HDF5
namespace {

void write_strain_death_map(hid_t fid, const std::string& base,
                            const std::map<Int, Real>& m) {
  std::vector<int64_t> ids;
  std::vector<double> vals;
  ids.reserve(m.size());
  vals.reserve(m.size());
  for (const auto& [sid, cnt] : m) {
    ids.push_back(static_cast<int64_t>(sid));
    vals.push_back(cnt);
  }
  h5::write_vec(fid, (base + "_ids").c_str(), H5T_NATIVE_INT64, ids);
  h5::write_vec(fid, (base + "_vals").c_str(), H5T_NATIVE_DOUBLE, vals);
}

std::map<Int, Real> read_strain_death_map(hid_t fid, const std::string& base) {
  std::map<Int, Real> out;
  const std::string id_path = base + "_ids";
  if (H5Lexists(fid, id_path.c_str(), H5P_DEFAULT) <= 0) {
    return out;
  }
  const auto ids = h5::read_vec<int64_t>(fid, id_path.c_str(), H5T_NATIVE_INT64);
  const auto vals =
      h5::read_vec<double>(fid, (base + "_vals").c_str(), H5T_NATIVE_DOUBLE);
  if (ids.size() != vals.size()) {
    throw HDF5Error("ecology checkpoint strain death map size mismatch: " + base);
  }
  for (size_t i = 0; i < ids.size(); ++i) {
    out[static_cast<Int>(ids[i])] = vals[i];
  }
  return out;
}

void write_registry_table(hid_t fid, const std::string& grp,
                          const StrainRegistry& reg) {
  h5::make_group(fid, grp);
  auto p = [&](const char* leaf) { return grp + "/" + leaf; };
  const auto& strains = reg.strains();
  const size_t n = strains.size();
  h5::write_scalar_i64(fid, p("n_strains").c_str(), static_cast<int64_t>(n));
  std::vector<int64_t> sids(n);
  std::vector<std::string> names(n);
  std::vector<int64_t> origins(n);
  std::vector<int64_t> parents(n);
  std::vector<double> arrival_days(n);
  std::vector<std::string> phylogroups(n);
  std::vector<int64_t> guild_ids(n);
  std::vector<double> mu_bias(n * kRegionCount);
  std::vector<double> attach_bias(n * kRegionCount);
  std::vector<int64_t> phenotypes(n);
  std::vector<int64_t> receptors(n);
  std::vector<int64_t> immune(n);
  std::vector<double> tox_aff(n);
  std::vector<double> plasmid_cost(n);
  std::vector<double> resistance_cost(n);
  std::vector<int64_t> sos_flag(n);
  std::vector<int64_t> lysogen_flag(n);
  for (size_t i = 0; i < n; ++i) {
    const auto& s = strains[i];
    sids[i] = static_cast<int64_t>(s.strain_id);
    names[i] = s.name;
    origins[i] = static_cast<int64_t>(s.origin);
    parents[i] = static_cast<int64_t>(s.parent_id);
    arrival_days[i] = s.arrival_day;
    phylogroups[i] = s.phylogroup;
    guild_ids[i] = static_cast<int64_t>(s.guild_id);
    for (Int r = 0; r < kRegionCount; ++r) {
      mu_bias[i * kRegionCount + static_cast<size_t>(r)] =
          s.regional_mu_bias[static_cast<size_t>(r)];
      attach_bias[i * kRegionCount + static_cast<size_t>(r)] =
          s.regional_attach_bias[static_cast<size_t>(r)];
    }
    phenotypes[i] = static_cast<int64_t>(s.phenotype);
    receptors[i] = static_cast<int64_t>(s.target_receptor);
    immune[i] = s.is_immune ? 1 : 0;
    tox_aff[i] = s.toxin_affinity;
    plasmid_cost[i] = s.plasmid_cost;
    resistance_cost[i] = s.resistance_cost;
    sos_flag[i] = s.sos_lysis_enabled ? 1 : 0;
    lysogen_flag[i] = s.is_lysogen ? 1 : 0;
  }
  h5::write_vec(fid, p("strain_id").c_str(), H5T_NATIVE_INT64, sids);
  h5::write_str_vec(fid, p("name").c_str(), names);
  h5::write_vec(fid, p("origin").c_str(), H5T_NATIVE_INT64, origins);
  h5::write_vec(fid, p("parent_id").c_str(), H5T_NATIVE_INT64, parents);
  h5::write_vec(fid, p("arrival_day").c_str(), H5T_NATIVE_DOUBLE, arrival_days);
  h5::write_str_vec(fid, p("phylogroup").c_str(), phylogroups);
  h5::write_vec(fid, p("guild_id").c_str(), H5T_NATIVE_INT64, guild_ids);
  h5::write_vec(fid, p("regional_mu_bias").c_str(), H5T_NATIVE_DOUBLE, mu_bias);
  h5::write_vec(fid, p("regional_attach_bias").c_str(), H5T_NATIVE_DOUBLE,
                attach_bias);
  h5::write_vec(fid, p("phenotype").c_str(), H5T_NATIVE_INT64, phenotypes);
  h5::write_vec(fid, p("target_receptor").c_str(), H5T_NATIVE_INT64, receptors);
  h5::write_vec(fid, p("is_immune").c_str(), H5T_NATIVE_INT64, immune);
  h5::write_vec(fid, p("toxin_affinity").c_str(), H5T_NATIVE_DOUBLE, tox_aff);
  h5::write_vec(fid, p("plasmid_cost").c_str(), H5T_NATIVE_DOUBLE,
                plasmid_cost);
  h5::write_vec(fid, p("resistance_cost").c_str(), H5T_NATIVE_DOUBLE,
                resistance_cost);
  h5::write_vec(fid, p("sos_lysis_enabled").c_str(), H5T_NATIVE_INT64,
                sos_flag);
  h5::write_vec(fid, p("is_lysogen").c_str(), H5T_NATIVE_INT64, lysogen_flag);

  std::vector<int64_t> hist_ids;
  std::vector<int64_t> hist_origins;
  std::vector<int64_t> hist_phenos;
  std::vector<std::string> hist_names;
  hist_ids.reserve(reg.all_origins().size());
  for (const auto& [sid, orig] : reg.all_origins()) {
    hist_ids.push_back(static_cast<int64_t>(sid));
    hist_origins.push_back(static_cast<int64_t>(orig));
    const auto pit = reg.all_phenotypes().find(sid);
    hist_phenos.push_back(static_cast<int64_t>(
        pit != reg.all_phenotypes().end() ? pit->second
                                          : ColicinPhenotype::Neutral));
    const auto nit = reg.all_names().find(sid);
    hist_names.push_back(nit != reg.all_names().end() ? nit->second : "");
  }
  h5::write_vec(fid, p("hist_strain_ids").c_str(), H5T_NATIVE_INT64, hist_ids);
  h5::write_vec(fid, p("hist_origins").c_str(), H5T_NATIVE_INT64, hist_origins);
  h5::write_vec(fid, p("hist_phenotypes").c_str(), H5T_NATIVE_INT64,
                hist_phenos);
  h5::write_str_vec(fid, p("hist_names").c_str(), hist_names);
}

void read_registry_table(hid_t fid, const std::string& grp, Int next_strain_id,
                         StrainRegistry& reg) {
  auto p = [&](const char* leaf) { return grp + "/" + leaf; };
  const int64_t n64 = h5::read_scalar_i64(fid, p("n_strains").c_str());
  if (n64 < 0) {
    throw HDF5Error("negative strain count in ecology checkpoint");
  }
  const auto n = static_cast<size_t>(n64);
  const auto sids =
      h5::read_vec<int64_t>(fid, p("strain_id").c_str(), H5T_NATIVE_INT64);
  const auto names = h5::read_str_vec(fid, p("name").c_str());
  const auto origins =
      h5::read_vec<int64_t>(fid, p("origin").c_str(), H5T_NATIVE_INT64);
  const auto parents =
      h5::read_vec<int64_t>(fid, p("parent_id").c_str(), H5T_NATIVE_INT64);
  const auto arrival_days =
      h5::read_vec<double>(fid, p("arrival_day").c_str(), H5T_NATIVE_DOUBLE);
  const auto phylogroups = h5::read_str_vec(fid, p("phylogroup").c_str());
  const auto guild_ids =
      h5::read_vec<int64_t>(fid, p("guild_id").c_str(), H5T_NATIVE_INT64);
  const auto mu_bias = h5::read_vec<double>(
      fid, p("regional_mu_bias").c_str(), H5T_NATIVE_DOUBLE);
  const auto attach_bias = h5::read_vec<double>(
      fid, p("regional_attach_bias").c_str(), H5T_NATIVE_DOUBLE);
  const auto phenotypes =
      h5::read_vec<int64_t>(fid, p("phenotype").c_str(), H5T_NATIVE_INT64);
  const auto receptors = h5::read_vec<int64_t>(
      fid, p("target_receptor").c_str(), H5T_NATIVE_INT64);
  const auto immune =
      h5::read_vec<int64_t>(fid, p("is_immune").c_str(), H5T_NATIVE_INT64);
  const auto tox_aff =
      h5::read_vec<double>(fid, p("toxin_affinity").c_str(), H5T_NATIVE_DOUBLE);
  const auto plasmid_cost =
      h5::read_vec<double>(fid, p("plasmid_cost").c_str(), H5T_NATIVE_DOUBLE);
  const auto resistance_cost = h5::read_vec<double>(
      fid, p("resistance_cost").c_str(), H5T_NATIVE_DOUBLE);
  const auto sos_flag = h5::read_vec<int64_t>(
      fid, p("sos_lysis_enabled").c_str(), H5T_NATIVE_INT64);
  const auto lysogen_flag =
      h5::read_vec<int64_t>(fid, p("is_lysogen").c_str(), H5T_NATIVE_INT64);

  if (sids.size() != n || names.size() != n || origins.size() != n ||
      parents.size() != n || arrival_days.size() != n ||
      phylogroups.size() != n || guild_ids.size() != n ||
      mu_bias.size() != n * kRegionCount ||
      attach_bias.size() != n * kRegionCount || phenotypes.size() != n ||
      receptors.size() != n || immune.size() != n || tox_aff.size() != n ||
      plasmid_cost.size() != n || resistance_cost.size() != n ||
      sos_flag.size() != n || lysogen_flag.size() != n) {
    throw HDF5Error("ecology checkpoint strain_registry_table size mismatch");
  }

  std::vector<StrainSpecV2> strains(n);
  for (size_t i = 0; i < n; ++i) {
    StrainSpecV2& s = strains[i];
    s.strain_id = static_cast<Int>(sids[i]);
    s.name = names[i];
    s.origin = static_cast<StrainOrigin>(origins[i]);
    s.parent_id = static_cast<Int>(parents[i]);
    s.arrival_day = arrival_days[i];
    s.phylogroup = phylogroups[i];
    s.guild_id = static_cast<Int>(guild_ids[i]);
    for (Int r = 0; r < kRegionCount; ++r) {
      s.regional_mu_bias[static_cast<size_t>(r)] =
          mu_bias[i * kRegionCount + static_cast<size_t>(r)];
      s.regional_attach_bias[static_cast<size_t>(r)] =
          attach_bias[i * kRegionCount + static_cast<size_t>(r)];
    }
    s.phenotype = static_cast<ColicinPhenotype>(phenotypes[i]);
    s.target_receptor = static_cast<ColicinReceptor>(receptors[i]);
    s.is_immune = (immune[i] != 0);
    s.toxin_affinity = tox_aff[i];
    s.plasmid_cost = plasmid_cost[i];
    s.resistance_cost = resistance_cost[i];
    s.sos_lysis_enabled = (sos_flag[i] != 0);
    s.is_lysogen = (lysogen_flag[i] != 0);
  }

  std::map<Int, StrainOrigin> all_origins;
  std::map<Int, ColicinPhenotype> all_phenos;
  std::map<Int, std::string> all_names;
  if (H5Lexists(fid, p("hist_strain_ids").c_str(), H5P_DEFAULT) > 0) {
    const auto hids = h5::read_vec<int64_t>(fid, p("hist_strain_ids").c_str(),
                                            H5T_NATIVE_INT64);
    const auto horig = h5::read_vec<int64_t>(fid, p("hist_origins").c_str(),
                                             H5T_NATIVE_INT64);
    const auto hphen = h5::read_vec<int64_t>(fid, p("hist_phenotypes").c_str(),
                                             H5T_NATIVE_INT64);
    const auto hnam = h5::read_str_vec(fid, p("hist_names").c_str());
    if (hids.size() == horig.size() && hids.size() == hphen.size() &&
        hids.size() == hnam.size()) {
      for (size_t i = 0; i < hids.size(); ++i) {
        const auto sid = static_cast<Int>(hids[i]);
        all_origins[sid] = static_cast<StrainOrigin>(horig[i]);
        all_phenos[sid] = static_cast<ColicinPhenotype>(hphen[i]);
        all_names[sid] = hnam[i];
      }
    }
  }
  reg.restore(std::move(strains), std::move(all_origins), std::move(all_phenos),
              std::move(all_names), next_strain_id);
}

}  // namespace

namespace {

std::pair<std::vector<double>, std::vector<int64_t>> flatten_stratum_cache(
    const std::array<std::array<PatchStratumParamsV2, kPatchStratumCount>,
                     kRegionCount>& cache) {
  std::vector<double> flat;
  flat.reserve(kRegionCount * kPatchStratumCount * 5);
  std::vector<int64_t> measured;
  measured.reserve(kRegionCount * kPatchStratumCount);
  for (size_t idx = 0; idx < kRegionCount; ++idx) {
    for (size_t st = 0; st < kPatchStratumCount; ++st) {
      const auto& sp = cache[idx][st];
      flat.push_back(sp.K_cells);
      flat.push_back(sp.mu_gross_per_s);
      flat.push_back(sp.shed_passive_per_s);
      flat.push_back(sp.t_unit_patch_mol_m3);
      flat.push_back(sp.supply_mult_effective);
      measured.push_back(sp.t_unit_from_measured_knot ? 1 : 0);
    }
  }
  return {std::move(flat), std::move(measured)};
}

void verify_stratum_cache_close(const std::vector<double>& actual,
                                const std::vector<double>& expected) {
  if (actual.size() != expected.size()) {
    throw HDF5Error("ecology checkpoint stratum_cache_flat size mismatch");
  }
  for (size_t i = 0; i < expected.size(); ++i) {
    const Real tol = 1.0e-12 * std::max<Real>(1.0, std::abs(expected[i]));
    if (std::abs(actual[i] - expected[i]) > tol) {
      throw HDF5Error(
          "ecology checkpoint stratum_cache_flat mismatch against active "
          "PatchTableV2 configuration");
    }
  }
}

void verify_stratum_ids_equal(const std::vector<int64_t>& actual,
                              const std::vector<uint8_t>& expected) {
  if (actual.size() != expected.size()) {
    throw HDF5Error("ecology checkpoint patch_stratum_ids size mismatch");
  }
  for (size_t i = 0; i < actual.size(); ++i) {
    if (actual[i] != static_cast<int64_t>(expected[i])) {
      throw HDF5Error(
          "ecology checkpoint patch_stratum_ids mismatch against "
          "deterministic prefix-balanced schedule");
    }
  }
}

}  // namespace

void ColicinEcologyEngine::write_state(hid_t fid,
                                       const std::string& prefix) const {
  h5::make_group(fid, prefix);
  auto p = [&](const char* leaf) { return prefix + "/" + leaf; };

  h5::write_scalar_i64(fid, p("enabled").c_str(), 1);
  h5::write_scalar_f64(fid, p("time_s").c_str(), time_s_);
  h5::write_scalar_i64(fid, p("step_count").c_str(),
                       static_cast<int64_t>(step_count_));
  h5::write_scalar_f64(fid, p("host_load_scale").c_str(), host_load_scale_);
  h5::write_scalar_i64(fid, p("post_purge_f_ecoli_applied").c_str(),
                       post_purge_f_ecoli_applied_ ? 1 : 0);
  h5::write_scalar_i64(fid, p("next_strain_id").c_str(),
                       static_cast<int64_t>(registry_.next_strain_id()));

  std::vector<double> ou_shared(env_shared_.begin(), env_shared_.end());
  std::vector<double> ou_guild(kRegionCount * kEcologyGuildCount, 0.0);
  std::vector<double> lumen_tox(kRegionCount * kColicinReceptorCount, 0.0);
  std::vector<double> f_ecoli_v(region_f_ecoli_.begin(), region_f_ecoli_.end());
  std::vector<double> exit_v(exit_scale_.begin(), exit_scale_.end());
  std::vector<int64_t> active_p(kRegionCount, 0);
  std::vector<double> reg_births(region_mucosal_births_.begin(),
                                 region_mucosal_births_.end());
  std::vector<double> shed_r(last_shed_rate_.begin(), last_shed_rate_.end());
  std::vector<double> kill_r(last_colicin_kill_rate_.begin(),
                             last_colicin_kill_rate_.end());
  std::vector<double> sos_r(last_sos_lysis_rate_.begin(),
                            last_sos_lysis_rate_.end());
  std::vector<double> mu_r(last_mean_mu_.begin(), last_mean_mu_.end());

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    active_p[idx] = static_cast<int64_t>(active_patch_counts_[idx]);
    for (int g = 0; g < kEcologyGuildCount; ++g) {
      ou_guild[idx * kEcologyGuildCount + static_cast<size_t>(g)] =
          env_guild_[idx][static_cast<size_t>(g)];
    }
    for (int k = 0; k < kColicinReceptorCount; ++k) {
      lumen_tox[idx * kColicinReceptorCount + static_cast<size_t>(k)] =
          lumen_toxin_[idx][static_cast<size_t>(k)];
    }
  }
  h5::write_vec(fid, p("ou_shared").c_str(), H5T_NATIVE_DOUBLE, ou_shared);
  h5::write_vec(fid, p("ou_guild").c_str(), H5T_NATIVE_DOUBLE, ou_guild);
  h5::write_vec(fid, p("lumen_toxin").c_str(), H5T_NATIVE_DOUBLE, lumen_tox);
  h5::write_vec(fid, p("region_f_ecoli").c_str(), H5T_NATIVE_DOUBLE, f_ecoli_v);
  h5::write_vec(fid, p("exit_scale").c_str(), H5T_NATIVE_DOUBLE, exit_v);
  h5::write_vec(fid, p("active_patch_counts").c_str(), H5T_NATIVE_INT64,
                active_p);
  h5::write_vec(fid, p("region_mucosal_births").c_str(), H5T_NATIVE_DOUBLE,
                reg_births);
  h5::write_vec(fid, p("last_shed_rate").c_str(), H5T_NATIVE_DOUBLE, shed_r);
  h5::write_vec(fid, p("last_colicin_kill_rate").c_str(), H5T_NATIVE_DOUBLE,
                kill_r);
  h5::write_vec(fid, p("last_sos_lysis_rate").c_str(), H5T_NATIVE_DOUBLE,
                sos_r);
  h5::write_vec(fid, p("last_mean_mu").c_str(), H5T_NATIVE_DOUBLE, mu_r);

  h5::write_scalar_f64(fid, p("ledger_initial_cells").c_str(),
                       ledger_.initial_cells);
  h5::write_scalar_f64(fid, p("ledger_mucosal_births").c_str(),
                       ledger_.mucosal_births);
  h5::write_scalar_f64(fid, p("ledger_luminal_births").c_str(),
                       ledger_.luminal_births);
  h5::write_scalar_f64(fid, p("ledger_mucosal_exit_upscale").c_str(),
                       ledger_.mucosal_exit_upscale);
  h5::write_scalar_f64(fid, p("ledger_luminal_immigrations").c_str(),
                       ledger_.luminal_immigrations);
  h5::write_scalar_f64(fid, p("ledger_stool_exports").c_str(),
                       ledger_.stool_exports);
  h5::write_scalar_f64(fid, p("ledger_luminal_transfer_deaths").c_str(),
                       ledger_.luminal_transfer_deaths);
  h5::write_scalar_f64(fid, p("ledger_luminal_toxin_deaths").c_str(),
                       ledger_.luminal_toxin_deaths);
  h5::write_scalar_f64(fid, p("ledger_luminal_sos_deaths").c_str(),
                       ledger_.luminal_sos_deaths);
  h5::write_scalar_f64(fid, p("ledger_luminal_prophage_deaths").c_str(),
                       ledger_.luminal_prophage_deaths);
  h5::write_scalar_f64(fid, p("ledger_luminal_extinction_deaths").c_str(),
                       ledger_.luminal_extinction_deaths);
  h5::write_scalar_f64(fid, p("ledger_mucosal_toxin_deaths").c_str(),
                       ledger_.mucosal_toxin_deaths);
  h5::write_scalar_f64(fid, p("ledger_mucosal_sos_deaths").c_str(),
                       ledger_.mucosal_sos_deaths);
  h5::write_scalar_f64(fid, p("ledger_mucosal_prophage_deaths").c_str(),
                       ledger_.mucosal_prophage_deaths);
  h5::write_scalar_f64(fid, p("ledger_mucosal_other_deaths").c_str(),
                       ledger_.mucosal_other_deaths);
  h5::write_scalar_f64(fid, p("ledger_purged").c_str(), ledger_.purged);
  h5::write_scalar_i64(fid, p("ledger_mutation_conversions").c_str(),
                       static_cast<int64_t>(ledger_.mutation_conversions));
  h5::write_scalar_f64(fid, p("ledger_colicin_release_lyses_mucosal").c_str(),
                       ledger_.colicin_release_lyses_mucosal);
  h5::write_scalar_f64(fid, p("ledger_colicin_release_lyses_luminal").c_str(),
                       ledger_.colicin_release_lyses_luminal);
  h5::write_scalar_f64(fid, p("ledger_coprophagy_ingested_cells").c_str(),
                       ledger_.coprophagy_ingested_cells);
  h5::write_scalar_f64(fid, p("ledger_coprophagy_exported_cells").c_str(),
                       ledger_.coprophagy_exported_cells);
  h5::write_scalar_i64(fid, p("ledger_net_expected_tracked").c_str(),
                       ledger_.net_expected_tracked ? 1 : 0);
  h5::write_scalar_f64(fid, p("ledger_net_expected_hi").c_str(),
                       ledger_.net_expected_hi);
  h5::write_scalar_f64(fid, p("ledger_net_expected_lo").c_str(),
                       ledger_.net_expected_lo);

  write_registry_table(fid, prefix + "/strain_registry_table", registry_);

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const std::string rs = std::to_string(r);
    h5::write_vec(fid, (prefix + "/patches_r" + rs).c_str(), H5T_NATIVE_DOUBLE,
                  patches_[idx]);
    h5::write_vec(fid, (prefix + "/lumen_r" + rs).c_str(), H5T_NATIVE_DOUBLE,
                  lumen_[idx]);
    write_strain_death_map(fid, prefix + "/strain_toxin_deaths_r" + rs,
                           strain_toxin_deaths_[idx]);
    write_strain_death_map(fid, prefix + "/strain_sos_deaths_r" + rs,
                           strain_sos_deaths_[idx]);
    write_strain_death_map(fid, prefix + "/strain_prophage_deaths_r" + rs,
                           strain_prophage_deaths_[idx]);
  }

  h5::write_scalar_i64(fid, p("patch_table_v2_coupled").c_str(),
                       patch_table_v2_coupled_ ? 1 : 0);
  h5::write_scalar_i64(fid, p("patch_table_v2_mc_seed").c_str(),
                       static_cast<int64_t>(patch_table_v2_mc_seed_));
  h5::write_scalar_i64(fid, p("patch_table_v2_stratum_supply_mode").c_str(),
                       static_cast<int64_t>(patch_table_v2_supply_mode_));
  h5::write_scalar_f64(fid, p("patch_table_v2_t_unit_scale").c_str(),
                       patch_table_v2_t_unit_scale_);
  if (patch_table_v2_coupled_) {
    const auto [cache_flat, measured_flags] =
        flatten_stratum_cache(stratum_cache_);
    h5::write_vec(fid, p("stratum_cache_flat").c_str(), H5T_NATIVE_DOUBLE,
                  cache_flat);
    h5::write_vec(fid, p("stratum_cache_measured_t_unit").c_str(),
                  H5T_NATIVE_INT64, measured_flags);
    std::vector<int64_t> stratum_ids;
    stratum_ids.reserve(patch_stratum_.size());
    for (const uint8_t s : patch_stratum_) {
      stratum_ids.push_back(static_cast<int64_t>(s));
    }
    h5::write_vec(fid, p("patch_stratum_ids").c_str(), H5T_NATIVE_INT64,
                  stratum_ids);
  }
}

void ColicinEcologyEngine::read_state(hid_t fid, const std::string& prefix) {
  auto p = [&](const char* leaf) { return prefix + "/" + leaf; };
  if (h5::read_scalar_i64(fid, p("enabled").c_str()) == 0) {
    throw HDF5Error("ecology checkpoint group is disabled");
  }

  time_s_ = h5::read_scalar_f64(fid, p("time_s").c_str());
  step_count_ =
      static_cast<Int>(h5::read_scalar_i64(fid, p("step_count").c_str()));
  host_load_scale_ = h5::read_scalar_f64(fid, p("host_load_scale").c_str());
  post_purge_f_ecoli_applied_ =
      h5::read_scalar_i64(fid, p("post_purge_f_ecoli_applied").c_str()) != 0;
  const auto next_sid =
      static_cast<Int>(h5::read_scalar_i64(fid, p("next_strain_id").c_str()));

  const auto ou_shared =
      h5::read_vec<double>(fid, p("ou_shared").c_str(), H5T_NATIVE_DOUBLE);
  const auto ou_guild =
      h5::read_vec<double>(fid, p("ou_guild").c_str(), H5T_NATIVE_DOUBLE);
  const auto lumen_tox =
      h5::read_vec<double>(fid, p("lumen_toxin").c_str(), H5T_NATIVE_DOUBLE);
  const auto f_ecoli_v =
      h5::read_vec<double>(fid, p("region_f_ecoli").c_str(), H5T_NATIVE_DOUBLE);
  const auto exit_v =
      h5::read_vec<double>(fid, p("exit_scale").c_str(), H5T_NATIVE_DOUBLE);
  const auto active_p = h5::read_vec<int64_t>(
      fid, p("active_patch_counts").c_str(), H5T_NATIVE_INT64);
  const auto reg_births = h5::read_vec<double>(
      fid, p("region_mucosal_births").c_str(), H5T_NATIVE_DOUBLE);
  const auto shed_r =
      h5::read_vec<double>(fid, p("last_shed_rate").c_str(), H5T_NATIVE_DOUBLE);
  const auto kill_r = h5::read_vec<double>(
      fid, p("last_colicin_kill_rate").c_str(), H5T_NATIVE_DOUBLE);
  const auto sos_r = h5::read_vec<double>(
      fid, p("last_sos_lysis_rate").c_str(), H5T_NATIVE_DOUBLE);
  const auto mu_r =
      h5::read_vec<double>(fid, p("last_mean_mu").c_str(), H5T_NATIVE_DOUBLE);

  if (ou_shared.size() != kRegionCount ||
      ou_guild.size() != kRegionCount * kEcologyGuildCount ||
      lumen_tox.size() != kRegionCount * kColicinReceptorCount ||
      f_ecoli_v.size() != kRegionCount || exit_v.size() != kRegionCount ||
      active_p.size() != kRegionCount || reg_births.size() != kRegionCount ||
      shed_r.size() != kRegionCount || kill_r.size() != kRegionCount ||
      sos_r.size() != kRegionCount || mu_r.size() != kRegionCount) {
    throw HDF5Error("ecology checkpoint regional vector size mismatch");
  }

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    env_shared_[idx] = ou_shared[idx];
    for (int g = 0; g < kEcologyGuildCount; ++g) {
      env_guild_[idx][static_cast<size_t>(g)] =
          ou_guild[idx * kEcologyGuildCount + static_cast<size_t>(g)];
    }
    for (int k = 0; k < kColicinReceptorCount; ++k) {
      lumen_toxin_[idx][static_cast<size_t>(k)] =
          lumen_tox[idx * kColicinReceptorCount + static_cast<size_t>(k)];
    }
    region_f_ecoli_[idx] = f_ecoli_v[idx];
    exit_scale_[idx] = exit_v[idx];
    active_patch_counts_[idx] = static_cast<Int>(active_p[idx]);
    region_mucosal_births_[idx] = reg_births[idx];
    last_shed_rate_[idx] = shed_r[idx];
    last_colicin_kill_rate_[idx] = kill_r[idx];
    last_sos_lysis_rate_[idx] = sos_r[idx];
    last_mean_mu_[idx] = mu_r[idx];

    lumen_K_[idx] = vol_L_[idx] *
                    resolve_region_lumen_ecoli_cap_per_L(cfg_->layer3,
                                                         regions_cfg_[idx]) *
                    std::max<Real>(cfg_->layer3.eco_lumen_bloom_density_scale,
                                   1.0e-6) *
                    host_load_scale_;
    for (int g = 0; g < kEcologyGuildCount; ++g) {
      guild_K_[idx][static_cast<size_t>(g)] =
          lumen_K_[idx] * guild_weights_[idx][static_cast<size_t>(g)];
    }
  }

  ledger_ = {};
  ledger_.initial_cells =
      h5::read_scalar_f64(fid, p("ledger_initial_cells").c_str());
  ledger_.mucosal_births =
      h5::read_scalar_f64(fid, p("ledger_mucosal_births").c_str());
  ledger_.luminal_births =
      h5::read_scalar_f64(fid, p("ledger_luminal_births").c_str());
  ledger_.mucosal_exit_upscale =
      h5::read_scalar_f64(fid, p("ledger_mucosal_exit_upscale").c_str());
  ledger_.luminal_immigrations =
      h5::read_scalar_f64(fid, p("ledger_luminal_immigrations").c_str());
  ledger_.stool_exports =
      h5::read_scalar_f64(fid, p("ledger_stool_exports").c_str());
  ledger_.luminal_transfer_deaths =
      h5::read_scalar_f64(fid, p("ledger_luminal_transfer_deaths").c_str());
  ledger_.luminal_toxin_deaths =
      h5::read_scalar_f64(fid, p("ledger_luminal_toxin_deaths").c_str());
  ledger_.luminal_sos_deaths =
      h5::read_scalar_f64(fid, p("ledger_luminal_sos_deaths").c_str());
  ledger_.luminal_prophage_deaths =
      h5::read_scalar_f64(fid, p("ledger_luminal_prophage_deaths").c_str());
  ledger_.luminal_extinction_deaths =
      h5::read_scalar_f64(fid, p("ledger_luminal_extinction_deaths").c_str());
  ledger_.mucosal_toxin_deaths =
      h5::read_scalar_f64(fid, p("ledger_mucosal_toxin_deaths").c_str());
  ledger_.mucosal_sos_deaths =
      h5::read_scalar_f64(fid, p("ledger_mucosal_sos_deaths").c_str());
  ledger_.mucosal_prophage_deaths =
      h5::read_scalar_f64(fid, p("ledger_mucosal_prophage_deaths").c_str());
  ledger_.mucosal_other_deaths =
      h5::read_scalar_f64(fid, p("ledger_mucosal_other_deaths").c_str());
  ledger_.purged = h5::read_scalar_f64(fid, p("ledger_purged").c_str());
  ledger_.mutation_conversions = static_cast<Int>(
      h5::read_scalar_i64(fid, p("ledger_mutation_conversions").c_str()));
  ledger_.colicin_release_lyses_mucosal = h5::read_scalar_f64(
      fid, p("ledger_colicin_release_lyses_mucosal").c_str());
  ledger_.colicin_release_lyses_luminal = h5::read_scalar_f64(
      fid, p("ledger_colicin_release_lyses_luminal").c_str());
  ledger_.coprophagy_ingested_cells = h5::read_scalar_f64_opt(
      fid, p("ledger_coprophagy_ingested_cells"), 0.0);
  ledger_.coprophagy_exported_cells = h5::read_scalar_f64_opt(
      fid, p("ledger_coprophagy_exported_cells"), 0.0);
  ledger_.net_expected_tracked =
      h5::read_scalar_i64_opt(fid, p("ledger_net_expected_tracked"), 0) != 0;
  ledger_.net_expected_hi =
      h5::read_scalar_f64_opt(fid, p("ledger_net_expected_hi"), 0.0);
  ledger_.net_expected_lo =
      h5::read_scalar_f64_opt(fid, p("ledger_net_expected_lo"), 0.0);

  read_registry_table(fid, prefix + "/strain_registry_table", next_sid,
                      registry_);
  const size_t n_s = registry_.size();
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const std::string rs = std::to_string(r);
    patches_[idx] = h5::read_vec<double>(fid, (prefix + "/patches_r" + rs).c_str(),
                                         H5T_NATIVE_DOUBLE);
    lumen_[idx] = h5::read_vec<double>(fid, (prefix + "/lumen_r" + rs).c_str(),
                                       H5T_NATIVE_DOUBLE);
    if (patches_[idx].size() != static_cast<size_t>(n_patches_) * n_s ||
        lumen_[idx].size() != n_s) {
      throw HDF5Error("ecology checkpoint patches/lumen dimension mismatch");
    }
    strain_toxin_deaths_[idx] =
        read_strain_death_map(fid, prefix + "/strain_toxin_deaths_r" + rs);
    strain_sos_deaths_[idx] =
        read_strain_death_map(fid, prefix + "/strain_sos_deaths_r" + rs);
    strain_prophage_deaths_[idx] =
        read_strain_death_map(fid, prefix + "/strain_prophage_deaths_r" + rs);
  }
  verify_patch_table_v2_checkpoint(fid, prefix);
  last_step_stool_by_strain_.clear();
  rebuild_traits();
}

void ColicinEcologyEngine::verify_patch_table_v2_checkpoint(
    hid_t fid, const std::string& prefix) const {
  auto p = [&](const char* leaf) { return prefix + "/" + leaf; };
  if (const bool ckpt_pt_v2_coupled =
          h5::read_scalar_i64_opt(fid, p("patch_table_v2_coupled"), 0) != 0;
      ckpt_pt_v2_coupled != patch_table_v2_coupled_) {
    throw HDF5Error(
        "ecology checkpoint patch_table_v2_coupled mismatch: checkpoint "
        "coupling mode (" +
        std::string(ckpt_pt_v2_coupled ? "true" : "false") +
        ") disagrees with active config layer3.use_patch_table_v2 (" +
        std::string(patch_table_v2_coupled_ ? "true" : "false") + ")");
  }
  if (!patch_table_v2_coupled_) {
    return;
  }

  if (const auto ckpt_mc_seed = static_cast<uint64_t>(
          h5::read_scalar_i64_opt(fid, p("patch_table_v2_mc_seed"), 0));
      ckpt_mc_seed != patch_table_v2_mc_seed_) {
    throw HDF5Error(
        "ecology checkpoint patch_table_v2_mc_seed mismatch against active "
        "config layer3.patch_table_v2_mc_replicate_seed");
  }

  if (const std::string mode_path = p("patch_table_v2_stratum_supply_mode");
      H5Lexists(fid, mode_path.c_str(), H5P_DEFAULT) > 0 &&
      h5::read_scalar_i64(fid, mode_path.c_str()) !=
          static_cast<int64_t>(patch_table_v2_supply_mode_)) {
    throw HDF5Error(
        "ecology checkpoint patch_table_v2_stratum_supply_mode mismatch "
        "against active config");
  }

  if (const std::string scale_path = p("patch_table_v2_t_unit_scale");
      H5Lexists(fid, scale_path.c_str(), H5P_DEFAULT) > 0) {
    const Real ckpt_scale = h5::read_scalar_f64(fid, scale_path.c_str());
    const Real tol =
        1.0e-12 * std::max<Real>(1.0, std::abs(patch_table_v2_t_unit_scale_));
    if (std::abs(ckpt_scale - patch_table_v2_t_unit_scale_) > tol) {
      throw HDF5Error(
          "ecology checkpoint patch_table_v2_t_unit_scale mismatch against "
          "active config");
    }
  }

  verify_stratum_ids_equal(
      h5::read_vec<int64_t>(fid, p("patch_stratum_ids").c_str(),
                            H5T_NATIVE_INT64),
      patch_stratum_);

  const auto [expected_flat, expected_measured] =
      flatten_stratum_cache(stratum_cache_);
  verify_stratum_cache_close(
      h5::read_vec<double>(fid, p("stratum_cache_flat").c_str(),
                           H5T_NATIVE_DOUBLE),
      expected_flat);

  if (const std::string meas_path = p("stratum_cache_measured_t_unit");
      H5Lexists(fid, meas_path.c_str(), H5P_DEFAULT) > 0 &&
      h5::read_vec<int64_t>(fid, meas_path.c_str(), H5T_NATIVE_INT64) !=
          expected_measured) {
    throw HDF5Error(
        "ecology checkpoint stratum_cache_measured_t_unit mismatch against "
        "active PatchTableV2 configuration");
  }
}
#endif  // GUTIBM_HDF5

}  // namespace gutibm
