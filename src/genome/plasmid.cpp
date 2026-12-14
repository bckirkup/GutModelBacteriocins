/* -----------------------------------------------------------------------
   GutIBM – Plasmid library implementation
   ----------------------------------------------------------------------- */

#include "plasmid.h"
#include <cmath>
#include <string_view>
#include <unordered_map>

namespace gutibm {

namespace {

struct TransparentStringHash {
  using is_transparent = void;
  [[nodiscard]] size_t operator()(std::string_view sv) const noexcept {
    return std::hash<std::string_view>{}(sv);
  }
};

}  // namespace

BacteriocinClass classify_by_pI(Real pI) {
  using enum BacteriocinClass;
  if (pI > 8.5) return LETHAL_CORE;
  if (pI < 7.0) return LETHAL_HALO;
  return NEUTRAL;
}

Real retardation_from_pI(Real pI, const MucinChargeConfig& cfg) {
  const Real charge_exponent =
      (cfg.dz_half - (pI - cfg.ph)) / cfg.width;
  return cfg.r_min
      + cfg.amplitude / (1.0 + std::pow(10.0, charge_exponent));
}

BICluster PlasmidLibrary::colicin_E1() {
  return BICluster{
    .toxin_id        = 1,
    .immunity_id     = 1,
    .target          = ReceptorType::BtuB,
    .bclass          = classify_by_pI(9.0),
    .pI              = 9.0,
    .diff_coeff      = kDefaultColicinFreeDiffCoeff,  // ~50 kDa protein (overridable via D_free_colicin or plasmid_overrides)
    .retardation     = retardation_from_pI(9.0, MucinChargeConfig{}),
    .molecular_weight = 57000.0,
    .protease_half_life = 1800.0,
    .release_mode    = ReleaseMode::SOS_LYSIS,
    .is_nuclease     = false,
    .burst_size      = 1.0e5,
  };
}

BICluster PlasmidLibrary::colicin_E2() {
  // Note: secreted as equimolar complex with Im2 (acidic)
  // Net complex pI < 7.0 → actually a Lethal Halo
  return BICluster{
    .toxin_id        = 2,
    .immunity_id     = 2,
    .target          = ReceptorType::BtuB,
    .bclass          = classify_by_pI(6.5),
    .pI              = 6.5,        // complex pI (corrected per VADI review)
    .diff_coeff      = 3.5e-11,
    .retardation     = retardation_from_pI(6.5, MucinChargeConfig{}),
    .molecular_weight = 61500.0,    // toxin + immunity complex
    .protease_half_life = 1800.0,
    .release_mode    = ReleaseMode::SOS_LYSIS,
    .is_nuclease     = true,
    .burst_size      = 5.0e4,
  };
}

BICluster PlasmidLibrary::colicin_B() {
  return BICluster{
    .toxin_id        = 3,
    .immunity_id     = 3,
    .target          = ReceptorType::FepA,
    .bclass          = classify_by_pI(4.5),
    .pI              = 4.5,
    .diff_coeff      = kDefaultColicinFreeDiffCoeff,
    .retardation     = retardation_from_pI(4.5, MucinChargeConfig{}),
    .molecular_weight = 54800.0,
    .protease_half_life = 1800.0,
    .release_mode    = ReleaseMode::PHAGE_LYSIS,
    .burst_size      = 1.0e4,
    .phage_induction_rate = 1.0e-4,
  };
}

BICluster PlasmidLibrary::colicin_Ia() {
  return BICluster{
    .toxin_id        = 4,
    .immunity_id     = 4,
    .target          = ReceptorType::CirA,
    .bclass          = classify_by_pI(7.2),
    .pI              = 7.2,
    .diff_coeff      = kDefaultColicinFreeDiffCoeff,
    .retardation     = retardation_from_pI(7.2, MucinChargeConfig{}),
    .molecular_weight = 69400.0,
    .protease_half_life = 1800.0,
    .release_mode    = ReleaseMode::PHAGE_LYSIS,
    .burst_size      = 1.0e4,
    .phage_induction_rate = 1.0e-4,
  };
}

BICluster PlasmidLibrary::colicin_M() {
  return BICluster{
    .toxin_id        = 5,
    .immunity_id     = 5,
    .target          = ReceptorType::FhuA,
    .bclass          = classify_by_pI(9.3),
    .pI              = 9.3,
    .diff_coeff      = 5.0e-11,
    .retardation     = retardation_from_pI(9.3, MucinChargeConfig{}),
    .molecular_weight = 29500.0,
    .protease_half_life = 900.0,
    .release_mode    = ReleaseMode::PHAGE_LYSIS,
    .burst_size      = 1.0e4,
    .phage_induction_rate = 1.0e-4,
  };
}

BICluster PlasmidLibrary::microcin_V() {
  return BICluster{
    .toxin_id        = 10,
    .immunity_id     = 10,
    .target          = ReceptorType::CirA,
    .bclass          = classify_by_pI(5.0),
    .pI              = 5.0,
    .diff_coeff      = 1.0e-10,    // small peptide → faster diffusion
    .retardation     = retardation_from_pI(5.0, MucinChargeConfig{}),
    .molecular_weight = 8900.0,
    .protease_half_life = 7200.0,
    .release_mode    = ReleaseMode::CONTINUOUS,
    .burst_size      = 0.0,
  };
}

const std::vector<PlasmidEntry>& PlasmidLibrary::entries() {
  static std::vector<PlasmidEntry> lib = {
    {"ColE1", colicin_E1(), false,
     "Pore-forming colicin, BtuB receptor, basic pI → Lethal Core"},
    {"ColE2", colicin_E2(), false,
     "Nuclease colicin, BtuB receptor, secreted with Im2 → Lethal Halo (corrected)"},
    {"ColB",  colicin_B(), true,
     "Pore-forming colicin, FepA receptor, acidic pI → Lethal Halo, conjugative"},
    {"ColIa", colicin_Ia(), true,
     "Pore-forming colicin, CirA receptor, neutral pI, conjugative"},
    {"ColM",  colicin_M(), false,
     "Murein inhibitor, FhuA receptor, basic pI → Lethal Core"},
    {"MccV",  microcin_V(), true,
     "Small peptide microcin, continuous secretion, CirA receptor"},
  };
  return lib;
}

const PlasmidEntry* PlasmidLibrary::find(const std::string& name) {
  static const std::unordered_map<std::string, std::string,
                                  TransparentStringHash, std::equal_to<>> aliases = {
    {"colicin_E1", "ColE1"},
    {"colicin_E2", "ColE2"},
    {"colicin_B",  "ColB"},
    {"colicin_Ia", "ColIa"},
    {"colicin_M",  "ColM"},
    {"microcin_V", "MccV"},
  };

  std::string key = name;
  if (auto it = aliases.find(name); it != aliases.end()) key = it->second;

  for (const auto& entry : entries()) {
    if (entry.name == key) return &entry;
  }
  return nullptr;
}

}  // namespace gutibm
