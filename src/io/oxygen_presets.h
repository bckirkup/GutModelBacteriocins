/* Canonical epithelial oxygen boundary preset constants. */

#ifndef GUTIBM_OXYGEN_PRESETS_H
#define GUTIBM_OXYGEN_PRESETS_H

#include "types.h"

#include <optional>
#include <string_view>

namespace gutibm::oxygen_presets {

inline constexpr Real tissue_conc = 5.5e-2;
inline constexpr Real healthy_transfer_coeff = 1.2e-6;
inline constexpr Real healthy_vbf_sink = 1.0e-1;
// Recalibrated for Z-coupled VBF + Robin solver on 150 um dual-zone mucus
// (continuum apical pO2 = 14.61 mmHg, luminal top pO2 = 9.22 mmHg).
inline constexpr Real healthy_150um_transfer_coeff = 6.0e-6;
inline constexpr Real healthy_150um_vbf_sink = 1.0e-1;
inline constexpr Real inflamed_transfer_coeff = 3.6e-6;
inline constexpr Real inflamed_vbf_sink = 2.0e-4;

struct RobinPresetParams {
  Real transfer_coeff = 0.0;
  Real vbf_sink = 0.0;
};

inline std::optional<RobinPresetParams> lookup_robin_preset(
    std::string_view preset) {
  if (preset == "tissue_robin_healthy") {
    return RobinPresetParams{healthy_transfer_coeff, healthy_vbf_sink};
  }
  if (preset == "tissue_robin_healthy_150um") {
    return RobinPresetParams{healthy_150um_transfer_coeff,
                             healthy_150um_vbf_sink};
  }
  if (preset == "tissue_robin_inflamed") {
    return RobinPresetParams{inflamed_transfer_coeff, inflamed_vbf_sink};
  }
  return std::nullopt;
}

}  // namespace gutibm::oxygen_presets

#endif  // GUTIBM_OXYGEN_PRESETS_H
