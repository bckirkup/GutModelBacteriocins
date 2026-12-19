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

inline constexpr Real healthy_dtn_transfer_coeff = 6.0e-6;
inline constexpr Real healthy_dtn_vbf_sink = 0.40;
inline constexpr Real healthy_dtn_luminal_transfer_coeff =
    2.898275349237888e-5;  // sqrt(2.1e-9 * 0.40)

inline constexpr Real antibiotic_dtn_transfer_coeff = 6.0e-6;
inline constexpr Real antibiotic_dtn_vbf_sink = 0.04;
inline constexpr Real antibiotic_dtn_luminal_transfer_coeff =
    9.165151389911680e-6;  // sqrt(2.1e-9 * 0.04)

inline constexpr Real inflamed_dtn_transfer_coeff = 3.6e-6;
inline constexpr Real inflamed_dtn_vbf_sink = 2.0e-4;
inline constexpr Real inflamed_dtn_luminal_transfer_coeff =
    6.480740698407860e-7;  // sqrt(2.1e-9 * 2.0e-4)

struct RobinPresetParams {
  Real transfer_coeff = 0.0;
  Real vbf_sink = 0.0;
  bool luminal_robin_enabled = false;
  Real luminal_boundary_conc = 0.0;
  Real luminal_transfer_coeff = 0.0;
  bool luminal_dtn_auto = false;
  bool robin_face_extrapolated = false;
};

inline std::optional<RobinPresetParams> lookup_robin_preset(
    std::string_view preset) {
  if (preset == "tissue_robin_healthy_dtn") {
    return RobinPresetParams{healthy_dtn_transfer_coeff,
                             healthy_dtn_vbf_sink,
                             true,
                             0.0,
                             healthy_dtn_luminal_transfer_coeff,
                             true,
                             true};
  }
  if (preset == "tissue_robin_antibiotic_dtn") {
    return RobinPresetParams{antibiotic_dtn_transfer_coeff,
                             antibiotic_dtn_vbf_sink,
                             true,
                             0.0,
                             antibiotic_dtn_luminal_transfer_coeff,
                             true,
                             true};
  }
  if (preset == "tissue_robin_inflamed_dtn") {
    return RobinPresetParams{inflamed_dtn_transfer_coeff,
                             inflamed_dtn_vbf_sink,
                             true,
                             0.0,
                             inflamed_dtn_luminal_transfer_coeff,
                             true,
                             true};
  }
  if (preset == "tissue_robin_healthy_legacy_neumann" ||
      preset == "tissue_robin_healthy") {
    return RobinPresetParams{healthy_transfer_coeff, healthy_vbf_sink,
                             false, 0.0, 0.0, false, false};
  }
  if (preset == "tissue_robin_healthy_150um") {
    return RobinPresetParams{healthy_150um_transfer_coeff,
                             healthy_150um_vbf_sink,
                             false, 0.0, 0.0, false, false};
  }
  if (preset == "tissue_robin_inflamed") {
    return RobinPresetParams{inflamed_transfer_coeff, inflamed_vbf_sink,
                             false, 0.0, 0.0, false, false};
  }
  return std::nullopt;
}

}  // namespace gutibm::oxygen_presets

#endif  // GUTIBM_OXYGEN_PRESETS_H
