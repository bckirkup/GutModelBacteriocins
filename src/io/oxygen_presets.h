/* Canonical epithelial oxygen boundary preset constants. */

#ifndef GUTIBM_OXYGEN_PRESETS_H
#define GUTIBM_OXYGEN_PRESETS_H

#include "types.h"

namespace gutibm::oxygen_presets {

inline constexpr Real tissue_conc = 5.5e-2;
inline constexpr Real healthy_transfer_coeff = 1.2e-6;
inline constexpr Real healthy_vbf_sink = 1.0e-1;
inline constexpr Real inflamed_transfer_coeff = 3.6e-6;
inline constexpr Real inflamed_vbf_sink = 2.0e-4;

}  // namespace gutibm::oxygen_presets

#endif  // GUTIBM_OXYGEN_PRESETS_H
