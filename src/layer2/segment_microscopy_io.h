/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A4b):
   Lean live-patch microscopy HDF5 snapshot writer and packed record layout.

   Byte-for-byte compatible with python/gut_ibm_tools/forward_ops/lean_snapshot.py:
     - LeanAgentRecord        : 30 bytes packed (#pragma pack(push, 1))
     - LeanLatticePatchRecord : 18 bytes packed (#pragma pack(push, 1))
     - /snapshots/step_<NNNNNN>/{agents, z_profiles, z_bins_um, lattice_summary}
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_SEGMENT_MICROSCOPY_IO_H
#define GUTIBM_LAYER2_SEGMENT_MICROSCOPY_IO_H

#include "segment.h"
#include "types.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm {

inline constexpr std::string_view kLeanSnapshotSchemaVersion = "1.0.0";

inline constexpr uint8_t kStratumInner = 0;
inline constexpr uint8_t kStratumOuter = 1;

inline constexpr uint8_t kStateFlagSosInduced = 1U << 0U;
inline constexpr uint8_t kStateFlagRespiring = 1U << 1U;
inline constexpr uint8_t kStateFlagFermenting = 1U << 2U;
inline constexpr uint8_t kStateFlagMucinBound = 1U << 3U;

inline constexpr int kDefaultRadialZBins = 38;
inline constexpr int kRadialZProfileChannels = 4;

#pragma pack(push, 1)
struct LeanAgentRecord {
  uint16_t patch_id = 0;
  uint8_t patch_type = 0;
  uint8_t stratum_id = 0;
  uint8_t strain_id = 0;
  uint8_t state_flags = 0;
  uint32_t lineage_id = 0;
  float x_um = 0.0F;
  float y_um = 0.0F;
  float z_um = 0.0F;
  float mu_realized_per_s = 0.0F;
  float mass_fg = 0.0F;
};

struct LeanLatticePatchRecord {
  uint16_t patch_id = 0;
  uint8_t ix = 0;
  uint8_t iy = 0;
  uint8_t patch_type = 0;
  uint8_t pad = 0;
  uint16_t n_inner_c = 0;
  uint16_t n_inner_s = 0;
  uint16_t n_inner_r = 0;
  uint16_t n_outer_c = 0;
  uint16_t n_outer_s = 0;
  uint16_t n_outer_r = 0;
};
#pragma pack(pop)

static_assert(sizeof(LeanAgentRecord) == 30,
              "LeanAgentRecord must match 30-byte AGENT_RECORD_DTYPE");
static_assert(sizeof(LeanLatticePatchRecord) == 18,
              "LeanLatticePatchRecord must match 18-byte LATTICE_PATCH_DTYPE");

struct LeanSnapshotOptions {
  Real z_barrier_um = 100.0;
  int n_z_bins = kDefaultRadialZBins;
  Real patch_spacing_um = 75.0;
  int compression_level = 6;
};

// Extract packed per-agent records from all active agents across live slots.
[[nodiscard]] std::vector<LeanAgentRecord> collect_lean_agent_records(
    const MucusSegment& seg, Real z_barrier_um = 100.0);

// Extract laterally averaged radial z-profiles of shape [n_live, n_z_bins, 4]
// with channels [O2_mmHg, carbon_mM, colicin_nM, vbf_density].
[[nodiscard]] std::vector<float> collect_radial_z_profiles(
    const MucusSegment& seg, int n_z_bins = kDefaultRadialZBins);

// Extract packed 2D patch-lattice summaries from seg.lattice_patch_snapshots().
[[nodiscard]] std::vector<LeanLatticePatchRecord> collect_lean_lattice_records(
    const MucusSegment& seg);

// Write one lean microscopy snapshot step into /snapshots/step_<NNNNNN>/.
// Requires GUTIBM_HDF5; throws ConfigError when built without HDF5.
void write_lean_microscopy_snapshot(const std::string& h5_path,
                                    const MucusSegment& seg,
                                    uint64_t step_idx,
                                    Real time_s,
                                    bool append = true);

void write_lean_microscopy_snapshot(const std::string& h5_path,
                                    const MucusSegment& seg,
                                    uint64_t step_idx,
                                    Real time_s,
                                    bool append,
                                    const LeanSnapshotOptions& options);

// Prune any /snapshots/step_<NNNNNN> groups with step_idx > max_step_idx
// from an existing lean microscopy archive (no-op if file or /snapshots does
// not exist). Requires GUTIBM_HDF5; throws ConfigError when built without HDF5.
void prune_lean_microscopy_snapshots_after(const std::string& h5_path,
                                           uint64_t max_step_idx);

}  // namespace gutibm

#endif  // GUTIBM_LAYER2_SEGMENT_MICROSCOPY_IO_H
