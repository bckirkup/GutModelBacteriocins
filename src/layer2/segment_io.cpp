/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 1: Layer-2 segment run loop + I/O.

   CSV timeseries and JSON provenance are plain stream writes. The
   checkpoint path is HDF5 and reuses agent_transfer_serialize for all
   cell payloads (G4); frozen HDF5 field meanings are untouched because
   the segment writes its own file, never the simulation's datasets.

   Live audit slots serialize their embedded Simulation state into nested
   /live_slots/slot_<k>/ groups using closed HDF5 restart payloads alongside
   shadow, RNG, and emigrant-lineage state for bit-exact continuation.
   ----------------------------------------------------------------------- */

#include "error.h"
#include "h5_util.h"
#include "input_parser.h"
#include "patch_table.h"
#include "path_utils.h"
#include "segment.h"
#include "segment_microscopy_io.h"
#include "simulation.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#include "agent_transfer.h"
#include "hdf5_writer.h"
#include "mucin_diffusivity.h"
#include "interfaces_v2.h"
#include "patch_table_v2.h"
#include <cmath>
#include <filesystem>
#include <format>
#include <limits>
#include <sys/stat.h>
#endif

#include <algorithm>
#include <array>
#include <charconv>
#include <fstream>
#include <iostream>
#include <numeric>
#include <ranges>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace gutibm {

#ifdef GUTIBM_HDF5
using namespace h5;
#endif

namespace {

const char* const kTimeseriesHeader =
    "step,time_s,"
    "occ_crypt,occ_exposed_proximal,occ_exposed_distal,"
    "n_patches_crypt,n_patches_exposed_proximal,n_patches_exposed_distal,"
    "n_halted_crypt,n_halted_exposed_proximal,n_halted_exposed_distal,"
    "density_occupied_crypt_cfu_ml,density_occupied_proximal_cfu_ml,"
    "density_occupied_distal_cfu_ml,"
    "segment_mean_cfu_ml,segment_cfu_cm2,"
    "n_occupied_total,patch_cells,pool_cells,pool_packets,"
    "births_cum,washout_cum,contraction_cum,reseeds_cum,distal_cum,"
    "edge_cum,external_cum,deaths_cum,sos_lysis_deaths_cum,toxin_kill_deaths_cum,"
    "pulse_washout_cum,pulse_deaths_cum,prophage_lytic_deaths_cum";

const char* const kLiveLineageHeader =
    "step,time_s,patch_id,lineage_id,alive_count,emigrants_cum";

std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 8);
  for (const char ch : s) {
    switch (ch) {
      case '"': out += R"(\")"; break;
      case '\\': out += R"(\\)"; break;
      case '\n': out += R"(\n)"; break;
      case '\t': out += R"(\t)"; break;
      default: out += ch; break;
    }
  }
  return out;
}

std::string json_real(Real value) {
  std::array<char, 64> buffer{};
  const auto result = std::to_chars(
      buffer.data(), buffer.data() + buffer.size(), value,
      std::chars_format::general);
  if (result.ec != std::errc{}) {
    throw ConfigError("failed to serialize JSON real");
  }
  return {buffer.data(), result.ptr};
}

void write_layer1_mechanism_provenance_json(std::ofstream& out,
                                            const SimulationConfig& cfg) {
  if (cfg.mucosal_retention.key_present || cfg.mucosal_retention.enabled) {
    out << R"(, "mucosal_retention": {"enabled": )"
        << (cfg.mucosal_retention.enabled ? "true" : "false")
        << R"(, "inward_velocity_m_per_s": )"
        << json_real(cfg.mucosal_retention.inward_velocity_m_per_s)
        << R"(, "depth_m": )"
        << json_real(cfg.mucosal_retention.depth_m) << '}';
  }
  if (cfg.mucosal_adhesion.key_present || cfg.mucosal_adhesion.enabled) {
    const Real effective_depth =
        cfg.mucosal_adhesion.resolved_binding_zone_depth_m > 0.0
            ? cfg.mucosal_adhesion.resolved_binding_zone_depth_m
            : (cfg.mucosal_adhesion.binding_zone_mode == "explicit_depth"
                   ? cfg.mucosal_adhesion.binding_zone_depth_m
                   : (cfg.mucus_dualzone.enabled
                          ? cfg.mucus_dualzone.inner_thickness_m
                          : 0.0));
    out << R"(, "mucosal_adhesion": {"enabled": )"
        << (cfg.mucosal_adhesion.enabled ? "true" : "false")
        << R"(, "site_density_per_m3": )"
        << json_real(cfg.mucosal_adhesion.site_density_per_m3)
        << R"(, "k_on_per_s": )"
        << json_real(cfg.mucosal_adhesion.k_on_per_s)
        << R"(, "k_off_per_s": )"
        << json_real(cfg.mucosal_adhesion.k_off_per_s)
        << R"(, "binding_zone_mode": ")"
        << json_escape(cfg.mucosal_adhesion.binding_zone_mode)
        << R"(", "binding_zone_depth_m": )"
        << json_real(cfg.mucosal_adhesion.binding_zone_depth_m)
        << R"(, "effective_binding_zone_depth_m": )"
        << json_real(effective_depth) << '}';
  }
  if (cfg.space_limited_growth.key_present || cfg.space_limited_growth.enabled) {
    const auto& slg = cfg.space_limited_growth;
    out << R"(, "space_limited_growth": {"enabled": )"
        << (slg.enabled ? "true" : "false");
    const bool extended = slg.use_projected_2d() || !slg.mode.empty()
        || slg.arrest_areal_fraction > 0.0 || slg.slab_height_m > 0.0;
    if (extended) {
      const std::string resolved_mode =
          slg.mode.empty()
              ? (slg.use_projected_2d() ? "projected_2d" : "volume_3d")
              : slg.mode;
      out << R"(, "mode": ")" << json_escape(resolved_mode) << '"';
    }
    out << R"(, "probe_radius_m": )"
        << json_real(slg.probe_radius_m)
        << R"(, "arrest_volume_fraction": )"
        << json_real(slg.arrest_volume_fraction);
    if (extended) {
      out << R"(, "arrest_areal_fraction": )"
          << json_real(slg.arrest_areal_fraction)
          << R"(, "slab_height_m": )"
          << json_real(slg.slab_height_m);
    }
    out << '}';
  }
  {
    const auto& mot = cfg.cell_bio.motility;
    out << R"(, "motility": {"enabled": )"
        << (mot.enabled ? "true" : "false")
        << R"(, "swim_speed_m_per_s": )"
        << json_real(mot.swim_speed)
        << R"(, "energy_taxis_enabled": )"
        << (mot.energy_taxis_enabled ? "true" : "false")
        << R"(, "energy_taxis_floor": )"
        << json_real(mot.energy_taxis_floor)
        << R"(, "surface_sensing_enabled": )"
        << (mot.surface_sensing_enabled ? "true" : "false")
        << R"(, "surface_sensing_depth_m": )"
        << json_real(mot.surface_sensing_depth)
        << R"(, "surface_sensing_floor": )"
        << json_real(mot.surface_sensing_floor) << '}';
  }
}

void write_live_physics_json(std::ofstream& out, const Layer2Config& c) {
  out << R"(  "live_physics": {"mode": ")" << json_escape(c.live_physics_mode)
      << R"(", "live_oxygen_preset": ")" << json_escape(c.live_oxygen_preset)
      << R"(", "crypt_flow_for_crypt_patches": )"
      << (c.resolved_live_crypt_flow() ? "true" : "false")
      << ", \"inherit_oxygen\": "
      << (c.resolved_live_inherit_oxygen() ? "true" : "false")
      << ", \"align_patch_table_delivery\": "
      << (c.resolved_live_align_delivery() ? "true" : "false")
      << ", \"crypt_contraction_shelter_scale\": "
      << c.live_crypt_contraction_shelter_scale
      << ", \"layer2_crypt_disruption_prob\": " << c.crypt.disruption_prob
      << ", \"layer2_exposed_proximal_disruption_prob\": "
      << c.exposed_proximal.disruption_prob
      << ", \"effective_live_crypt_disruption_prob\": "
      << c.effective_live_crypt_disruption_prob()
      << ", \"double_counting_risk\": "
      << (c.live_crypt_double_counting_risk() ? "true" : "false") << "},\n";
}

void write_pulses_json(std::ofstream& out,
                       const std::vector<Layer2Pulse>& pulses,
                       const std::vector<PulseEventRecord>& events) {
  out << "  \"pulses\": [";
  for (size_t i = 0; i < pulses.size(); ++i) {
    const auto& p = pulses[i];
    if (i > 0) out << ", ";
    out << "{\"time_s\": " << p.time_s
        << ", \"washout_fraction\": " << p.washout_fraction
        << ", \"mortality_fraction\": " << p.mortality_fraction
        << ", \"patch_types\": [";
    for (size_t j = 0; j < p.patch_types.size(); ++j) {
      if (j > 0) out << ", ";
      out << '\"' << patch_type_name(p.patch_types[j]) << '\"';
    }
    out << "]}";
  }
  out << "],\n";
  out << "  \"pulse_events\": [";
  for (size_t i = 0; i < events.size(); ++i) {
    const auto& ev = events[i];
    if (i > 0) out << ", ";
    out << "{\"pulse_index\": " << ev.pulse_index
        << ", \"step\": " << ev.step
        << ", \"time_s\": " << ev.time_s
        << ", \"washed_out\": " << ev.washed_out
        << ", \"killed\": " << ev.killed
        << ", \"patches_affected\": " << ev.patches_affected << '}';
  }
  out << "],\n";
}

#ifdef GUTIBM_HDF5

constexpr size_t kMaxCheckpointPatches = 1000000;
constexpr size_t kMaxCheckpointStrains = 4096;
constexpr size_t kMaxCheckpointEmigrants = 10000000;
constexpr size_t kMaxCheckpointSimH5Bytes = 512ULL * 1024ULL * 1024ULL;
constexpr uint64_t kLiveSlotMinFreeBytes = 16ULL << 20;

[[nodiscard]] std::string parent_dir_for_staging(const std::string& file_path) {
  if (const std::filesystem::path p(file_path);
      p.has_parent_path() && !p.parent_path().empty()) {
    return p.parent_path().string();
  }
  return ".";
}

struct ScopedPrivateTempDir {
  std::string dir;

  explicit ScopedPrivateTempDir(const std::string& existing_dir)
      : dir(existing_dir) {}
  ScopedPrivateTempDir(const std::string& parent_dir, const std::string& prefix)
      : dir(secure_temp_dir_in(parent_dir, prefix)) {}
  ~ScopedPrivateTempDir() {
    std::error_code ec;
    if (!dir.empty()) {
      std::filesystem::remove_all(dir, ec);
    }
  }
  ScopedPrivateTempDir(const ScopedPrivateTempDir&) = delete;
  ScopedPrivateTempDir& operator=(const ScopedPrivateTempDir&) = delete;
  ScopedPrivateTempDir(ScopedPrivateTempDir&&) = delete;
  ScopedPrivateTempDir& operator=(ScopedPrivateTempDir&&) = delete;
};

struct ScopedStagingFile {
  std::string path;
  bool committed = false;

  ScopedStagingFile(const std::string& parent_dir, const std::string& prefix)
      : path(secure_temp_file_in(parent_dir, prefix)) {}
  ~ScopedStagingFile() {
    if (!committed && !path.empty()) {
      std::error_code ec;
      std::filesystem::remove(path, ec);
    }
  }
  ScopedStagingFile(const ScopedStagingFile&) = delete;
  ScopedStagingFile& operator=(const ScopedStagingFile&) = delete;
  ScopedStagingFile(ScopedStagingFile&&) = delete;
  ScopedStagingFile& operator=(ScopedStagingFile&&) = delete;
};

[[nodiscard]] std::vector<char> read_binary_file(const std::string& file_path) {
  std::ifstream in(file_path, std::ios::binary | std::ios::ate);
  if (!in) {
    throw IOError("cannot read serialized live-slot checkpoint: " + file_path);
  }
  const std::streamsize size = in.tellg();
  if (size < 0) {
    throw IOError("invalid serialized live-slot checkpoint size: " + file_path);
  }
  std::vector<char> buf(static_cast<size_t>(size));
  in.seekg(0, std::ios::beg);
  if (size > 0 && !in.read(buf.data(), size)) {
    throw IOError("failed reading serialized live-slot checkpoint: " + file_path);
  }
  return buf;
}

void write_binary_file(const std::string& file_path,
                       const std::vector<char>& buf) {
  std::ofstream out(file_path, std::ios::binary | std::ios::trunc);
  if (!out) {
    throw IOError("cannot stage live-slot checkpoint for restore: " + file_path);
  }
  (void)chmod(file_path.c_str(), S_IRUSR | S_IWUSR);
  if (!buf.empty() &&
      !out.write(buf.data(), static_cast<std::streamsize>(buf.size()))) {
    throw IOError("failed writing staged live-slot checkpoint: " + file_path);
  }
}

void harvest_restored_live_fragments(LivePatchState& st, bool crypt_shelter) {
  if (st.pending_fragment_fraction <= 0.0) {
    return;
  }
  AgentPool& agents = st.sim->agents();
  std::vector<Int> eligible;
  eligible.reserve(static_cast<size_t>(agents.size()));
  for (Int i = 0; i < agents.size(); ++i) {
    const Agent& a = agents[i];
    if (a.state == PhenoState::DEAD) {
      continue;
    }
    if (crypt_shelter && a.flags.in_crypt) {
      continue;
    }
    eligible.push_back(i);
  }
  const auto n = static_cast<Int>(eligible.size());
  const Int take = std::min<Int>(
      n, static_cast<Int>(
             std::ceil(st.pending_fragment_fraction * static_cast<Real>(n))));
  std::ranges::sort(eligible, [&agents](Int lhs, Int rhs) {
    return agents[lhs].x[0] > agents[rhs].x[0];
  });
  bool new_run = true;
  for (Int i = 0; i < take; ++i) {
    if (st.pending_fragment_harvest_scale < 1.0 &&
        !st.fragment_rng.bernoulli(st.pending_fragment_harvest_scale)) {
      new_run = true;
      continue;
    }
    if (new_run) {
      st.harvested_fragment_runs.emplace_back();
      new_run = false;
    }
    Agent& cell = agents[eligible[static_cast<size_t>(i)]];
    st.harvested_fragment_runs.back().push_back(cell);
    cell.state = PhenoState::DEAD;
  }
  st.pending_fragment_fraction = 0.0;
}

void write_shadow_patch(hid_t fid, const std::string& sp, const Patch& shadow) {
  make_group(fid, sp);
  write_scalar_i64(fid, (sp + "/id").c_str(), shadow.id);
  write_scalar_i64(fid, (sp + "/type").c_str(), to_underlying(shadow.type));
  write_scalar_i64(fid, (sp + "/status").c_str(), to_underlying(shadow.status));
  write_scalar_i64(fid, (sp + "/baseline_count").c_str(), shadow.baseline_count);
  write_scalar_i64(fid, (sp + "/next_cell_tag").c_str(),
                   static_cast<int64_t>(shadow.next_cell_tag));
  write_scalar_f64(fid, (sp + "/bloom_excess_since").c_str(),
                   shadow.bloom_excess_since);
  write_scalar_i64(fid, (sp + "/colonist_count").c_str(),
                   static_cast<int64_t>(shadow.colonists.size()));
  std::vector<char> blob;
  agent_transfer_serialize(shadow.colonists, blob);
  write_vec(fid, (sp + "/colonists").c_str(), H5T_STD_I8LE, blob);
  write_str_vec(fid, (sp + "/rng_state").c_str(), {rng_to_string(shadow.rng)});
}

void read_shadow_patch(hid_t fid, const std::string& sp, Patch& shadow) {
  shadow.id = static_cast<Int>(read_scalar_i64(fid, (sp + "/id").c_str()));
  shadow.type = static_cast<PatchType>(read_scalar_i64(fid, (sp + "/type").c_str()));
  shadow.status =
      static_cast<PatchStatus>(read_scalar_i64(fid, (sp + "/status").c_str()));
  shadow.baseline_count =
      static_cast<Int>(read_scalar_i64(fid, (sp + "/baseline_count").c_str()));
  shadow.next_cell_tag =
      static_cast<TagID>(read_scalar_i64(fid, (sp + "/next_cell_tag").c_str()));
  shadow.bloom_excess_since =
      read_scalar_f64(fid, (sp + "/bloom_excess_since").c_str());
  const int64_t expected_count =
      read_scalar_i64(fid, (sp + "/colonist_count").c_str());
  const auto blob = read_vec<char>(fid, (sp + "/colonists").c_str(), H5T_STD_I8LE);
  shadow.colonists.clear();
  if (!blob.empty()) {
    shadow.colonists = agent_transfer_deserialize(blob);
  }
  if (shadow.colonists.size() != static_cast<size_t>(expected_count)) {
    throw HDF5Error("layer2 checkpoint live shadow colonist count mismatch");
  }
  const auto rng_vec = read_str_vec(fid, (sp + "/rng_state").c_str());
  if (rng_vec.size() != 1) {
    throw HDF5Error("layer2 checkpoint live shadow rng_state invalid");
  }
  rng_from_string(rng_vec[0].c_str(), shadow.rng);
}

void write_single_live_slot(
    hid_t fid,
    const std::string& slot_path,
    Int patch_id,
    const LivePatchState& st,
    Real bio_dt,
    const std::string& staging_dir,
    const std::map<Int, std::pair<std::vector<Real>, std::vector<Real>>>&
        genotype_shadows) {
  make_group(fid, slot_path);
  write_scalar_i64(fid, (slot_path + "/patch_id").c_str(), patch_id);
  write_scalar_i64(fid, (slot_path + "/live_seed").c_str(),
                   static_cast<int64_t>(st.live_seed));
  write_scalar_f64(fid, (slot_path + "/window_start_time").c_str(),
                   st.window_start_time);
  write_scalar_i64(fid, (slot_path + "/shadow_valid").c_str(),
                   st.shadow_valid ? 1 : 0);
  write_scalar_f64(fid, (slot_path + "/pending_fragment_fraction").c_str(),
                   st.pending_fragment_fraction);
  write_scalar_f64(fid, (slot_path + "/pending_fragment_harvest_scale").c_str(),
                   st.pending_fragment_harvest_scale);
  write_scalar_i64(fid, (slot_path + "/last_live_birth_count").c_str(),
                   st.last_live_birth_count);
  write_scalar_i64(fid, (slot_path + "/last_live_death_count").c_str(),
                   st.last_live_death_count);
  write_scalar_i64(fid, (slot_path + "/last_live_sos_lysis_count").c_str(),
                   st.last_live_sos_lysis_count);
  write_scalar_i64(fid, (slot_path + "/last_live_toxin_kill_count").c_str(),
                   st.last_live_toxin_kill_count);
  write_scalar_i64(fid, (slot_path + "/last_live_prophage_lytic_count").c_str(),
                   st.last_live_prophage_lytic_count);
  write_str_vec(fid, (slot_path + "/fragment_rng_state").c_str(),
                {rng_to_string(st.fragment_rng)});

  std::vector<std::pair<TagID, Int>> emigrants(st.emigrants_by_lineage.begin(),
                                               st.emigrants_by_lineage.end());
  std::ranges::sort(emigrants);
  std::vector<int64_t> emig_lineages;
  std::vector<int64_t> emig_counts;
  emig_lineages.reserve(emigrants.size());
  emig_counts.reserve(emigrants.size());
  for (const auto& [lin_id, count] : emigrants) {
    emig_lineages.push_back(static_cast<int64_t>(lin_id));
    emig_counts.push_back(count);
  }
  write_vec(fid, (slot_path + "/emigrants_lineage_ids").c_str(),
            H5T_NATIVE_INT64, emig_lineages);
  write_vec(fid, (slot_path + "/emigrants_counts").c_str(),
            H5T_NATIVE_INT64, emig_counts);

  write_shadow_patch(fid, slot_path + "/shadow", st.shadow);

  if (const auto it = genotype_shadows.find(patch_id);
      it != genotype_shadows.end()) {
    write_vec(fid, (slot_path + "/genotype_shadow_inner").c_str(),
              H5T_NATIVE_DOUBLE, it->second.first);
    write_vec(fid, (slot_path + "/genotype_shadow_outer").c_str(),
              H5T_NATIVE_DOUBLE, it->second.second);
  }

  ScopedPrivateTempDir tmp_dir(staging_dir, ".gutibm_l2_live_save_");
  const std::string slot_h5 =
      (std::filesystem::path(tmp_dir.dir) / "slot.h5").string();
  if (const bool ok = HDF5Writer::write_closed_restart(
          *st.sim, slot_h5, st.sim->step_count(), st.sim->time(), bio_dt, true,
          kLiveSlotMinFreeBytes);
      !ok) {
    throw HDF5Error(
        std::format("failed to serialize live slot {} Simulation state",
                    patch_id));
  }
  const std::vector<char> sim_bytes = read_binary_file(slot_h5);
  write_vec(fid, (slot_path + "/sim_h5_bytes").c_str(), H5T_STD_I8LE,
            sim_bytes);
}

void read_live_slot_metadata(
    hid_t fid,
    const std::string& slot_path,
    Int patch_id,
    LivePatchState& st,
    std::map<Int, std::pair<std::vector<Real>, std::vector<Real>>>&
        genotype_shadows) {
  st.live_seed =
      static_cast<TagID>(read_scalar_i64(fid, (slot_path + "/live_seed").c_str()));
  st.window_start_time = static_cast<Real>(
      read_scalar_f64(fid, (slot_path + "/window_start_time").c_str()));
  st.shadow_valid =
      read_scalar_i64(fid, (slot_path + "/shadow_valid").c_str()) != 0;
  st.pending_fragment_fraction = static_cast<Real>(
      read_scalar_f64(fid, (slot_path + "/pending_fragment_fraction").c_str()));
  st.pending_fragment_harvest_scale = static_cast<Real>(read_scalar_f64(
      fid, (slot_path + "/pending_fragment_harvest_scale").c_str()));
  st.last_live_birth_count = static_cast<Int>(
      read_scalar_i64(fid, (slot_path + "/last_live_birth_count").c_str()));
  st.last_live_death_count = static_cast<Int>(
      read_scalar_i64(fid, (slot_path + "/last_live_death_count").c_str()));
  st.last_live_sos_lysis_count = static_cast<Int>(
      read_scalar_i64(fid, (slot_path + "/last_live_sos_lysis_count").c_str()));
  st.last_live_toxin_kill_count = static_cast<Int>(
      read_scalar_i64(fid, (slot_path + "/last_live_toxin_kill_count").c_str()));
  st.last_live_prophage_lytic_count = static_cast<Int>(read_scalar_i64(
      fid, (slot_path + "/last_live_prophage_lytic_count").c_str()));

  const auto rng_vec =
      read_str_vec(fid, (slot_path + "/fragment_rng_state").c_str());
  if (rng_vec.size() != 1) {
    throw HDF5Error("layer2 checkpoint live fragment_rng_state invalid");
  }
  rng_from_string(rng_vec[0].c_str(), st.fragment_rng);

  const auto emig_lineages = read_vec_1d_checked<int64_t>(
      fid, (slot_path + "/emigrants_lineage_ids").c_str(), H5T_NATIVE_INT64,
      kMaxCheckpointEmigrants);
  const auto emig_counts = read_vec_1d_checked<int64_t>(
      fid, (slot_path + "/emigrants_counts").c_str(), H5T_NATIVE_INT64,
      kMaxCheckpointEmigrants);
  if (emig_lineages.size() != emig_counts.size()) {
    throw HDF5Error("layer2 checkpoint live emigrants arrays inconsistent");
  }
  st.emigrants_by_lineage.clear();
  for (size_t i = 0; i < emig_lineages.size(); ++i) {
    st.emigrants_by_lineage[static_cast<TagID>(emig_lineages[i])] =
        static_cast<Int>(emig_counts[i]);
  }

  read_shadow_patch(fid, slot_path + "/shadow", st.shadow);

  const std::string g_in = slot_path + "/genotype_shadow_inner";
  const std::string g_out = slot_path + "/genotype_shadow_outer";
  if (H5Lexists(fid, g_in.c_str(), H5P_DEFAULT) > 0 &&
      H5Lexists(fid, g_out.c_str(), H5P_DEFAULT) > 0) {
    auto inner = read_vec_1d_checked<double>(
        fid, g_in.c_str(), H5T_NATIVE_DOUBLE, kMaxCheckpointStrains);
    auto outer = read_vec_1d_checked<double>(
        fid, g_out.c_str(), H5T_NATIVE_DOUBLE, kMaxCheckpointStrains);
    genotype_shadows.try_emplace(patch_id, std::move(inner), std::move(outer));
  }
}

void sync_live_event_baselines(LivePatchState& st) {
  const StepEvents& ev = st.sim->step_events();
  const StepEvents& cu = st.sim->cumulative_events();
  st.last_live_birth_count = ev.divisions + cu.divisions;
  st.last_live_sos_lysis_count = ev.mortality_lysis + cu.mortality_lysis;
  st.last_live_toxin_kill_count =
      ev.mortality_colicin + ev.mortality_cdi +
      cu.mortality_colicin + cu.mortality_cdi;
  st.last_live_prophage_lytic_count =
      ev.prophage_lytic_kills + cu.prophage_lytic_kills;
  st.last_live_death_count =
      st.last_live_sos_lysis_count + st.last_live_toxin_kill_count +
      st.last_live_prophage_lytic_count;
}

void write_all_live_slots(
    hid_t fid,
    const std::string& live_root,
    const std::map<Int, LivePatchState>& live,
    Real bio_dt,
    const std::string& staging_dir,
    const std::map<Int, std::pair<std::vector<Real>, std::vector<Real>>>&
        genotype_shadows) {
  make_group(fid, live_root);
  std::vector<int64_t> live_patch_ids;
  live_patch_ids.reserve(live.size());
  size_t slot_idx = 0;
  for (const auto& [patch_id, st] : live) {
    live_patch_ids.push_back(patch_id);
    const std::string slot_path =
        std::format("{}/slot_{}", live_root, slot_idx);
    write_single_live_slot(fid, slot_path, patch_id, st, bio_dt, staging_dir,
                           genotype_shadows);
    ++slot_idx;
  }
  write_vec(fid, (live_root + "/patch_ids").c_str(), H5T_NATIVE_INT64,
            live_patch_ids);
}

[[nodiscard]] LivePatchState load_single_live_slot(
    hid_t fid,
    const std::string& slot_path,
    Int patch_id,
    SimulationConfig live_cfg,
    std::map<Int, std::pair<std::vector<Real>, std::vector<Real>>>&
        genotype_shadows) {
  LivePatchState st;
  read_live_slot_metadata(fid, slot_path, patch_id, st, genotype_shadows);

  const auto sim_bytes = read_vec_1d_checked<char>(
      fid, (slot_path + "/sim_h5_bytes").c_str(), H5T_STD_I8LE,
      kMaxCheckpointSimH5Bytes);
  // Extraction is transient rather than atomic checkpoint publication, so it
  // need not share the checkpoint directory. Using the validated system temp
  // root also permits restart from read-only checkpoint storage.
  ScopedPrivateTempDir tmp_dir(secure_temp_dir(".gutibm_l2_live_load_"));
  const std::string slot_h5 =
      (std::filesystem::path(tmp_dir.dir) / "slot.h5").string();
  write_binary_file(slot_h5, sim_bytes);

  mucin_diffusivity::apply_to_live_config(live_cfg);
  st.sim = std::make_unique<Simulation>();
  st.sim->init_from_checkpoint(live_cfg, slot_h5, "");
  sync_live_event_baselines(st);
  return st;
}

struct GenotypeStateView {
  const std::vector<Patch>& patches;
  const std::vector<StrainColicinRole>& strain_roles;
  const std::vector<Real>& pool_by_strain;
  const std::vector<Real>& pool_single_by_strain;
  const std::vector<Real>& pool_fragment_by_strain;
  const ContinuousSegmentLedger& cont_ledger;
  Real f_producer_initial = 0.0;
  Real cum_sos_lyses = 0.0;
  Real cum_colicin_kills = 0.0;
  Real max_ledger_rel_err = 0.0;
};

struct GenotypeStateTarget {
  std::vector<Patch>& patches;
  std::unique_ptr<layer2::PatchTableV2>& table_v2;
  std::string& patch_table_version;
  std::vector<StrainColicinRole>& strain_roles;
  std::vector<Real>& pool_by_strain;
  std::vector<Real>& pool_single_by_strain;
  std::vector<Real>& pool_fragment_by_strain;
  ContinuousSegmentLedger& cont_ledger;
  Real& f_producer_initial;
  Real& cum_sos_lyses;
  Real& cum_colicin_kills;
  Real& max_ledger_rel_err;
};

void write_genotype_tabulated_state(hid_t fid,
                                    const std::string& gp_root,
                                    const GenotypeStateView& view) {
  make_group(fid, gp_root);
  const size_t n_strains = view.strain_roles.size();
  write_scalar_i64(fid, (gp_root + "/n_strains").c_str(),
                   static_cast<int64_t>(n_strains));
  std::vector<int32_t> roles_i32;
  roles_i32.reserve(n_strains);
  for (const StrainColicinRole r : view.strain_roles) {
    roles_i32.push_back(static_cast<int32_t>(to_underlying(r)));
  }
  write_vec(fid, (gp_root + "/strain_roles").c_str(), H5T_NATIVE_INT32,
            roles_i32);
  write_vec(fid, (gp_root + "/pool_by_strain").c_str(), H5T_NATIVE_DOUBLE,
            view.pool_by_strain);
  write_vec(fid, (gp_root + "/pool_single_by_strain").c_str(),
            H5T_NATIVE_DOUBLE, view.pool_single_by_strain);
  write_vec(fid, (gp_root + "/pool_fragment_by_strain").c_str(),
            H5T_NATIVE_DOUBLE, view.pool_fragment_by_strain);

  std::vector<double> inner_flat;
  std::vector<double> outer_flat;
  inner_flat.reserve(view.patches.size() * n_strains);
  outer_flat.reserve(view.patches.size() * n_strains);
  for (const Patch& patch : view.patches) {
    for (size_t s = 0; s < n_strains; ++s) {
      const double in_val =
          (s < patch.n_inner_by_strain.size()) ? patch.n_inner_by_strain[s] : 0.0;
      const double out_val =
          (s < patch.n_outer_by_strain.size()) ? patch.n_outer_by_strain[s] : 0.0;
      inner_flat.push_back(in_val);
      outer_flat.push_back(out_val);
    }
  }
  write_vec(fid, (gp_root + "/n_inner_flat").c_str(), H5T_NATIVE_DOUBLE,
            inner_flat);
  write_vec(fid, (gp_root + "/n_outer_flat").c_str(), H5T_NATIVE_DOUBLE,
            outer_flat);

  write_scalar_f64(fid, (gp_root + "/f_producer_initial").c_str(),
                   view.f_producer_initial);
  write_scalar_f64(fid, (gp_root + "/cum_sos_lyses").c_str(),
                   view.cum_sos_lyses);
  write_scalar_f64(fid, (gp_root + "/cum_colicin_kills").c_str(),
                   view.cum_colicin_kills);
  write_scalar_f64(fid, (gp_root + "/max_ledger_rel_err").c_str(),
                   view.max_ledger_rel_err);
  write_scalar_f64(fid, (gp_root + "/cont_initial_cells").c_str(),
                   view.cont_ledger.initial_cells);
  write_scalar_f64(fid, (gp_root + "/cont_births").c_str(),
                   view.cont_ledger.births);
  write_scalar_f64(fid, (gp_root + "/cont_external_arrivals").c_str(),
                   view.cont_ledger.external_arrivals);
  write_scalar_f64(fid, (gp_root + "/cont_washout").c_str(),
                   view.cont_ledger.washout);
  write_scalar_f64(fid, (gp_root + "/cont_sos_lyses").c_str(),
                   view.cont_ledger.sos_lyses);
  write_scalar_f64(fid, (gp_root + "/cont_colicin_kills").c_str(),
                   view.cont_ledger.colicin_kills);
  write_scalar_f64(fid, (gp_root + "/cont_pool_exit").c_str(),
                   view.cont_ledger.pool_exit);
}

void read_genotype_tabulated_state(hid_t fid,
                                   const std::string& gp_root,
                                   const SimulationConfig& cfg,
                                   GenotypeStateTarget& dst) {
  const Layer2Config& c = cfg.layer2;
  if (c.use_patch_table_v2 && !c.patch_table_v2_path.empty()) {
    dst.table_v2 = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::load_and_verify(
            c.patch_table_v2_path, cfg.fixes.metabolism.yield_carbon,
            cfg.fixes.metabolism.acid_inhibition_enabled,
            layer2::PatchTableV2::kReferenceOxygenPresetHash, false,
            c.allow_legacy_v1_schema));
  } else {
    dst.table_v2 = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::make_reference_default_for_tests());
  }
  if (!std::isnan(c.t_unit_patch_mol_m3)) {
    const auto status = interfaces_v2::t_unit_recalibration_status_from_string(
        c.t_unit_recalibration_status);
    if (!status.has_value()) {
      throw ConfigError(
          "layer2.t_unit_patch_mol_m3 requires valid "
          "layer2.t_unit_recalibration_status");
    }
    dst.table_v2->override_t_unit_patch(c.t_unit_patch_mol_m3, *status);
  }
  if (c.colicin_enabled && !dst.table_v2->colicin_defaults().has_t_unit_patch()) {
    throw ConfigError(
        "T_unit_patch_mol_m3 and t_unit_recalibration_status must be "
        "explicitly JSON-injected when layer2.colicin_enabled=true");
  }
  dst.patch_table_version = dst.table_v2->provenance().schema_version;

  const int64_t n_strains_raw =
      read_scalar_i64(fid, (gp_root + "/n_strains").c_str());
  if (n_strains_raw < 0 ||
      static_cast<uint64_t>(n_strains_raw) > kMaxCheckpointStrains) {
    throw HDF5Error("layer2 checkpoint genotype n_strains out of bounds");
  }
  const auto n_strains = static_cast<size_t>(n_strains_raw);
  const auto roles_i32 = read_vec_1d_checked<int32_t>(
      fid, (gp_root + "/strain_roles").c_str(), H5T_NATIVE_INT32,
      kMaxCheckpointStrains);
  if (roles_i32.size() != n_strains) {
    throw HDF5Error("layer2 checkpoint genotype strain_roles length mismatch");
  }
  dst.strain_roles.clear();
  dst.strain_roles.reserve(roles_i32.size());
  for (const int32_t r : roles_i32) {
    dst.strain_roles.push_back(static_cast<StrainColicinRole>(r));
  }
  dst.pool_by_strain = read_vec_1d_checked<double>(
      fid, (gp_root + "/pool_by_strain").c_str(), H5T_NATIVE_DOUBLE,
      kMaxCheckpointStrains);
  if (dst.pool_by_strain.size() != n_strains) {
    throw HDF5Error("layer2 checkpoint genotype pool_by_strain length mismatch");
  }
  const std::string single_ds = gp_root + "/pool_single_by_strain";
  if (const std::string frag_ds = gp_root + "/pool_fragment_by_strain";
      H5Lexists(fid, single_ds.c_str(), H5P_DEFAULT) > 0 &&
      H5Lexists(fid, frag_ds.c_str(), H5P_DEFAULT) > 0) {
    dst.pool_single_by_strain = read_vec_1d_checked<double>(
        fid, single_ds.c_str(), H5T_NATIVE_DOUBLE, kMaxCheckpointStrains);
    dst.pool_fragment_by_strain = read_vec_1d_checked<double>(
        fid, frag_ds.c_str(), H5T_NATIVE_DOUBLE, kMaxCheckpointStrains);
    if (dst.pool_single_by_strain.size() != n_strains ||
        dst.pool_fragment_by_strain.size() != n_strains) {
      throw HDF5Error(
          "layer2 checkpoint genotype pool split arrays inconsistent");
    }
  } else {
    dst.pool_single_by_strain = dst.pool_by_strain;
    dst.pool_fragment_by_strain.assign(n_strains, 0.0);
  }
  if (n_strains > 0 &&
      dst.patches.size() > std::numeric_limits<size_t>::max() / n_strains) {
    throw HDF5Error("layer2 checkpoint genotype flat array size overflow");
  }
  const size_t expected_flat = dst.patches.size() * n_strains;
  const auto inner_flat = read_vec_1d_checked<double>(
      fid, (gp_root + "/n_inner_flat").c_str(), H5T_NATIVE_DOUBLE,
      expected_flat);
  const auto outer_flat = read_vec_1d_checked<double>(
      fid, (gp_root + "/n_outer_flat").c_str(), H5T_NATIVE_DOUBLE,
      expected_flat);
  if (inner_flat.size() != expected_flat ||
      outer_flat.size() != expected_flat) {
    throw HDF5Error("layer2 checkpoint genotype strain arrays inconsistent");
  }
  for (size_t i = 0; i < dst.patches.size(); ++i) {
    const auto base = static_cast<std::ptrdiff_t>(i * n_strains);
    const auto end_off = static_cast<std::ptrdiff_t>((i + 1) * n_strains);
    dst.patches[i].n_inner_by_strain.assign(inner_flat.begin() + base,
                                            inner_flat.begin() + end_off);
    dst.patches[i].n_outer_by_strain.assign(outer_flat.begin() + base,
                                            outer_flat.begin() + end_off);
  }
  dst.f_producer_initial =
      read_scalar_f64(fid, (gp_root + "/f_producer_initial").c_str());
  dst.cum_sos_lyses =
      read_scalar_f64(fid, (gp_root + "/cum_sos_lyses").c_str());
  dst.cum_colicin_kills =
      read_scalar_f64(fid, (gp_root + "/cum_colicin_kills").c_str());
  dst.max_ledger_rel_err =
      read_scalar_f64(fid, (gp_root + "/max_ledger_rel_err").c_str());
  dst.cont_ledger.initial_cells =
      read_scalar_f64(fid, (gp_root + "/cont_initial_cells").c_str());
  dst.cont_ledger.births =
      read_scalar_f64(fid, (gp_root + "/cont_births").c_str());
  dst.cont_ledger.external_arrivals =
      read_scalar_f64(fid, (gp_root + "/cont_external_arrivals").c_str());
  dst.cont_ledger.washout =
      read_scalar_f64(fid, (gp_root + "/cont_washout").c_str());
  dst.cont_ledger.sos_lyses =
      read_scalar_f64(fid, (gp_root + "/cont_sos_lyses").c_str());
  dst.cont_ledger.colicin_kills =
      read_scalar_f64(fid, (gp_root + "/cont_colicin_kills").c_str());
  dst.cont_ledger.pool_exit =
      read_scalar_f64(fid, (gp_root + "/cont_pool_exit").c_str());
}

#endif  // GUTIBM_HDF5

}  // namespace

int MucusSegment::run() {
  const auto& c = cfg_->layer2;
  const Real dt = cfg_->time.bio_dt;
  Int last_ts_step = -1;
  Int last_lin_step = -1;
  Int last_lean_step = -1;
  const bool lean_snapshot_enabled = !c.lean_snapshot_file.empty();
  LeanSnapshotOptions lean_opts;
  lean_opts.z_barrier_um = c.lean_snapshot_z_barrier_um;
  lean_opts.n_z_bins = c.lean_snapshot_n_z_bins;
  lean_opts.patch_spacing_um = c.lean_snapshot_patch_spacing_um;
  lean_opts.compression_level = c.lean_snapshot_compression_level;

  std::ofstream ts;
  if (!c.timeseries_file.empty()) {
    validate_output_file_path(c.timeseries_file);
    ts.open(c.timeseries_file, std::ios::trunc);
    if (!ts) {
      throw IOError("layer2 cannot open timeseries file: " +
                    c.timeseries_file);
    }
    ts << kTimeseriesHeader << '\n';
    emit_timeseries_row(ts);  // t=0 row
    last_ts_step = step_count_;
  }

  std::ofstream lin;
  if (!c.audit.lineage_file.empty() && !live_.empty()) {
    validate_output_file_path(c.audit.lineage_file);
    lin.open(c.audit.lineage_file, std::ios::trunc);
    if (!lin) {
      throw IOError("layer2 cannot open audit lineage file: " +
                    c.audit.lineage_file);
    }
    lin << kLiveLineageHeader << '\n';
    emit_lineage_rows(lin);  // t=0 census
    last_lin_step = step_count_;
  }

  if (lean_snapshot_enabled) {
    const bool initial_append = resumed_from_checkpoint_ || step_count_ > 0;
    if (initial_append) {
      prune_lean_microscopy_snapshots_after(
          c.lean_snapshot_file, static_cast<uint64_t>(step_count_));
    }
    write_lean_microscopy_snapshot(
        c.lean_snapshot_file, *this, static_cast<uint64_t>(step_count_),
        time_, initial_append, lean_opts);
    last_lean_step = step_count_;
  }

  if (termination_cause_ == TerminationCause::HorizonReached &&
      time_ < cfg_->time.total_time) {
    termination_cause_ = TerminationCause::IncompleteUnknown;
    termination_detail_.clear();
  }
  while (time_ < cfg_->time.total_time &&
         termination_cause_ == TerminationCause::IncompleteUnknown) {
    step(dt);
    if (c.summary_interval_steps > 0 &&
        step_count_ % c.summary_interval_steps == 0) {
      if (ts.is_open()) {
        emit_timeseries_row(ts);
        last_ts_step = step_count_;
      }
      if (lin.is_open()) {
        emit_lineage_rows(lin);
        last_lin_step = step_count_;
      }
    }
    if (lean_snapshot_enabled && c.lean_snapshot_interval_steps > 0 &&
        step_count_ % c.lean_snapshot_interval_steps == 0) {
      write_lean_microscopy_snapshot(
          c.lean_snapshot_file, *this, static_cast<uint64_t>(step_count_),
          time_, true, lean_opts);
      last_lean_step = step_count_;
    }
    if (!c.checkpoint_file.empty() && c.checkpoint_interval_steps > 0 &&
        step_count_ % c.checkpoint_interval_steps == 0) {
      write_checkpoint_now();
    }
  }
  if (termination_cause_ == TerminationCause::IncompleteUnknown &&
      time_ >= cfg_->time.total_time) {
    terminate(TerminationCause::HorizonReached, "reached configured horizon");
  }
  if (ts.is_open() && step_count_ != last_ts_step) {
    emit_timeseries_row(ts);
  }
  if (lin.is_open() && step_count_ != last_lin_step) {
    emit_lineage_rows(lin);
  }
  if (lean_snapshot_enabled && step_count_ != last_lean_step) {
    write_lean_microscopy_snapshot(
        c.lean_snapshot_file, *this, static_cast<uint64_t>(step_count_),
        time_, true, lean_opts);
  }
  if (c.checkpoint_final && !c.checkpoint_file.empty()) {
    write_checkpoint_now();
  }
  if (!c.provenance_file.empty()) {
    write_provenance(c.provenance_file);
  }
  std::cout << "layer2 segment terminated: "
            << termination_cause_name(termination_cause_) << " ("
            << termination_detail_ << ")\n";
  return termination_cause_ == TerminationCause::ClosureViolation ? 2 : 0;
}

void MucusSegment::emit_timeseries_row(std::ofstream& out) const {
  const SegmentObservables o = observables();
  out << step_count_ << ',' << time_ << ',';
  for (const auto& to : o.per_type) {
    out << to.occupancy << ',';
  }
  for (const auto& to : o.per_type) {
    out << to.n_patches << ',';
  }
  for (const auto& to : o.per_type) {
    out << to.n_halted << ',';
  }
  for (const auto& to : o.per_type) {
    out << to.mean_density_occupied << ',';
  }
  out << o.segment_mean_cfu_ml << ',' << o.segment_cfu_cm2 << ','
      << o.n_occupied_total << ',' << o.patch_cells << ',' << o.pool_cells
      << ',' << o.pool_packets << ',' << ledger_.births << ','
      << ledger_.washout_departures << ',' << ledger_.contraction_departures
      << ',' << ledger_.reseeds << ',' << ledger_.distal_losses << ','
      << ledger_.edge_departures << ',' << ledger_.external_arrivals
      << ',' << ledger_.biological_deaths << ',' << ledger_.sos_lysis_deaths
      << ',' << ledger_.toxin_kill_deaths << ',' << ledger_.pulse_washout
      << ',' << ledger_.pulse_deaths << ',' << ledger_.prophage_lytic_deaths << '\n';
}

void MucusSegment::emit_lineage_rows(std::ofstream& out) const {
  // Per-lineage census of each live patch: alive stocks plus cumulative
  // patch->pool exports, keyed by founder lineage_id. This is the
  // lineage-resolved readout the Layer-1 reference comparison uses.
  for (const auto& [id, st] : live_) {
    std::unordered_map<TagID, Int> alive;
    for (const auto& a : st.sim->agents()) {
      if (a.state != PhenoState::DEAD) ++alive[a.genome.lineage_id];
    }
    std::vector<TagID> keys;
    keys.reserve(alive.size() + st.emigrants_by_lineage.size());
    for (const auto& [lin, n] : alive) {
      (void)n;
      keys.push_back(lin);
    }
    for (const auto& [lin, n] : st.emigrants_by_lineage) {
      (void)n;
      if (!alive.contains(lin)) keys.push_back(lin);
    }
    std::ranges::sort(keys);
    for (const TagID lin : keys) {
      const Int n_alive = alive.contains(lin) ? alive.at(lin) : 0;
      const Int n_em = st.emigrants_by_lineage.contains(lin)
                           ? st.emigrants_by_lineage.at(lin)
                           : 0;
      out << step_count_ << ',' << time_ << ',' << id << ',' << lin << ','
          << n_alive << ',' << n_em << '\n';
    }
  }
}

void MucusSegment::write_provenance(const std::string& path) const {
  validate_output_file_path(path);
  std::ofstream out(path, std::ios::trunc);
  if (!out) {
    throw IOError("layer2 cannot open provenance file: " + path);
  }
  const auto& c = cfg_->layer2;
  const SegmentObservables o = observables();
  out << "{\n";
  out << "  \"spec\": \"spec13_phase1_layer2\",\n";
  out << "  \"seed\": " << cfg_->seed << ",\n";
  out << "  \"bio_dt_s\": " << cfg_->time.bio_dt << ",\n";
  out << "  \"steps\": " << step_count_ << ",\n";
  out << "  \"time_s\": " << time_ << ",\n";
  out << "  \"n_patches\": " << c.n_patches << ",\n";
  out << "  \"patch_volume_mL\": " << patch_volume_mL() << ",\n";
  out << "  \"contraction_rate_per_min\": " << c.contraction_rate_per_min
      << ",\n";
  out << "  \"agent_loss_fraction\": " << c.agent_loss_fraction << ",\n";
  out << "  \"transit_half_life_s\": " << c.transit_half_life_s << ",\n";
  out << "  \"reattach_prob_per_transit\": " << c.reattach_prob_per_transit
      << ",\n";
  out << "  \"establish_prob_single\": " << c.establish_prob_single << ",\n";
  out << "  \"establish_ratio\": " << c.establish_ratio << ",\n";
  out << "  \"mucus_accessibility\": " << c.mucus_accessibility << ",\n";
  out << "  \"inner_penetration\": " << c.inner_penetration << ",\n";
  out << "  \"outer_retention\": " << c.outer_retention << ",\n";
  out << "  \"lattice_enabled\": " << (c.lattice_enabled ? "true" : "false") << ",\n";
  out << "  \"genotype_aware_tabulated\": "
      << (genotype_tabulated_active_ ? "true" : "false") << ",\n";
  out << "  \"mucin_diffusivity_model\": \"layer23_mw_charge_v1\",\n";
  write_live_physics_json(out, c);
  out << R"(  "termination_cause": ")"
      << termination_cause_name(termination_cause_) << "\",\n";
  out << R"(  "termination_detail": ")"
      << json_escape(termination_detail_) << "\",\n";
  out << "  \"ledger_closed\": " << (ledger_closed() ? "true" : "false")
      << ",\n";
  out << R"(  "ledger": {"initial": )" << ledger_.initial_cells
      << ", \"births\": " << ledger_.births
      << ", \"washout\": " << ledger_.washout_departures
      << ", \"contraction\": " << ledger_.contraction_departures
      << ", \"edge\": " << ledger_.edge_departures
      << ", \"reseeds\": " << ledger_.reseeds
      << ", \"distal\": " << ledger_.distal_losses
      << ", \"external\": " << ledger_.external_arrivals
      << ", \"deaths\": " << ledger_.biological_deaths
      << ", \"biological_deaths\": " << ledger_.biological_deaths
      << ", \"sos_lysis_deaths\": " << ledger_.sos_lysis_deaths
      << ", \"toxin_kill_deaths\": " << ledger_.toxin_kill_deaths
      << ", \"prophage_lytic_deaths\": " << ledger_.prophage_lytic_deaths
      << ", \"pulse_washout\": " << ledger_.pulse_washout
      << ", \"pulse_deaths\": " << ledger_.pulse_deaths << "},\n";
  write_pulses_json(out, c.pulses, pulse_events_);
  if (live_.size() == 1) {
    const auto& [id, st] = *live_.begin();
    out << R"(  "audit_live": {"patch": )" << id
        << R"(, "live_seed": )" << st.live_seed;
    write_layer1_mechanism_provenance_json(out, st.sim->config());
    out << "},\n";
  }
  out << "  \"audit_live_patches\": [";
  {
    size_t i = 0;
    for (const auto& [id, st] : live_) {
      if (i++ > 0) out << ", ";
      const auto& live_cfg = st.sim->config();
      out << R"({"patch": )" << id
          << R"(, "live_seed": )" << st.live_seed;
      write_layer1_mechanism_provenance_json(out, live_cfg);
      out << "}";
    }
  }
  out << "],\n";
  out << "  \"halted_patches\": [";
  for (size_t i = 0; i < halted_patches_.size(); ++i) {
    const auto& h = halted_patches_[i];
    if (i > 0) out << ", ";
    out << R"({"patch_id": )" << h.patch_id
        << R"(, "status": ")" << patch_status_name(h.status) << "\""
        << R"(, "halt_step": )" << h.halt_step
        << R"(, "halt_time_s": )" << h.halt_time_s << '}';
  }
  out << "],\n";
  out << "  \"occupancy\": {";
  for (Int t = 0; t < kPatchTypeCount; ++t) {
    const auto& to = o.per_type[t];
    if (t > 0) out << ", ";
    out << '\"' << patch_type_name(static_cast<PatchType>(t))
        << R"(": {"patches": )" << to.n_patches
        << R"(, "occupied": )" << to.n_occupied
        << R"(, "halted": )" << to.n_halted
        << R"(, "occ": )" << to.occupancy
        << R"(, "density_occupied_cfu_ml": )" << to.mean_density_occupied
        << '}';
  }
  out << "},\n";
  out << "  \"segment_mean_cfu_ml\": " << o.segment_mean_cfu_ml << ",\n";
  out << "  \"segment_cfu_cm2\": " << o.segment_cfu_cm2 << ",\n";
  out << "  \"audit_records\": [";
  for (size_t i = 0; i < audit_records_.size(); ++i) {
    const auto& r = audit_records_[i];
    if (i > 0) out << ", ";
    out << "{\"time\": " << r.time << ", \"patch\": " << r.patch_id
        << ", \"n_live\": " << r.n_live << ", \"n_shadow\": " << r.n_shadow
        << ", \"rel_diff\": " << r.rel_diff << '}';
  }
  out << "]\n}\n";
}

void MucusSegment::write_checkpoint_now() const {
  write_checkpoint(cfg_->layer2.checkpoint_file);
}

void MucusSegment::write_checkpoint(const std::string& path) const {
  write_checkpoint_group(path, "", true);
}

void MucusSegment::write_checkpoint_group(const std::string& path,
                                          const std::string& prefix,
                                          bool truncate) const {
#ifndef GUTIBM_HDF5
  (void)path;
  (void)prefix;
  (void)truncate;
  throw ConfigError("layer2 checkpoint requires a GUTIBM_HDF5 build");
#else
  validate_output_file_path(path);
  const std::string staging_dir = parent_dir_for_staging(path);

  if (truncate) {
    ScopedStagingFile staged(staging_dir, ".gutibm_l2_ckpt_");
    {
      const hid_t fid = H5Fcreate(staged.path.c_str(), H5F_ACC_TRUNC,
                                  H5P_DEFAULT, H5P_DEFAULT);
      if (fid < 0) {
        throw HDF5Error("cannot create staged layer2 checkpoint: " +
                        staged.path);
      }
      const FileGuard guard{fid};
      write_state(fid, prefix, staging_dir);
    }
    std::error_code rename_ec;
    std::filesystem::rename(staged.path, path, rename_ec);
    if (rename_ec) {
      throw HDF5Error("cannot publish layer2 checkpoint '" + path +
                      "': " + rename_ec.message());
    }
    staged.committed = true;
    return;
  }

  const hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  if (fid < 0) {
    throw HDF5Error("cannot open layer2 checkpoint for write: " + path);
  }
  const FileGuard guard{fid};
  write_state(fid, prefix, staging_dir);
#endif  // GUTIBM_HDF5
}

#ifdef GUTIBM_HDF5
void MucusSegment::write_state(hid_t fid,
                               const std::string& prefix,
                               const std::string& staging_dir) const {
  const auto p = [&prefix](const char* leaf) {
    return prefix + leaf;
  };

  std::vector<std::vector<char>> patch_blobs(patches_.size());
  std::vector<int64_t> patch_counts(patches_.size());
  std::vector<int64_t> patch_ids(patches_.size());
  std::vector<int32_t> patch_types(patches_.size());
  std::vector<int32_t> patch_status(patches_.size());
  std::vector<int32_t> patch_live(patches_.size());
  std::vector<int64_t> patch_ix(patches_.size());
  std::vector<int64_t> patch_iy(patches_.size());
  std::vector<int64_t> patch_baseline(patches_.size());
  std::vector<int64_t> patch_next_tag(patches_.size());
  std::vector<double> patch_bloom_since(patches_.size());
  std::vector<std::string> patch_rng(patches_.size());
  std::vector<int64_t> patch_offsets(patches_.size() + 1, 0);
  for (size_t i = 0; i < patches_.size(); ++i) {
    const Patch& patch = patches_[i];
    agent_transfer_serialize(patch.colonists, patch_blobs[i]);
    patch_counts[i] = static_cast<int64_t>(patch.colonists.size());
    patch_ids[i] = patch.id;
    patch_types[i] = static_cast<int32_t>(to_underlying(patch.type));
    patch_status[i] = static_cast<int32_t>(to_underlying(patch.status));
    patch_live[i] = patch.live ? 1 : 0;
    patch_ix[i] = patch.ix;
    patch_iy[i] = patch.iy;
    patch_baseline[i] = patch.baseline_count;
    patch_next_tag[i] = static_cast<int64_t>(patch.next_cell_tag);
    patch_bloom_since[i] = static_cast<double>(patch.bloom_excess_since);
    patch_rng[i] = rng_to_string(patch.rng);
    patch_offsets[i + 1] =
        patch_offsets[i] + static_cast<int64_t>(patch_blobs[i].size());
  }
  std::vector<char> patch_blob;
  for (const auto& blob : patch_blobs) {
    patch_blob.insert(patch_blob.end(), blob.begin(), blob.end());
  }

  const size_t n_packets = pool_.size();
  std::vector<std::vector<char>> packet_blobs(n_packets);
  std::vector<int64_t> packet_counts(n_packets);
  std::vector<int64_t> packet_ids(n_packets);
  std::vector<int32_t> packet_kinds(n_packets);
  std::vector<double> packet_times(n_packets);
  std::vector<std::string> packet_rng(n_packets);
  std::vector<int64_t> packet_offsets(n_packets + 1, 0);
  std::vector<char> packet_blob;
  {
    size_t i = 0;
    for (const auto& packet : pool_) {
      agent_transfer_serialize(packet.cells, packet_blobs[i]);
      packet_counts[i] = static_cast<int64_t>(packet.cells.size());
      packet_ids[i] = static_cast<int64_t>(packet.id);
      packet_kinds[i] = static_cast<int32_t>(to_underlying(packet.kind));
      packet_times[i] = static_cast<double>(packet.entry_time);
      packet_rng[i] = rng_to_string(packet.rng);
      packet_offsets[i + 1] =
          packet_offsets[i] + static_cast<int64_t>(packet_blobs[i].size());
      packet_blob.insert(packet_blob.end(), packet_blobs[i].begin(),
                         packet_blobs[i].end());
      ++i;
    }
  }

  make_group(fid, p("/ledger"));
  make_group(fid, p("/patches"));
  make_group(fid, p("/pool"));
  make_group(fid, p("/audit"));
  make_group(fid, p("/streams"));
  make_group(fid, p("/mean_window"));
  make_group(fid, p("/pulses"));

  write_scalar_i64(fid, p("/format_version").c_str(), 1);
  write_scalar_f64(fid, p("/time").c_str(), static_cast<double>(time_));
  write_scalar_i64(fid, p("/step_count").c_str(),
                   static_cast<int64_t>(step_count_));
  write_scalar_i64(fid, p("/seed").c_str(),
                   static_cast<int64_t>(cfg_->seed));
  write_scalar_i64(fid, p("/next_tag").c_str(),
                   static_cast<int64_t>(next_tag_));
  write_scalar_i64(fid, p("/next_packet_id").c_str(),
                   static_cast<int64_t>(next_packet_id_));
  write_scalar_f64(fid, p("/audit_next_time").c_str(),
                   static_cast<double>(audit_next_time_));
  write_scalar_i64(fid, p("/termination_cause").c_str(),
                   static_cast<int64_t>(to_underlying(termination_cause_)));
  write_str_vec(fid, p("/termination_detail").c_str(), {termination_detail_});

  write_scalar_i64(fid, p("/ledger/initial_cells").c_str(),
                   ledger_.initial_cells);
  write_scalar_i64(fid, p("/ledger/births").c_str(), ledger_.births);
  write_scalar_i64(fid, p("/ledger/washout_departures").c_str(),
                   ledger_.washout_departures);
  write_scalar_i64(fid, p("/ledger/contraction_departures").c_str(),
                   ledger_.contraction_departures);
  write_scalar_i64(fid, p("/ledger/edge_departures").c_str(),
                   ledger_.edge_departures);
  write_scalar_i64(fid, p("/ledger/reseeds").c_str(), ledger_.reseeds);
  write_scalar_i64(fid, p("/ledger/distal_losses").c_str(),
                   ledger_.distal_losses);
  write_scalar_i64(fid, p("/ledger/external_arrivals").c_str(),
                   ledger_.external_arrivals);
  write_scalar_i64(fid, p("/ledger/biological_deaths").c_str(),
                   ledger_.biological_deaths);
  write_scalar_i64(fid, p("/ledger/sos_lysis_deaths").c_str(),
                   ledger_.sos_lysis_deaths);
  write_scalar_i64(fid, p("/ledger/toxin_kill_deaths").c_str(),
                   ledger_.toxin_kill_deaths);
  write_scalar_i64(fid, p("/ledger/prophage_lytic_deaths").c_str(),
                   ledger_.prophage_lytic_deaths);
  write_scalar_f64(fid, p("/ledger/pulse_washout").c_str(),
                   ledger_.pulse_washout);
  write_scalar_f64(fid, p("/ledger/pulse_deaths").c_str(),
                   ledger_.pulse_deaths);

  write_vec(fid, p("/patches/id").c_str(), H5T_NATIVE_INT64, patch_ids);
  write_vec(fid, p("/patches/type").c_str(), H5T_NATIVE_INT32,
            patch_types);
  write_vec(fid, p("/patches/status").c_str(), H5T_NATIVE_INT32,
            patch_status);
  write_vec(fid, p("/patches/live").c_str(), H5T_NATIVE_INT32, patch_live);
  write_vec(fid, p("/patches/ix").c_str(), H5T_NATIVE_INT64, patch_ix);
  write_vec(fid, p("/patches/iy").c_str(), H5T_NATIVE_INT64, patch_iy);
  write_vec(fid, p("/patches/baseline_count").c_str(), H5T_NATIVE_INT64,
            patch_baseline);
  write_vec(fid, p("/patches/next_cell_tag").c_str(), H5T_NATIVE_INT64,
            patch_next_tag);
  write_vec(fid, p("/patches/bloom_excess_since").c_str(),
            H5T_NATIVE_DOUBLE, patch_bloom_since);
  write_vec(fid, p("/patches/colonist_counts").c_str(), H5T_NATIVE_INT64,
            patch_counts);
  write_vec(fid, p("/patches/colonist_offsets").c_str(), H5T_NATIVE_INT64,
            patch_offsets);
  write_vec(fid, p("/patches/colonists").c_str(), H5T_STD_I8LE,
            patch_blob);
  write_str_vec(fid, p("/patches/rng_state").c_str(), patch_rng);

  write_vec(fid, p("/pool/packet_id").c_str(), H5T_NATIVE_INT64,
            packet_ids);
  write_vec(fid, p("/pool/kind").c_str(), H5T_NATIVE_INT32, packet_kinds);
  write_vec(fid, p("/pool/entry_time").c_str(), H5T_NATIVE_DOUBLE,
            packet_times);
  write_vec(fid, p("/pool/cell_counts").c_str(), H5T_NATIVE_INT64,
            packet_counts);
  write_vec(fid, p("/pool/blob_offsets").c_str(), H5T_NATIVE_INT64,
            packet_offsets);
  write_vec(fid, p("/pool/cells").c_str(), H5T_STD_I8LE, packet_blob);
  write_str_vec(fid, p("/pool/rng_state").c_str(), packet_rng);

  write_str_vec(fid, p("/streams/state").c_str(),
                {rng_to_string(contraction_stream_),
                 rng_to_string(init_stream_)});

  {
    std::vector<double> audit_time;
    std::vector<int64_t> audit_patch;
    std::vector<int64_t> audit_live;
    std::vector<int64_t> audit_shadow;
    std::vector<double> audit_rel;
    for (const auto& r : audit_records_) {
      audit_time.push_back(static_cast<double>(r.time));
      audit_patch.push_back(r.patch_id);
      audit_live.push_back(r.n_live);
      audit_shadow.push_back(r.n_shadow);
      audit_rel.push_back(static_cast<double>(r.rel_diff));
    }
    write_vec(fid, p("/audit/time").c_str(), H5T_NATIVE_DOUBLE,
              audit_time);
    write_vec(fid, p("/audit/patch").c_str(), H5T_NATIVE_INT64,
              audit_patch);
    write_vec(fid, p("/audit/n_live").c_str(), H5T_NATIVE_INT64,
              audit_live);
    write_vec(fid, p("/audit/n_shadow").c_str(), H5T_NATIVE_INT64,
              audit_shadow);
    write_vec(fid, p("/audit/rel_diff").c_str(), H5T_NATIVE_DOUBLE,
              audit_rel);
  }

  std::vector<double> win_time;
  std::vector<double> win_value;
  for (const auto& [t, v] : mean_window_) {
    win_time.push_back(static_cast<double>(t));
    win_value.push_back(static_cast<double>(v));
  }
  write_vec(fid, p("/mean_window/time").c_str(), H5T_NATIVE_DOUBLE,
            win_time);
  write_vec(fid, p("/mean_window/value").c_str(), H5T_NATIVE_DOUBLE,
            win_value);

  std::vector<int32_t> pulse_fired_i32;
  pulse_fired_i32.reserve(pulse_fired_.size());
  for (const bool fired : pulse_fired_) {
    pulse_fired_i32.push_back(fired ? 1 : 0);
  }
  write_vec(fid, p("/pulses/fired").c_str(), H5T_NATIVE_INT32,
            pulse_fired_i32);

  std::vector<int64_t> ev_index;
  std::vector<int64_t> ev_step;
  std::vector<double> ev_time;
  std::vector<double> ev_washed;
  std::vector<double> ev_killed;
  std::vector<int64_t> ev_patches;
  ev_index.reserve(pulse_events_.size());
  ev_step.reserve(pulse_events_.size());
  ev_time.reserve(pulse_events_.size());
  ev_washed.reserve(pulse_events_.size());
  ev_killed.reserve(pulse_events_.size());
  ev_patches.reserve(pulse_events_.size());
  for (const auto& ev : pulse_events_) {
    ev_index.push_back(ev.pulse_index);
    ev_step.push_back(ev.step);
    ev_time.push_back(static_cast<double>(ev.time_s));
    ev_washed.push_back(ev.washed_out);
    ev_killed.push_back(ev.killed);
    ev_patches.push_back(ev.patches_affected);
  }
  write_vec(fid, p("/pulses/event_index").c_str(), H5T_NATIVE_INT64, ev_index);
  write_vec(fid, p("/pulses/event_step").c_str(), H5T_NATIVE_INT64, ev_step);
  write_vec(fid, p("/pulses/event_time_s").c_str(), H5T_NATIVE_DOUBLE, ev_time);
  write_vec(fid, p("/pulses/event_washed_out").c_str(), H5T_NATIVE_DOUBLE,
            ev_washed);
  write_vec(fid, p("/pulses/event_killed").c_str(), H5T_NATIVE_DOUBLE,
            ev_killed);
  write_vec(fid, p("/pulses/event_patches_affected").c_str(), H5T_NATIVE_INT64,
            ev_patches);

  if (!live_.empty()) {
    write_all_live_slots(fid, p("/live_slots"), live_, cfg_->time.bio_dt,
                         staging_dir, live_genotype_shadows_);
  }

  if (genotype_tabulated_active_) {
    const GenotypeStateView view{
        patches_,          strain_roles_,      pool_by_strain_,
        pool_single_by_strain_, pool_fragment_by_strain_,
        cont_ledger_,      f_producer_initial_, cum_sos_lyses_,
        cum_colicin_kills_, max_ledger_rel_err_};
    write_genotype_tabulated_state(fid, p("/genotype_state"), view);
  }
}
#endif  // GUTIBM_HDF5

void MucusSegment::init_from_checkpoint(const SimulationConfig& cfg,
                                        const std::string& h5_file) {
  init_from_checkpoint_group(cfg, h5_file, "");
}

void MucusSegment::init_from_checkpoint_group(
    const SimulationConfig& cfg, const std::string& h5_file,
    const std::string& prefix) {
#ifndef GUTIBM_HDF5
  (void)cfg;
  (void)h5_file;
  (void)prefix;
  throw ConfigError("layer2 checkpoint requires a GUTIBM_HDF5 build");
#else
  validate_input_file_path(h5_file);
  cfg_ = &cfg;
  validate_config();
  table_ = std::make_unique<PatchTable>();

  hid_t fid = H5Fopen(h5_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  if (fid < 0) {
    throw HDF5Error("cannot open layer2 checkpoint: " + h5_file);
  }
  const FileGuard guard{fid};

  read_state(fid, prefix);
  resumed_from_checkpoint_ = true;
#endif  // GUTIBM_HDF5
}

#ifdef GUTIBM_HDF5
void MucusSegment::read_checkpoint_header(hid_t fid,
                                          const std::string& prefix) {
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };

  if (const int64_t version =
          read_scalar_i64(fid, gp("/format_version").c_str());
      version != 1) {
    throw HDF5Error(std::format(
        "unsupported layer2 checkpoint format_version {}", version));
  }
  if (read_scalar_i64(fid, gp("/seed").c_str()) !=
      static_cast<int64_t>(cfg_->seed)) {
    throw ConfigError(
        "layer2 checkpoint seed does not match configured seed");
  }
  time_ = static_cast<Real>(read_scalar_f64(fid, gp("/time").c_str()));
  step_count_ =
      static_cast<Int>(read_scalar_i64(fid, gp("/step_count").c_str()));
  next_tag_ =
      static_cast<TagID>(read_scalar_i64(fid, gp("/next_tag").c_str()));
  next_packet_id_ = static_cast<uint64_t>(
      read_scalar_i64(fid, gp("/next_packet_id").c_str()));
  audit_next_time_ = static_cast<Real>(
      read_scalar_f64(fid, gp("/audit_next_time").c_str()));
  const int64_t raw_cause = read_scalar_i64_opt(
      fid, gp("/termination_cause"),
      static_cast<int64_t>(to_underlying(TerminationCause::IncompleteUnknown)));
  if (raw_cause < static_cast<int64_t>(to_underlying(TerminationCause::HorizonReached)) ||
      raw_cause > static_cast<int64_t>(to_underlying(TerminationCause::AuditDivergence))) {
    throw HDF5Error("layer2 checkpoint termination_cause out of range");
  }
  termination_cause_ = static_cast<TerminationCause>(raw_cause);
  if (const std::string detail_ds = gp("/termination_detail");
      H5Lexists(fid, detail_ds.c_str(), H5P_DEFAULT) > 0) {
    const auto details = read_str_vec(fid, detail_ds.c_str());
    termination_detail_ = details.empty() ? std::string{} : details.front();
  } else {
    termination_detail_.clear();
  }

  ledger_.initial_cells =
      read_scalar_i64(fid, gp("/ledger/initial_cells").c_str());
  ledger_.births = read_scalar_i64(fid, gp("/ledger/births").c_str());
  ledger_.washout_departures =
      read_scalar_i64(fid, gp("/ledger/washout_departures").c_str());
  ledger_.contraction_departures =
      read_scalar_i64(fid, gp("/ledger/contraction_departures").c_str());
  ledger_.edge_departures =
      read_scalar_i64_opt(fid, gp("/ledger/edge_departures"), 0);
  ledger_.reseeds = read_scalar_i64(fid, gp("/ledger/reseeds").c_str());
  ledger_.distal_losses =
      read_scalar_i64(fid, gp("/ledger/distal_losses").c_str());
  ledger_.external_arrivals =
      read_scalar_i64_opt(fid, gp("/ledger/external_arrivals"), 0);
  ledger_.biological_deaths =
      read_scalar_i64_opt(fid, gp("/ledger/biological_deaths"), 0);
  ledger_.sos_lysis_deaths =
      read_scalar_i64_opt(fid, gp("/ledger/sos_lysis_deaths"), 0);
  ledger_.toxin_kill_deaths =
      read_scalar_i64_opt(fid, gp("/ledger/toxin_kill_deaths"), 0);
  ledger_.prophage_lytic_deaths =
      read_scalar_i64_opt(fid, gp("/ledger/prophage_lytic_deaths"), 0);
  ledger_.pulse_washout =
      read_scalar_f64_opt(fid, gp("/ledger/pulse_washout"), 0.0);
  ledger_.pulse_deaths =
      read_scalar_f64_opt(fid, gp("/ledger/pulse_deaths"), 0.0);
}

void MucusSegment::read_checkpoint_patches(hid_t fid,
                                           const std::string& prefix) {
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };
  const auto patch_ids = read_vec<int64_t>(
      fid, gp("/patches/id").c_str(), H5T_NATIVE_INT64);
  const auto patch_types = read_vec<int32_t>(
      fid, gp("/patches/type").c_str(), H5T_NATIVE_INT32);
  const auto patch_status = read_vec<int32_t>(
      fid, gp("/patches/status").c_str(), H5T_NATIVE_INT32);
  const auto patch_baseline = read_vec<int64_t>(
      fid, gp("/patches/baseline_count").c_str(), H5T_NATIVE_INT64);
  const auto patch_next_tag = read_vec<int64_t>(
      fid, gp("/patches/next_cell_tag").c_str(), H5T_NATIVE_INT64);
  const auto patch_bloom = read_vec<double>(
      fid, gp("/patches/bloom_excess_since").c_str(), H5T_NATIVE_DOUBLE);
  const auto patch_counts = read_vec<int64_t>(
      fid, gp("/patches/colonist_counts").c_str(), H5T_NATIVE_INT64);
  const auto patch_offsets = read_vec<int64_t>(
      fid, gp("/patches/colonist_offsets").c_str(), H5T_NATIVE_INT64);
  const auto patch_blob = read_vec<char>(
      fid, gp("/patches/colonists").c_str(), H5T_STD_I8LE);
  const auto patch_rng = read_str_vec(fid, gp("/patches/rng_state").c_str());

  const bool has_patch_live =
      H5Lexists(fid, gp("/patches/live").c_str(), H5P_DEFAULT) > 0;
  const bool has_patch_coords =
      H5Lexists(fid, gp("/patches/ix").c_str(), H5P_DEFAULT) > 0 &&
      H5Lexists(fid, gp("/patches/iy").c_str(), H5P_DEFAULT) > 0;
  const std::vector<int32_t> patch_live =
      has_patch_live
          ? read_vec<int32_t>(fid, gp("/patches/live").c_str(), H5T_NATIVE_INT32)
          : std::vector<int32_t>{};
  const std::vector<int64_t> patch_ix =
      has_patch_coords
          ? read_vec<int64_t>(fid, gp("/patches/ix").c_str(), H5T_NATIVE_INT64)
          : std::vector<int64_t>{};
  const std::vector<int64_t> patch_iy =
      has_patch_coords
          ? read_vec<int64_t>(fid, gp("/patches/iy").c_str(), H5T_NATIVE_INT64)
          : std::vector<int64_t>{};

  if (patch_ids.size() != static_cast<size_t>(cfg_->layer2.n_patches)) {
    throw HDF5Error(
        "layer2 checkpoint patch count does not match configured n_patches");
  }
  live_.clear();
  live_genotype_shadows_.clear();
  audit_records_.clear();
  mean_window_.clear();
  patches_.clear();
  patches_.resize(patch_ids.size());
  for (size_t i = 0; i < patch_ids.size(); ++i) {
    Patch& p = patches_[i];
    p.id = static_cast<Int>(patch_ids[i]);
    p.type = static_cast<PatchType>(patch_types[i]);
    p.status = static_cast<PatchStatus>(patch_status[i]);
    p.live = (i < patch_live.size()) && (patch_live[i] != 0);
    p.ix = (i < patch_ix.size()) ? static_cast<Int>(patch_ix[i]) : 0;
    p.iy = (i < patch_iy.size()) ? static_cast<Int>(patch_iy[i]) : 0;
    p.baseline_count = patch_baseline[i];
    p.next_cell_tag = static_cast<TagID>(patch_next_tag[i]);
    p.bloom_excess_since = static_cast<Real>(patch_bloom[i]);
    rng_from_string(patch_rng[i].c_str(), p.rng);
    const auto lo = static_cast<size_t>(patch_offsets[i]);
    const auto hi = static_cast<size_t>(patch_offsets[i + 1]);
    if (hi > lo) {
      const std::vector<char> slice(patch_blob.begin() + lo,
                                    patch_blob.begin() + hi);
      p.colonists = agent_transfer_deserialize(slice);
      if (p.colonists.size() !=
          static_cast<size_t>(patch_counts[i])) {
        throw HDF5Error("layer2 checkpoint patch colonist count mismatch");
      }
    }
  }
  apply_focal_active_mask();
  order_.resize(patches_.size());
  std::iota(order_.begin(), order_.end(), 0);
}

void MucusSegment::read_checkpoint_pool(hid_t fid, const std::string& prefix) {
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };
  const auto packet_ids = read_vec<int64_t>(fid, gp("/pool/packet_id").c_str(),
                                            H5T_NATIVE_INT64);
  const auto packet_kinds = read_vec<int32_t>(
      fid, gp("/pool/kind").c_str(), H5T_NATIVE_INT32);
  const auto packet_times = read_vec<double>(
      fid, gp("/pool/entry_time").c_str(), H5T_NATIVE_DOUBLE);
  const auto packet_counts = read_vec<int64_t>(
      fid, gp("/pool/cell_counts").c_str(), H5T_NATIVE_INT64);
  const auto packet_offsets = read_vec<int64_t>(
      fid, gp("/pool/blob_offsets").c_str(), H5T_NATIVE_INT64);
  const auto packet_blob = read_vec<char>(fid, gp("/pool/cells").c_str(),
                                        H5T_STD_I8LE);
  const auto packet_rng = read_str_vec(fid, gp("/pool/rng_state").c_str());

  pool_.clear();
  for (size_t i = 0; i < packet_ids.size(); ++i) {
    LuminalPacket packet;
    packet.id = static_cast<uint64_t>(packet_ids[i]);
    packet.kind = static_cast<PacketKind>(packet_kinds[i]);
    packet.entry_time = static_cast<Real>(packet_times[i]);
    rng_from_string(packet_rng[i].c_str(), packet.rng);
    const auto lo = static_cast<size_t>(packet_offsets[i]);
    if (const auto hi = static_cast<size_t>(packet_offsets[i + 1]); hi > lo) {
      const std::vector<char> slice(packet_blob.begin() + lo,
                                    packet_blob.begin() + hi);
      packet.cells = agent_transfer_deserialize(slice);
      if (packet.cells.size() !=
          static_cast<size_t>(packet_counts[i])) {
        throw HDF5Error("layer2 checkpoint packet cell count mismatch");
      }
    }
    pool_.push_back(std::move(packet));
  }
}

void MucusSegment::read_checkpoint_history(hid_t fid,
                                           const std::string& prefix) {
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };
  if (const auto streams = read_str_vec(fid, gp("/streams/state").c_str());
      streams.size() == 2) {
    rng_from_string(streams[0].c_str(), contraction_stream_);
    rng_from_string(streams[1].c_str(), init_stream_);
  }

  const auto audit_time = read_vec<double>(fid, gp("/audit/time").c_str(),
                                           H5T_NATIVE_DOUBLE);
  const auto audit_patch = read_vec<int64_t>(
      fid, gp("/audit/patch").c_str(), H5T_NATIVE_INT64);
  const auto audit_live = read_vec<int64_t>(
      fid, gp("/audit/n_live").c_str(), H5T_NATIVE_INT64);
  const auto audit_shadow = read_vec<int64_t>(
      fid, gp("/audit/n_shadow").c_str(), H5T_NATIVE_INT64);
  const auto audit_rel = read_vec<double>(
      fid, gp("/audit/rel_diff").c_str(), H5T_NATIVE_DOUBLE);
  for (size_t i = 0; i < audit_time.size(); ++i) {
    audit_records_.emplace_back(static_cast<Real>(audit_time[i]),
                                static_cast<Int>(audit_patch[i]),
                                static_cast<Int>(audit_live[i]),
                                static_cast<Int>(audit_shadow[i]),
                                static_cast<Real>(audit_rel[i]));
  }

  const auto win_time = read_vec<double>(
      fid, gp("/mean_window/time").c_str(), H5T_NATIVE_DOUBLE);
  const auto win_value = read_vec<double>(
      fid, gp("/mean_window/value").c_str(), H5T_NATIVE_DOUBLE);
  for (size_t i = 0; i < win_time.size(); ++i) {
    mean_window_.emplace_back(static_cast<Real>(win_time[i]),
                              static_cast<Real>(win_value[i]));
  }
}

void MucusSegment::read_checkpoint_pulses(hid_t fid, const std::string& prefix) {
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };
  pulse_fired_.assign(cfg_->layer2.pulses.size(), false);
  pulse_events_.clear();
  if (H5Lexists(fid, gp("/pulses").c_str(), H5P_DEFAULT) <= 0) return;
  if (H5Lexists(fid, gp("/pulses/fired").c_str(), H5P_DEFAULT) > 0) {
    const auto fired_i32 = read_vec<int32_t>(
        fid, gp("/pulses/fired").c_str(), H5T_NATIVE_INT32);
    const size_t n_copy = std::min(fired_i32.size(), pulse_fired_.size());
    for (size_t i = 0; i < n_copy; ++i) {
      pulse_fired_[i] = (fired_i32[i] != 0);
    }
  }
  if (H5Lexists(fid, gp("/pulses/event_index").c_str(), H5P_DEFAULT) <= 0) {
    return;
  }
  const auto ev_index = read_vec<int64_t>(
      fid, gp("/pulses/event_index").c_str(), H5T_NATIVE_INT64);
  const auto ev_step = read_vec<int64_t>(
      fid, gp("/pulses/event_step").c_str(), H5T_NATIVE_INT64);
  const auto ev_time = read_vec<double>(
      fid, gp("/pulses/event_time_s").c_str(), H5T_NATIVE_DOUBLE);
  const auto ev_washed = read_vec<double>(
      fid, gp("/pulses/event_washed_out").c_str(), H5T_NATIVE_DOUBLE);
  const auto ev_killed = read_vec<double>(
      fid, gp("/pulses/event_killed").c_str(), H5T_NATIVE_DOUBLE);
  const auto ev_patches = read_vec<int64_t>(
      fid, gp("/pulses/event_patches_affected").c_str(), H5T_NATIVE_INT64);
  const size_t n_ev = ev_index.size();
  if (ev_step.size() != n_ev || ev_time.size() != n_ev ||
      ev_washed.size() != n_ev || ev_killed.size() != n_ev ||
      ev_patches.size() != n_ev) {
    throw HDF5Error("layer2 checkpoint pulse event arrays inconsistent");
  }
  pulse_events_.reserve(n_ev);
  for (size_t i = 0; i < n_ev; ++i) {
    pulse_events_.emplace_back(static_cast<Int>(ev_index[i]),
                               static_cast<Int>(ev_step[i]),
                               static_cast<Real>(ev_time[i]),
                               ev_washed[i],
                               ev_killed[i],
                               static_cast<Int>(ev_patches[i]));
  }
}

void MucusSegment::read_state(hid_t fid,
                              const std::string& prefix) {
  read_checkpoint_header(fid, prefix);
  read_checkpoint_patches(fid, prefix);
  const auto gp = [&prefix](const char* leaf) {
    return prefix + leaf;
  };

  read_checkpoint_pool(fid, prefix);

  read_checkpoint_history(fid, prefix);

  read_checkpoint_pulses(fid, prefix);

  const auto live_indices = cfg_->layer2.audit.resolved_patch_indices();
  if (const std::string live_root = gp("/live_slots");
      H5Lexists(fid, live_root.c_str(), H5P_DEFAULT) > 0) {
    const auto live_patch_ids = read_vec_1d_checked<int64_t>(
        fid, (live_root + "/patch_ids").c_str(), H5T_NATIVE_INT64,
        kMaxCheckpointPatches);
    for (size_t k = 0; k < live_patch_ids.size(); ++k) {
      const auto patch_id = static_cast<Int>(live_patch_ids[k]);
      if (patch_id < 0 || static_cast<size_t>(patch_id) >= patches_.size()) {
        throw HDF5Error("layer2 checkpoint live slot patch_id out of range");
      }
      Patch& patch = patches_[static_cast<size_t>(patch_id)];
      LivePatchState st = load_single_live_slot(
          fid, std::format("{}/slot_{}", live_root, k), patch_id,
          live_config_for(patch), live_genotype_shadows_);
      st.sim->set_departure_hook([this, patch_id](const Agent& agent) {
        live_.at(patch_id).harvested_singles.push_back(agent);
      });
      st.sim->set_late_step_hook([this, patch_id]() {
        harvest_restored_live_fragments(
            live_.at(patch_id), cfg_->layer2.resolved_live_crypt_flow());
      });
      patch.live = true;
      patch.colonists.clear();
      live_.try_emplace(patch_id, std::move(st));
    }
  } else if (!live_indices.empty()) {
    throw ConfigError(
        "layer2 checkpoint is missing /live_slots state for configured live "
        "audit patches");
  }

  if (const std::string gp_root = gp("/genotype_state");
      H5Lexists(fid, gp_root.c_str(), H5P_DEFAULT) > 0) {
    genotype_tabulated_active_ = true;
    GenotypeStateTarget target{
        patches_,           table_v2_,         patch_table_version_,
        strain_roles_,      pool_by_strain_,   pool_single_by_strain_,
        pool_fragment_by_strain_, cont_ledger_,
        f_producer_initial_, cum_sos_lyses_,   cum_colicin_kills_,
        max_ledger_rel_err_};
    read_genotype_tabulated_state(fid, gp_root, *cfg_, target);
  } else {
    genotype_tabulated_active_ = false;
    pool_single_by_strain_.clear();
    pool_fragment_by_strain_.clear();
    table_v2_.reset();
  }

  if (!ledger_closed()) {
    throw HDF5Error(
        "layer2 checkpoint restored a ledger that does not close");
  }
}
#endif  // GUTIBM_HDF5

}  // namespace gutibm
