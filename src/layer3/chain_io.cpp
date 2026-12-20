/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3: chain run loop, timeseries, provenance,
   and checkpoint serialization.

   Chain checkpoint layout:
     /format_version            i64 (= 3; layer-3 chain marker)
     /seed                      i64 (the chain-level seed)
     /time, /step_count
     /ledger/{initial_cells, mucosal_births, luminal_births,
              stool_exports, luminal_deaths, purged}
     /purged_flag               i64
     /regions/<r>/deposit_tag   i64 (chain-minted deposit serial)
     /regions/<r>/segment/...   MucusSegment checkpoint tree
     /regions/<r>/lumen/{carbon_mol_m3, acetate_mol_m3, n_lineages,
                        lineage_ids, counts, exemplar_offsets,
                        exemplars}
   ----------------------------------------------------------------------- */

#include "agent_transfer.h"
#include "chain.h"
#include "error.h"
#include "h5_util.h"
#include "input_parser.h"
#include "mucin_diffusivity.h"
#include "path_utils.h"
#include "segment.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace gutibm {

#ifdef GUTIBM_HDF5
using namespace h5;
#endif

namespace {

const char* const kTimeseriesHeader =
    "step,time_s,region,occ_frac,patch_cells,pool_cells,"
    "births_cum,washout_cum,contraction_cum,edge_cum,reseeds_cum,"
    "distal_cum,external_cum,mean_cfu_ml,"
    "lumen_cells,lumen_lineages,lumen_mu_per_s,"
    "lumen_carbon_mol_m3,lumen_acetate_mol_m3,"
    "stool_cum,deaths_cum,purged_cum,stocks,expected,ledger_ok,hapc";

struct ScopedStagedCheckpoint {
  std::filesystem::path path;
  bool committed = false;

  explicit ScopedStagedCheckpoint(const std::filesystem::path& checkpoint_path) {
    const std::filesystem::path configured_parent =
        checkpoint_path.parent_path();
    const std::filesystem::path parent =
        configured_parent.empty() ? std::filesystem::path(".")
                                  : configured_parent;
    path = secure_temp_file_in(parent.string(), ".gutibm_l3_ckpt_");
  }
  ~ScopedStagedCheckpoint() {
    if (!committed) {
      std::error_code ec;
      std::filesystem::remove(path, ec);
    }
  }
  ScopedStagedCheckpoint(const ScopedStagedCheckpoint&) = delete;
  ScopedStagedCheckpoint& operator=(const ScopedStagedCheckpoint&) = delete;
};

std::string json_quote(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 2);
  out.push_back('"');
  for (const char ch : s) {
    switch (ch) {
      case '"': out += R"(\")"; break;
      case '\\': out += R"(\\)"; break;
      case '\n': out += R"(\n)"; break;
      case '\t': out += R"(\t)"; break;
      default: out += ch; break;
    }
  }
  out.push_back('"');
  return out;
}

}  // namespace

void ColonicChain::emit_timeseries_row(std::ofstream& out) const {
  const Real stocks_now = stocks();
  const Real expected = ledger_.expected_stocks();
  const bool ok = ledger_closed();
  for (Int r = 0; r < kRegionCount; ++r) {
    const RegionState& rs = regions_[static_cast<size_t>(r)];
    const SegmentObservables obs = rs.segment->observables();
    const Real occ =
        static_cast<Real>(obs.n_occupied_total) /
        static_cast<Real>(std::max<Int>(1, rs.segment->active_focal_patch_count()));
    out << step_count_ << ',' << time_ << ',' << region_name(
               static_cast<RegionKind>(r))
        << ',' << occ << ',' << obs.patch_cells << ',' << obs.pool_cells
        << ',' << rs.segment->ledger().births << ','
        << rs.segment->ledger().washout_departures << ','
        << rs.segment->ledger().contraction_departures << ','
        << rs.segment->ledger().edge_departures << ','
        << rs.segment->ledger().reseeds << ','
        << rs.segment->ledger().distal_losses << ','
        << rs.segment->ledger().external_arrivals << ','
        << obs.segment_mean_cfu_ml << ',' << rs.lumen.total_cells() << ','
        << rs.lumen.lineages().size() << ','
        << last_mean_mu_[static_cast<size_t>(r)] << ','
        << rs.lumen.scalars().carbon_mol_m3 << ','
        << rs.lumen.scalars().acetate_mol_m3 << ','
        << ledger_.stool_exports << ',' << ledger_.luminal_deaths << ','
        << ledger_.purged << ',' << stocks_now << ',' << expected << ','
        << (ok ? 1 : 0) << ','
        << (last_hapc_.fired &&
                    last_hapc_.regions[static_cast<size_t>(r)]
                ? 1
                : 0)
        << '\n';
  }
}

int ColonicChain::run() {
  const auto& c = cfg_->layer3;
  const Real dt = cfg_->time.bio_dt;

  std::ofstream ts;
  if (!c.timeseries_file.empty()) {
    validate_output_file_path(c.timeseries_file);
    ts.open(c.timeseries_file);
    if (!ts) {
      throw IOError("cannot open layer3 timeseries file: " +
                    c.timeseries_file);
    }
    ts << kTimeseriesHeader << '\n';
  }

  while (time_ < cfg_->time.total_time &&
         termination_cause_ == TerminationCause::IncompleteUnknown) {
    step(dt);
    if (termination_cause_ != TerminationCause::IncompleteUnknown) break;
    if (time_ >= cfg_->time.total_time) {
      terminate(TerminationCause::HorizonReached, "reached configured horizon");
      break;
    }
    if (ts.is_open() && c.summary_interval_steps > 0 &&
        step_count_ % c.summary_interval_steps == 0) {
      emit_timeseries_row(ts);
    }
    if (c.checkpoint_interval_steps > 0 && !c.checkpoint_file.empty() &&
        step_count_ % c.checkpoint_interval_steps == 0) {
      write_checkpoint(c.checkpoint_file);
    }
  }
  if (ts.is_open()) {
    ts.flush();
  }
  if (c.checkpoint_final && !c.checkpoint_file.empty()) {
    write_checkpoint(c.checkpoint_file);
  }
  if (!c.provenance_file.empty()) {
    write_provenance(c.provenance_file);
  }

  std::cout << std::format(
      "layer3 chain terminated: cause={} steps={} stocks={:.6e} "
      "expected={:.6e} stool_cum={:.6e}\n",
      static_cast<int>(to_underlying(termination_cause_)), step_count_, stocks(),
      ledger_.expected_stocks(), ledger_.stool_exports);
  if (!termination_detail_.empty()) {
    std::cout << "  detail: " << termination_detail_ << '\n';
  }
  return static_cast<int>(to_underlying(termination_cause_));
}

void ColonicChain::write_provenance(const std::string& path) const {
  validate_output_file_path(path);
  std::ofstream out(path);
  if (!out) {
    throw IOError("cannot open layer3 provenance file: " + path);
  }
  const auto& c = cfg_->layer3;
  out << "{\n";
  out << "  \"layer3\": {\n";
  out << "    \"enabled\": " << (c.enabled ? "true" : "false") << ",\n";
  out << "    \"host_preset\": " << json_quote(c.host_preset) << ",\n";
  out << "    \"scale_pool_exit_by_area_fraction\": "
      << (c.scale_pool_exit_by_area_fraction ? "true" : "false") << ",\n";
  out << "    \"uniform_profile\": "
      << (c.uniform_profile ? "true" : "false") << ",\n";
  out << "    \"n_patches_per_region\": " << c.n_patches_per_region
      << ",\n";
  out << "    \"f_edge\": " << c.f_edge << ",\n";
  out << "    \"reattach_p0\": " << c.reattach_p0 << ",\n";
  out << "    \"mucin_diffusivity_model\": \"layer23_mw_charge_v1\",\n";
  out << "    \"mucin_molecular_weight_exponent\": "
      << mucin_diffusivity::kMolecularWeightExponent << ",\n";
  out << "    \"mucin_max_cationic_retardation\": "
      << mucin_diffusivity::kMaxCationicRetardation << ",\n";
  out << "    \"lumen_carbon_maintenance_rate\": "
      << c.lumen_carbon_maintenance_rate << ",\n";
  out << "    \"lumen_anaerobic_maintenance_factor\": "
      << c.lumen_anaerobic_maintenance_factor << ",\n";
  out << "    \"hapc_rate_per_day\": " << c.hapc_rate_per_day << ",\n";
  out << "    \"hapc_antegrade_fraction\": " << c.hapc_antegrade_fraction
      << ",\n";
  out << "    \"hapc_day_fraction\": " << c.hapc_day_fraction << ",\n";
  out << "    \"alpha_hapc_per_min\": " << c.alpha_hapc_per_min << ",\n";
  out << "    \"stool_g_per_day\": " << c.stool_g_per_day << ",\n";
  out << "    \"flatness_bound\": " << c.flatness_bound << ",\n";
  out << "    \"lumen_seed_cells\": " << c.lumen_seed_cells << ",\n";
  out << "    \"purge_at_s\": " << c.purge_at_s << ",\n";
  out << "    \"purge_fraction\": " << c.purge_fraction << ",\n";
  out << "    \"use_patch_table_v2\": "
      << (c.use_patch_table_v2 ? "true" : "false") << ",\n";
  out << "    \"use_dualzone_150um_stratum\": "
      << (c.use_dualzone_150um_stratum ? "true" : "false") << ",\n";
  out << "    \"deposit_stratum\": "
      << json_quote(deposit_stratum_name(c.deposit_stratum)) << ",\n";
  out << "    \"interfaces_v2_mode\": "
      << (c.is_interfaces_v2_active() ? "true" : "false") << ",\n";
  out << "    \"coupling_mode\": "
      << json_quote(std::string(interfaces_v2::to_string(c.coupling_mode)))
      << ",\n";
  out << "    \"f_ecoli\": " << c.f_ecoli << ",\n";
  out << "    \"lumen_k_scale\": " << c.lumen_k_scale << ",\n";
  out << "    \"acid_inhibition_enabled\": "
      << (cfg_->fixes.metabolism.acid_inhibition_enabled ? "true" : "false")
      << ",\n";
  out << "    \"mucosal_ph_mode\": "
      << json_quote(std::string(interfaces_v2::to_string(c.mucosal_ph_mode)))
      << ",\n";
  out << "    \"mucosal_ph_buffered\": " << c.mucosal_ph_buffered << ",\n";
  out << "    \"ecological_macro_dt_s\": " << c.ecological_macro_dt_s
      << ",\n";
  out << "    \"colicin_enabled\": " << (c.colicin_enabled ? "true" : "false")
      << ",\n";
  out << "    \"regions\": [\n";
  for (Int r = 0; r < kRegionCount; ++r) {
    const Layer3RegionConfig& rc = regions_cfg_[static_cast<size_t>(r)];
    const interfaces_v2::FocalExitScaling sc = region_focal_scaling(r);
    out << "      {\"name\": " << json_quote(
               region_name(static_cast<RegionKind>(r)))
        << ", \"transit_h\": " << rc.transit_h
        << ", \"ph\": " << rc.ph
        << ", \"lumen_carbon_mol_m3\": " << rc.lumen_carbon_mol_m3
        << ", \"lumen_volume_L\": " << rc.lumen_volume_L
        << ", \"contraction_k0_per_min\": " << rc.contraction_k0_per_min
        << ", \"outflow_survival\": " << rc.outflow_survival
        << ", \"flora_density_cfu_ml\": " << rc.flora_density_cfu_ml
        << ", \"patch_supply_scale\": " << rc.patch_supply_scale
        << ", \"mucosal_area_m2\": " << rc.mucosal_area_m2
        << ", \"scalar_mix_h\": " << rc.scalar_mix_h
        << ", \"background_scfa_mol_m3\": " << rc.background_scfa_mol_m3
        << ", \"mucus_accessibility\": " << rc.mucus_accessibility
        << ", \"inner_penetration\": " << rc.inner_penetration
        << ", \"outer_retention\": " << rc.outer_retention
        << ", \"f_ecoli\": " << rc.f_ecoli
        << ", \"lumen_k_scale\": " << rc.lumen_k_scale
        << ", \"mucosal_ph_buffered\": " << rc.mucosal_ph_buffered
        << ", \"exit_scale\": "
        << (c.scale_pool_exit_by_area_fraction ? sc.exit_scale : 1.0)
        << ", \"n_active_patches\": " << sc.n_active_patches
        << ", \"small_host_regime\": "
        << (sc.small_host_regime ? "true" : "false")
        << ", \"deposit_stratum\": "
        << json_quote(deposit_stratum_name(rc.deposit_stratum)) << "}"
        << (r + 1 < kRegionCount ? "," : "") << '\n';
  }
  const HostScaleConsistency hsc =
      compute_host_scale_consistency(regions_cfg_, c.stool_g_per_day);
  out << "    ],\n";
  out << "    \"host_scale_consistency\": {\n"
      << "      \"total_transit_h\": " << hsc.total_transit_h << ",\n"
      << "      \"total_lumen_volume_L\": " << hsc.total_lumen_volume_L << ",\n"
      << "      \"total_mucosal_area_m2\": " << hsc.total_mucosal_area_m2 << ",\n"
      << "      \"stool_g_per_day\": " << hsc.stool_g_per_day << ",\n"
      << "      \"implied_descending_outflow_g_per_day\": "
      << hsc.implied_descending_outflow_g_per_day << ",\n"
      << "      \"hydraulic_to_stool_ratio\": " << hsc.hydraulic_to_stool_ratio
      << ",\n"
      << "      \"host_scale_warning\": "
      << (hsc.host_scale_warning ? "true" : "false") << "\n"
      << "    }\n  },\n";
  out << "  \"seed\": " << cfg_->seed << ",\n";
  out << "  \"dt_s\": " << cfg_->time.bio_dt << ",\n";
  out << "  \"steps_completed\": " << step_count_ << ",\n";
  out << "  \"wall_time_s\": " << time_ << ",\n";
  out << "  \"termination\": {\n"
      << "    \"cause\": " << static_cast<int>(to_underlying(termination_cause_))
      << ",\n    \"detail\": " << json_quote(termination_detail_)
      << "\n  },\n";
  out << "  \"ledger\": {\n"
      << "    \"initial_cells\": " << ledger_.initial_cells << ",\n"
      << "    \"mucosal_births\": " << ledger_.mucosal_births << ",\n"
      << "    \"mucosal_deaths\": " << ledger_.mucosal_deaths << ",\n"
      << "    \"luminal_births\": " << ledger_.luminal_births << ",\n"
      << "    \"mucosal_exit_upscale\": " << ledger_.mucosal_exit_upscale
      << ",\n"
      << "    \"stool_exports\": " << ledger_.stool_exports << ",\n"
      << "    \"luminal_deaths\": " << ledger_.luminal_deaths << ",\n"
      << "    \"purged\": " << ledger_.purged << ",\n"
      << "    \"expected_stocks\": " << ledger_.expected_stocks()
      << ",\n    \"stocks\": " << stocks() << ",\n"
      << "    \"closed\": " << (ledger_closed() ? "true" : "false")
      << "\n  },\n";
  out << "  \"observables\": {\n    \"stool_cfu_per_g\": "
      << stool_cfu_per_g()
      << ",\n    \"whole_mucosa_cfu_ml\": " << whole_mucosa_cfu_ml()
      << ",\n    \"regions\": [\n";
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const RegionState& rs = regions_[idx];
    const SegmentObservables obs = rs.segment->observables();
    const RegionMicroEcologyExport eco = region_micro_ecology(idx);
    const RegionMucosalCouplingObservables cobs = region_coupling_observables(r);
    const Real fraction =
        obs.segment_mean_cfu_ml / regions_cfg_[idx].flora_density_cfu_ml;
    out << "      {\"name\": "
        << json_quote(region_name(static_cast<RegionKind>(r)))
        << ", \"occupancy_frac\": " << cobs.active_occupancy_frac
        << ", \"patch_cells\": " << obs.patch_cells
        << ", \"mean_cfu_ml\": " << obs.segment_mean_cfu_ml
        << ", \"macro_mucosal_cfu_ml\": " << cobs.macro_mucosal_cfu_ml
        << ", \"local_occupied_density_per_mm2\": "
        << cobs.local_occupied_density_per_mm2
        << ", \"mucosal_acid_inhibition\": " << cobs.mucosal_acid_inhibition
        << ", \"enterobacteriaceae_fraction\": " << fraction
        << ", \"lumen_cells\": " << rs.lumen.total_cells()
        << ", \"lumen_lineages\": " << rs.lumen.lineages().size()
        << ", \"lumen_mean_mu_per_s\": "
        << last_mean_mu_[idx]
        << ", \"lumen_carbon_mol_m3\": "
        << rs.lumen.scalars().carbon_mol_m3
        << ", \"lumen_acetate_mol_m3\": "
        << rs.lumen.scalars().acetate_mol_m3
        << ", \"inner_cells\": " << eco.strata.inner_cells
        << ", \"outer_cells\": " << eco.strata.outer_cells
        << ", \"pool_cells\": " << eco.strata.pool_cells
        << ", \"inner_occupancy_frac\": " << eco.strata.inner_occupancy_frac
        << ", \"outer_occupancy_frac\": " << eco.strata.outer_occupancy_frac
        << ", \"patch_table_version\": "
        << json_quote(eco.patch_table_version) << "}"
        << (r + 1 < kRegionCount ? "," : "") << '\n';
  }
  out << "    ]\n  }\n}\n";
}

// ── Checkpoint serialization ────────────────────────────────────────────

#ifdef GUTIBM_HDF5

void LumenCompartment::write_state(hid_t fid,
                                   const std::string& prefix) const {
  auto p = [&](const char* leaf) { return prefix + "/" + leaf; };
  make_group(fid, prefix);
  write_scalar_f64(fid, p("carbon_mol_m3").c_str(),
                   scalars_.carbon_mol_m3);
  write_scalar_f64(fid, p("acetate_mol_m3").c_str(),
                   scalars_.acetate_mol_m3);
  write_scalar_i64(fid, p("n_lineages").c_str(),
                   static_cast<int64_t>(lineages_.size()));

  std::vector<int64_t> ids;
  std::vector<double> counts;
  std::vector<int64_t> offsets;
  std::vector<char> blobs;
  for (const auto& [id, lin] : lineages_) {
    ids.push_back(static_cast<int64_t>(id));
    counts.push_back(lin.count);
    offsets.push_back(static_cast<int64_t>(blobs.size()));
    std::vector<char> blob;
    agent_transfer_serialize({lin.exemplar}, blob);
    blobs.insert(blobs.end(), blob.begin(), blob.end());
  }
  write_vec(fid, p("lineage_ids").c_str(), H5T_NATIVE_INT64, ids);
  write_vec(fid, p("counts").c_str(), H5T_NATIVE_DOUBLE, counts);
  write_vec(fid, p("exemplar_offsets").c_str(), H5T_NATIVE_INT64,
            offsets);
  write_vec(fid, p("exemplars").c_str(), H5T_NATIVE_CHAR, blobs);
}

void LumenCompartment::read_state(hid_t fid, const std::string& prefix) {
  auto gp = [&](const char* leaf) { return prefix + "/" + leaf; };
  scalars_.carbon_mol_m3 =
      read_scalar_f64(fid, gp("carbon_mol_m3").c_str());
  scalars_.acetate_mol_m3 =
      read_scalar_f64(fid, gp("acetate_mol_m3").c_str());
  const int64_t n = read_scalar_i64(fid, gp("n_lineages").c_str());
  std::vector<int64_t> ids =
      read_vec<int64_t>(fid, gp("lineage_ids").c_str(), H5T_NATIVE_INT64);
  std::vector<double> counts =
      read_vec<double>(fid, gp("counts").c_str(), H5T_NATIVE_DOUBLE);
  std::vector<int64_t> offsets = read_vec<int64_t>(
      fid, gp("exemplar_offsets").c_str(), H5T_NATIVE_INT64);
  std::vector<char> blobs =
      read_vec<char>(fid, gp("exemplars").c_str(), H5T_NATIVE_CHAR);
  if (static_cast<int64_t>(ids.size()) != n ||
      static_cast<int64_t>(counts.size()) != n ||
      static_cast<int64_t>(offsets.size()) != n) {
    throw HDF5Error("layer3 checkpoint lineage arrays inconsistent");
  }
  lineages_.clear();
  for (int64_t i = 0; i < n; ++i) {
    const auto start = static_cast<size_t>(offsets[i]);
    const size_t end = (i + 1 < n)
                           ? static_cast<size_t>(offsets[i + 1])
                           : blobs.size();
    LuminalLineage lin;
    std::vector<char> slice(blobs.begin() + start,
                            blobs.begin() + end);
    lin.exemplar = agent_transfer_deserialize(slice).at(0);
    lin.count = counts[i];
    lineages_[static_cast<TagID>(ids[i])] = std::move(lin);
  }
}

void ColonicChain::write_checkpoint(const std::filesystem::path& path) const {
  validate_output_file_path(path);
  ScopedStagedCheckpoint staged(path);

  // Build the complete multi-region file beside the target without exposing a
  // partially written chain checkpoint, then publish it with one rename.
  for (Int r = 0; r < kRegionCount; ++r) {
    regions_[static_cast<size_t>(r)].segment->write_checkpoint_group(
        staged.path.string(), std::format("/regions/{}/segment", r), r == 0);
  }
  {
    FileGuard fg{H5Fopen(staged.path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT)};
    if (fg.f < 0) {
      throw HDF5Error(std::format("cannot reopen layer3 checkpoint: {}",
                                  staged.path.string()));
    }
    write_scalar_i64(fg.f, "/format_version", 3);
    write_scalar_i64(fg.f, "/seed", static_cast<int64_t>(cfg_->seed));
    write_scalar_f64(fg.f, "/time", time_);
    write_scalar_i64(fg.f, "/step_count", step_count_);
    write_scalar_i64(fg.f, "/purged_flag", purged_ ? 1 : 0);
    make_group(fg.f, "/ledger");
    write_scalar_f64(fg.f, "/ledger/initial_cells", ledger_.initial_cells);
    write_scalar_f64(fg.f, "/ledger/mucosal_births", ledger_.mucosal_births);
    write_scalar_f64(fg.f, "/ledger/mucosal_deaths", ledger_.mucosal_deaths);
    write_scalar_f64(fg.f, "/ledger/luminal_births", ledger_.luminal_births);
    write_scalar_f64(fg.f, "/ledger/mucosal_exit_upscale",
                     ledger_.mucosal_exit_upscale);
    write_scalar_f64(fg.f, "/ledger/stool_exports", ledger_.stool_exports);
    write_scalar_f64(fg.f, "/ledger/luminal_deaths",
                     ledger_.luminal_deaths);
    write_scalar_f64(fg.f, "/ledger/purged", ledger_.purged);
    for (Int r = 0; r < kRegionCount; ++r) {
      const RegionState& rs = regions_[static_cast<size_t>(r)];
      const std::string base = "/regions/" + std::to_string(r);
      write_scalar_i64(fg.f, (base + "/deposit_tag").c_str(),
                       static_cast<int64_t>(rs.next_deposit_tag));
      write_scalar_f64(fg.f, (base + "/exit_upscale").c_str(), rs.exit_upscale);
      write_scalar_f64(fg.f, (base + "/cont_mucosal_births").c_str(),
                       rs.cont_mucosal_births);
      write_scalar_f64(fg.f, (base + "/cont_mucosal_deaths").c_str(),
                       rs.cont_mucosal_deaths);
      rs.lumen.write_state(fg.f, base + "/lumen");
    }
  }

  std::error_code rename_ec;
  std::filesystem::rename(staged.path, path, rename_ec);
  if (rename_ec) {
    throw IOError("cannot publish layer3 checkpoint " + path.string() + ": " +
                  rename_ec.message());
  }
  staged.committed = true;
}

void ColonicChain::init_from_checkpoint(const SimulationConfig& cfg,
                                        const std::string& h5_file) {
  resolve_common_config(cfg);

  FileGuard fg{H5Fopen(h5_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
  if (fg.f < 0) {
    throw HDF5Error(std::format("cannot open layer3 checkpoint: {}", h5_file));
  }
  if (read_scalar_i64(fg.f, "/format_version") != 3) {
    throw HDF5Error(
        "layer3 checkpoint format_version mismatch (expected 3)");
  }
  if (read_scalar_i64(fg.f, "/seed") !=
      static_cast<int64_t>(cfg.seed)) {
    throw HDF5Error("layer3 checkpoint seed does not match config");
  }

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto i = static_cast<size_t>(r);
    RegionState& rs = regions_[i];
    const std::string base = "/regions/" + std::to_string(r);

    const SimulationConfig& rcfg = emplace_region_cfg(cfg, r);
    rs.segment = std::make_unique<MucusSegment>();
    rs.segment->init_from_checkpoint_group(rcfg, h5_file,
                                           base + "/segment");
    rs.next_deposit_tag = static_cast<TagID>(
        read_scalar_i64(fg.f, (base + "/deposit_tag").c_str()));
    if (const std::string upscale_path = base + "/exit_upscale";
        H5Lexists(fg.f, upscale_path.c_str(), H5P_DEFAULT) > 0) {
      rs.exit_upscale = read_scalar_f64(fg.f, upscale_path.c_str());
    } else {
      rs.exit_upscale = 0.0;
    }
    if (const std::string cb_path = base + "/cont_mucosal_births";
        H5Lexists(fg.f, cb_path.c_str(), H5P_DEFAULT) > 0) {
      rs.cont_mucosal_births = read_scalar_f64(fg.f, cb_path.c_str());
    } else {
      rs.cont_mucosal_births = 0.0;
    }
    if (const std::string cd_path = base + "/cont_mucosal_deaths";
        H5Lexists(fg.f, cd_path.c_str(), H5P_DEFAULT) > 0) {
      rs.cont_mucosal_deaths = read_scalar_f64(fg.f, cd_path.c_str());
    } else {
      rs.cont_mucosal_deaths = 0.0;
    }
    rs.lumen.read_state(fg.f, base + "/lumen");
    wire_region(r);
  }

  ledger_.initial_cells = read_scalar_f64(fg.f, "/ledger/initial_cells");
  refresh_mucosal_ledger();
  ledger_.luminal_births =
      read_scalar_f64(fg.f, "/ledger/luminal_births");
  ledger_.stool_exports = read_scalar_f64(fg.f, "/ledger/stool_exports");
  ledger_.luminal_deaths =
      read_scalar_f64(fg.f, "/ledger/luminal_deaths");
  ledger_.purged = read_scalar_f64(fg.f, "/ledger/purged");
  purged_ = read_scalar_i64(fg.f, "/purged_flag") != 0;
  restored_from_checkpoint_ = true;
  time_ = read_scalar_f64(fg.f, "/time");
  step_count_ = read_scalar_i64(fg.f, "/step_count");
  last_hapc_ = {};
  termination_cause_ = TerminationCause::IncompleteUnknown;
  termination_detail_.clear();
  if (!ledger_closed()) {
    throw HDF5Error("layer3 checkpoint restored a ledger that does not close");
  }
}

#else  // !GUTIBM_HDF5

void ColonicChain::write_checkpoint(const std::filesystem::path&) const {
  throw HDF5Error("gut_ibm was built without HDF5 support");
}

void ColonicChain::init_from_checkpoint(const SimulationConfig&,
                                        const std::string&) {
  throw HDF5Error("gut_ibm was built without HDF5 support");
}

#endif  // GUTIBM_HDF5

}  // namespace gutibm
