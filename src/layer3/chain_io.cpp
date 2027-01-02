/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3 & Stage 1 PR-C2: chain run loop, timeseries,
   per-strain census export, provenance, and format_version=4 checkpoint
   serialization (backward-compatible reader for v3 and v4).

   Chain checkpoint layout (format_version = 4):
     /format_version            i64 (= 4; reader accepts 3 or 4)
     /seed                      i64 (the chain-level seed)
     /time, /step_count
     /purged_flag               i64
     /metadata/{contract_id, coupling_mode, acid_inhibition_enabled,
                mucosal_ph_mode, bio_dt_s, ecological_macro_dt_s,
                t_unit_recalibration_status, prophage_recalibration_status,
                ecology_v2_enabled, stool_window_s}
     /ledger/{initial_cells, mucosal_births, mucosal_deaths, luminal_births,
              mucosal_exit_upscale, stool_exports, luminal_deaths, purged,
              mucosal_toxin_deaths, mucosal_sos_deaths,
              mucosal_prophage_deaths, luminal_toxin_deaths,
              luminal_sos_deaths, luminal_prophage_deaths,
              luminal_immigrations, mutation_conversions,
              colicin_release_lyses_mucosal, colicin_release_lyses_luminal}
     /stool/{n_lineages, lineage_ids, lineage_strain_ids, window_counts,
             cum_counts, window_start_s, window_end_s, total_stool_exports}
     /regions/<r>/deposit_tag   i64 (chain-minted deposit serial)
     /regions/<r>/segment/...   MucusSegment checkpoint tree
     /regions/<r>/lumen/{carbon_mol_m3, acetate_mol_m3, lumen_toxin_mol_m3,
                        n_lineages, lineage_ids, counts, exemplar_offsets,
                        exemplars}
     /ecology/...               ColicinEcologyEngine state (when Track C active)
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

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

namespace gutibm {

#ifdef GUTIBM_HDF5
using namespace h5;
#endif

namespace {

// Existing 26 columns preserved verbatim, followed by 16 trailing PR-C2
// census, stool-window, death-telemetry, depth-split, and focal-scaling cols.
const char* const kTimeseriesHeader =
    "step,time_s,region,occ_frac,patch_cells,pool_cells,"
    "births_cum,washout_cum,contraction_cum,edge_cum,reseeds_cum,"
    "distal_cum,external_cum,mean_cfu_ml,"
    "lumen_cells,lumen_lineages,lumen_mu_per_s,"
    "lumen_carbon_mol_m3,lumen_acetate_mol_m3,"
    "stool_cum,deaths_cum,purged_cum,stocks,expected,ledger_ok,hapc,"
    "mucosa_c_cells,mucosa_s_cells,mucosa_r_cells,"
    "lumen_c_cells,lumen_s_cells,lumen_r_cells,"
    "stool_window_c_cells,stool_window_s_cells,stool_window_r_cells,"
    "toxin_kill_deaths_cum,sos_lysis_deaths_cum,prophage_lytic_deaths_cum,"
    "mucosa_inner_cells,mucosa_outer_cells,"
    "local_occ_density_per_mm2,effective_exit_scale";

const char* const kStrainTimeseriesHeader =
    "step,time_s,region,strain_id,strain_name,phenotype,guild_id,origin,"
    "mucosa_inner_cells,mucosa_outer_cells,lumen_cells,"
    "stool_window_cells,stool_cum_cells,"
    "toxin_kill_deaths,sos_lysis_deaths,prophage_lytic_deaths";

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

std::string csv_escape(const std::string& s) {
  if (s.find_first_of(",\"\n\r") == std::string::npos) {
    return s;
  }
  std::string out = "\"";
  for (const char ch : s) {
    if (ch == '"') out += "\"\"";
    else out.push_back(ch);
  }
  out.push_back('"');
  return out;
}

ColicinPhenotype infer_initial_phenotype(
    const SimulationConfig::InitialStrain& src) {
  if (const auto ph = colicin_phenotype_from_string(src.phenotype);
      ph.has_value()) {
    return *ph;
  }
  if (!src.plasmids.empty()) {
    return ColicinPhenotype::Producer;
  }
  return ColicinPhenotype::Neutral;
}

bool same_output_destination(const std::string& a, const std::string& b) {
  const std::filesystem::path pa(a);
  const std::filesystem::path pb(b);
  std::error_code ec_a;
  std::error_code ec_b;
  if (std::filesystem::exists(pa, ec_a) && !ec_a &&
      std::filesystem::exists(pb, ec_b) && !ec_b) {
    std::error_code ec_eq;
    if (std::filesystem::equivalent(pa, pb, ec_eq) && !ec_eq) {
      return true;
    }
  }
  return std::filesystem::weakly_canonical(pa) ==
         std::filesystem::weakly_canonical(pb);
}

}  // namespace

const char* ColonicChain::timeseries_header() noexcept {
  return kTimeseriesHeader;
}

const char* ColonicChain::strain_timeseries_header() noexcept {
  return kStrainTimeseriesHeader;
}

void ColonicChain::emit_timeseries_row(std::ofstream& out) const {
  const Real stocks_now = stocks();
  const Real expected = ledger_.expected_stocks();
  const bool ok = ledger_closed();
  const Real patch_vol_ml =
      cfg_->layer2.patch_lateral_m * cfg_->layer2.patch_lateral_m *
      cfg_->layer2.patch_depth_m * 1.0e6;
  const Real n_patches_real =
      static_cast<Real>(std::max<Int>(1, cfg_->layer3.n_patches_per_region));

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const RegionState& rs = regions_[idx];
    const RegionMucosalCouplingObservables cobs =
        region_coupling_observables(r);
    const RegionPhenotypeCensus census = region_phenotype_census(r);

    Real occ = cobs.active_occupancy_frac;
    Real patch_cells = 0.0;
    Real pool_cells = 0.0;
    Real births_cum = 0.0;
    Int washout_cum = 0;
    Int contraction_cum = 0;
    Int edge_cum = 0;
    Int reseeds_cum = 0;
    Int distal_cum = 0;
    Int external_cum = 0;
    Real mean_cfu_ml = 0.0;

    if (ecology_v2_ != nullptr) {
      patch_cells = ecology_v2_->region_mucosal_total(r);
      pool_cells = 0.0;
      births_cum = ecology_v2_->region_mucosal_births(r);
      mean_cfu_ml =
          (patch_vol_ml > 0.0)
              ? (patch_cells / (n_patches_real * patch_vol_ml))
              : 0.0;
    } else {
      const SegmentObservables obs = rs.segment->observables();
      occ = static_cast<Real>(obs.n_occupied_total) /
            static_cast<Real>(
                std::max<Int>(1, rs.segment->active_focal_patch_count()));
      if (rs.segment->genotype_aware_tabulated_active()) {
        const SegmentEcologySummary eco = rs.segment->ecology_summary();
        patch_cells = eco.inner_cells + eco.outer_cells;
        pool_cells = eco.pool_cells;
        births_cum = rs.cont_mucosal_births;
      } else {
        patch_cells = static_cast<Real>(obs.patch_cells);
        pool_cells = static_cast<Real>(obs.pool_cells);
        births_cum = static_cast<Real>(rs.segment->ledger().births);
      }
      washout_cum = rs.segment->ledger().washout_departures;
      contraction_cum = rs.segment->ledger().contraction_departures;
      edge_cum = rs.segment->ledger().edge_departures;
      reseeds_cum = rs.segment->ledger().reseeds;
      distal_cum = rs.segment->ledger().distal_losses;
      external_cum = rs.segment->ledger().external_arrivals;
      mean_cfu_ml = obs.segment_mean_cfu_ml;
    }

    out << step_count_ << ',' << time_ << ','
        << region_name(static_cast<RegionKind>(r)) << ',' << occ << ','
        << patch_cells << ',' << pool_cells << ',' << births_cum << ','
        << washout_cum << ',' << contraction_cum << ',' << edge_cum << ','
        << reseeds_cum << ',' << distal_cum << ',' << external_cum << ','
        << mean_cfu_ml << ',' << rs.lumen.total_cells() << ','
        << rs.lumen.lineages().size() << ',' << last_mean_mu_[idx] << ','
        << rs.lumen.scalars().carbon_mol_m3 << ','
        << rs.lumen.scalars().acetate_mol_m3 << ',' << ledger_.stool_exports
        << ',' << ledger_.luminal_deaths << ',' << ledger_.purged << ','
        << stocks_now << ',' << expected << ',' << (ok ? 1 : 0) << ','
        << (last_hapc_.fired && last_hapc_.regions[idx] ? 1 : 0) << ','
        << census.mucosa_c_cells << ',' << census.mucosa_s_cells << ','
        << census.mucosa_r_cells << ',' << census.lumen_c_cells << ','
        << census.lumen_s_cells << ',' << census.lumen_r_cells << ','
        << census.stool_window_c_cells << ',' << census.stool_window_s_cells
        << ',' << census.stool_window_r_cells << ','
        << census.toxin_kill_deaths_cum << ',' << census.sos_lysis_deaths_cum
        << ',' << census.prophage_lytic_deaths_cum << ','
        << census.mucosa_inner_cells << ',' << census.mucosa_outer_cells << ','
        << cobs.local_occupied_density_per_mm2 << ',' << cobs.exit_scale
        << '\n';
  }
}

void ColonicChain::emit_strain_timeseries_rows(std::ofstream& out) const {
  if (ecology_v2_ != nullptr) {
    const auto& reg = ecology_v2_->registry();
    const auto& active_strains = reg.strains();
    std::map<Int, size_t> active_pos;
    for (size_t s = 0; s < active_strains.size(); ++s) {
      active_pos[active_strains[s].strain_id] = s;
    }

    for (Int r = 0; r < kRegionCount; ++r) {
      const char* rname = region_name(static_cast<RegionKind>(r));
      const std::vector<Real> m_by_s = ecology_v2_->region_mucosal_by_strain(r);
      const std::vector<Real> l_by_s = ecology_v2_->region_luminal_by_strain(r);
      const Real inner_f = ecology_v2_->region_inner_mucus_fraction(r);
      const auto& tox_map = ecology_v2_->region_strain_toxin_deaths(r);
      const auto& sos_map = ecology_v2_->region_strain_sos_deaths(r);
      const auto& pro_map = ecology_v2_->region_strain_prophage_deaths(r);

      // Union of active strain IDs plus any pruned strain IDs with recorded
      // deaths or stool exports so per-strain sums match region/ledger totals.
      std::set<Int> strain_ids;
      for (const StrainSpecV2& s : active_strains) {
        strain_ids.insert(s.strain_id);
      }
      for (const auto& [sid, d] : tox_map) {
        if (d > 0.0) strain_ids.insert(sid);
      }
      for (const auto& [sid, d] : sos_map) {
        if (d > 0.0) strain_ids.insert(sid);
      }
      for (const auto& [sid, d] : pro_map) {
        if (d > 0.0) strain_ids.insert(sid);
      }
      if (r == kRegionCount - 1) {
        for (const auto& [sid, c] : stool_.cum_strain_counts) {
          if (c > 0.0) strain_ids.insert(sid);
        }
      }

      for (const Int sid : strain_ids) {
        std::string sname;
        ColicinPhenotype ph = ColicinPhenotype::Neutral;
        Int guild_id = 0;
        StrainOrigin origin = StrainOrigin::Seed;
        Real m_tot = 0.0;
        Real l_tot = 0.0;

        if (const auto pos_it = active_pos.find(sid);
            pos_it != active_pos.end()) {
          const size_t s = pos_it->second;
          const StrainSpecV2& sp = active_strains[s];
          sname = sp.name;
          ph = sp.phenotype;
          guild_id = sp.guild_id;
          origin = sp.origin;
          if (s < m_by_s.size()) m_tot = m_by_s[s];
          if (s < l_by_s.size()) l_tot = l_by_s[s];
        } else {
          if (const auto nit = reg.all_names().find(sid);
              nit != reg.all_names().end()) {
            sname = nit->second;
          } else {
            sname = "strain_" + std::to_string(sid);
          }
          ph = reg.phenotype_of(sid).value_or(ColicinPhenotype::Neutral);
          if (const auto oit = reg.all_origins().find(sid);
              oit != reg.all_origins().end()) {
            origin = oit->second;
          }
        }

        const Real m_inner = m_tot * inner_f;
        const Real m_outer = m_tot - m_inner;
        Real st_win = 0.0;
        Real st_cum = 0.0;
        if (r == kRegionCount - 1) {
          if (const auto it = stool_.window_strain_counts.find(sid);
              it != stool_.window_strain_counts.end()) {
            st_win = it->second;
          }
          if (const auto it = stool_.cum_strain_counts.find(sid);
              it != stool_.cum_strain_counts.end()) {
            st_cum = it->second;
          }
        }
        const Real d_tox = ecology_v2_->strain_toxin_deaths(r, sid);
        const Real d_sos = ecology_v2_->strain_sos_deaths(r, sid);
        const Real d_pro = ecology_v2_->strain_prophage_deaths(r, sid);

        out << step_count_ << ',' << time_ << ',' << rname << ',' << sid << ','
            << csv_escape(sname) << ',' << to_string(ph) << ',' << guild_id
            << ',' << to_string(origin) << ',' << m_inner << ',' << m_outer
            << ',' << l_tot << ',' << st_win << ',' << st_cum << ',' << d_tox
            << ',' << d_sos << ',' << d_pro << '\n';
      }
    }
    return;
  }

  // Non-Track-C (legacy / PatchTableV2) per-strain export.
  const size_t n_init = cfg_->initial_strains.size();
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    const RegionState& rs = regions_[idx];
    const char* rname = region_name(static_cast<RegionKind>(r));

    std::vector<Real> m_inner(n_init, 0.0);
    std::vector<Real> m_outer(n_init, 0.0);
    std::vector<Real> l_cells(n_init, 0.0);

    if (rs.segment->genotype_aware_tabulated_active()) {
      for (const Patch& p : rs.segment->patches()) {
        for (size_t s = 0; s < std::min(p.n_inner_by_strain.size(), n_init);
             ++s) {
          m_inner[s] += p.n_inner_by_strain[s];
        }
        for (size_t s = 0; s < std::min(p.n_outer_by_strain.size(), n_init);
             ++s) {
          m_outer[s] += p.n_outer_by_strain[s];
        }
      }
    } else {
      const Real inner_pen = std::max<Real>(
          0.0, regions_cfg_[idx].inner_penetration >= 0.0
                   ? regions_cfg_[idx].inner_penetration
                   : regions_cfg_[idx].mucus_accessibility);
      const Real outer_ret = std::max<Real>(
          0.0, regions_cfg_[idx].outer_retention >= 0.0
                   ? regions_cfg_[idx].outer_retention
                   : 0.5);
      const Real inner_f =
          std::clamp(inner_pen / (inner_pen + 1.0 + outer_ret), 0.0, 1.0);
      rs.segment->for_each_colonist([&](const Agent& a) {
        const size_t s = resolve_strain_index(a);
        if (s < n_init) {
          m_inner[s] += inner_f;
          m_outer[s] += (1.0 - inner_f);
        }
      });
    }

    for (const auto& [lid, lin] : rs.lumen.lineages()) {
      (void)lid;
      const size_t s = resolve_strain_index(lin.exemplar);
      if (s < n_init) {
        l_cells[s] += lin.count;
      }
    }

    const RegionPhenotypeCensus census = region_phenotype_census(r);
    for (size_t s = 0; s < n_init; ++s) {
      const auto& src = cfg_->initial_strains[s];
      const auto sid = static_cast<Int>(s);
      const std::string sname =
          src.name.empty() ? ("strain_" + std::to_string(s)) : src.name;
      const ColicinPhenotype ph = infer_initial_phenotype(src);
      Int gid = src.guild_id;
      if (s < cfg_->layer3.guild_id_by_strain.size()) {
        gid = static_cast<Int>(cfg_->layer3.guild_id_by_strain[s]);
      }
      Real st_win = 0.0;
      Real st_cum = 0.0;
      if (r == kRegionCount - 1) {
        if (const auto it = stool_.window_strain_counts.find(sid);
            it != stool_.window_strain_counts.end()) {
          st_win = it->second;
        }
        if (const auto it = stool_.cum_strain_counts.find(sid);
            it != stool_.cum_strain_counts.end()) {
          st_cum = it->second;
        }
      }
      // Attribute region-level death totals to strain 0 when only 1 strain is
      // present; otherwise split uniformly only if non-zero (legacy segments
      // do not store per-strain death breakdowns).
      const Real share = (n_init > 0) ? (1.0 / static_cast<Real>(n_init)) : 0.0;
      const Real d_tox = census.toxin_kill_deaths_cum * share;
      const Real d_sos = census.sos_lysis_deaths_cum * share;
      const Real d_pro = census.prophage_lytic_deaths_cum * share;

      out << step_count_ << ',' << time_ << ',' << rname << ',' << sid << ','
          << csv_escape(sname) << ',' << to_string(ph) << ',' << gid << ','
          << to_string(StrainOrigin::Seed) << ',' << m_inner[s] << ','
          << m_outer[s] << ',' << l_cells[s] << ',' << st_win << ',' << st_cum
          << ',' << d_tox << ',' << d_sos << ',' << d_pro << '\n';
    }
  }
}

int ColonicChain::run() {
  const auto& c = cfg_->layer3;
  const Real dt = cfg_->time.bio_dt;

  if (!c.timeseries_file.empty() && !c.strain_timeseries_file.empty()) {
    validate_output_file_path(c.timeseries_file);
    validate_output_file_path(c.strain_timeseries_file);
    if (same_output_destination(c.timeseries_file, c.strain_timeseries_file)) {
      throw ConfigError(
          "layer3 timeseries_file and strain_timeseries_file must not resolve "
          "to the same output path: " +
          c.timeseries_file);
    }
  }

  std::ofstream ts;
  if (!c.timeseries_file.empty()) {
    validate_output_file_path(c.timeseries_file);
    ts.open(c.timeseries_file);
    if (!ts) {
      throw IOError("cannot open layer3 timeseries file: " +
                    c.timeseries_file);
    }
    ts << std::setprecision(15);
    ts << kTimeseriesHeader << '\n';
  }

  std::ofstream strain_ts;
  if (!c.strain_timeseries_file.empty()) {
    validate_output_file_path(c.strain_timeseries_file);
    strain_ts.open(c.strain_timeseries_file);
    if (!strain_ts) {
      throw IOError("cannot open layer3 strain_timeseries file: " +
                    c.strain_timeseries_file);
    }
    strain_ts << std::setprecision(15);
    strain_ts << kStrainTimeseriesHeader << '\n';
  }

  while (time_ < cfg_->time.total_time &&
         termination_cause_ == TerminationCause::IncompleteUnknown) {
    step(dt);
    if (termination_cause_ != TerminationCause::IncompleteUnknown) break;
    if (c.summary_interval_steps > 0 &&
        step_count_ % c.summary_interval_steps == 0) {
      if (ts.is_open()) {
        emit_timeseries_row(ts);
      }
      if (strain_ts.is_open()) {
        emit_strain_timeseries_rows(strain_ts);
      }
    }
    if (time_ >= cfg_->time.total_time) {
      terminate(TerminationCause::HorizonReached, "reached configured horizon");
      break;
    }
    if (c.checkpoint_interval_steps > 0 && !c.checkpoint_file.empty() &&
        step_count_ % c.checkpoint_interval_steps == 0) {
      write_checkpoint(c.checkpoint_file);
    }
  }
  if (ts.is_open()) {
    ts.flush();
  }
  if (strain_ts.is_open()) {
    strain_ts.flush();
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

namespace {

void write_patch_table_v2_provenance_json(std::ostream& out,
                                          const Layer3Config& c,
                                          const ColicinEcologyEngine& eco) {
  const auto& pt = *eco.patch_table_v2();
  const auto& prov = pt.provenance();
  const auto& w = eco.stratum_weights();
  out << "    \"patch_table_version\": "
      << json_quote(eco.patch_table_version()) << ",\n";
  out << "    \"patch_table_v2_provenance\": {\n";
  out << "      \"patch_table_version\": "
      << json_quote(eco.patch_table_version()) << ",\n";
  out << "      \"schema_version\": " << json_quote(prov.schema_version)
      << ",\n";
  out << "      \"format_version\": " << prov.format_version << ",\n";
  out << "      \"contract_id\": " << json_quote(prov.contract_id) << ",\n";
  out << "      \"ecr_archival_tag\": " << json_quote(prov.ecr_archival_tag)
      << ",\n";
  out << "      \"gutibm_git_sha\": " << json_quote(prov.git_sha) << ",\n";
  out << "      \"oxygen_preset_hash\": "
      << json_quote(prov.oxygen_preset_hash) << ",\n";
  out << "      \"acid_inhibition_enabled\": "
      << (prov.acid_inhibition_enabled ? "true" : "false") << ",\n";
  out << "      \"stratum_supply_mode\": "
      << json_quote(patch_table_v2_stratum_supply_mode_name(
             c.patch_table_v2_stratum_supply_mode))
      << ",\n";
  out << "      \"stratum_weights\": [" << w[0] << ", " << w[1] << ", "
      << w[2] << "],\n";
  out << "      \"t_unit_source\": "
      << json_quote(eco.any_stratum_t_unit_from_measured_knot()
                        ? "measured_knot_monotone_clamped"
                        : "scalar_fallback")
      << ",\n";
  out << "      \"t_unit_scale\": " << c.patch_table_v2_t_unit_scale << ",\n";
  out << "      \"mc_replicate_seed\": "
      << eco.patch_table_v2_mc_seed() << ",\n";
  out << "      \"prophage_recalibration_status\": "
      << json_quote(std::string(interfaces_v2::to_string(
             pt.colicin_defaults().prophage_recalibration_status)))
      << ",\n";
  out << "      \"biosafety_scope_boundaries\": {";
  if (pt.biosafety_scope_boundaries().has_value()) {
    const auto& bs = *pt.biosafety_scope_boundaries();
    out << "\"conjugation_modeled\": " << bs.conjugation_modeled
        << ", \"transduction_modeled\": "
        << (bs.transduction_modeled ? "true" : "false")
        << ", \"orthogonal_kill_switch_required\": "
        << (bs.orthogonal_kill_switch_required ? "true" : "false");
  } else {
    out << "\"conjugation_modeled\": 0"
        << ", \"transduction_modeled\": false"
        << ", \"orthogonal_kill_switch_required\": true";
  }
  out << "}\n";
  out << "    },\n";
}

}  // namespace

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
  out << "    \"stool_window_s\": " << c.stool_window_s << ",\n";
  out << "    \"flatness_bound\": " << c.flatness_bound << ",\n";
  out << "    \"lumen_seed_cells\": " << c.lumen_seed_cells << ",\n";
  out << "    \"purge_at_s\": " << c.purge_at_s << ",\n";
  out << "    \"purge_fraction\": " << c.purge_fraction << ",\n";
  out << "    \"use_patch_table_v2\": "
      << (c.use_patch_table_v2 ? "true" : "false") << ",\n";
  out << "    \"patch_table_v2_stratum_supply_mode\": "
      << json_quote(patch_table_v2_stratum_supply_mode_name(
             c.patch_table_v2_stratum_supply_mode))
      << ",\n";
  out << "    \"patch_table_v2_mc_replicate_seed\": "
      << c.patch_table_v2_mc_replicate_seed << ",\n";
  out << "    \"patch_table_v2_t_unit_scale\": "
      << c.patch_table_v2_t_unit_scale << ",\n";
  out << "    \"use_dualzone_150um_stratum\": "
      << (c.use_dualzone_150um_stratum ? "true" : "false") << ",\n";
  out << "    \"deposit_stratum\": "
      << json_quote(deposit_stratum_name(c.deposit_stratum)) << ",\n";
  out << "    \"interfaces_v2_mode\": "
      << (c.is_interfaces_v2_active() ? "true" : "false") << ",\n";
  out << "    \"ecology_v2_enabled\": "
      << (c.ecology_v2_enabled ? "true" : "false") << ",\n";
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
  out << "    \"cohousing_n_hosts\": " << c.cohousing_n_hosts << ",\n";
  out << "    \"coprophagy_transfer_rate_per_day\": "
      << c.coprophagy_transfer_rate_per_day << ",\n";
  out << "    \"coprophagy_bolus_cells\": " << c.coprophagy_bolus_cells
      << ",\n";
  if (ecology_v2_ != nullptr && ecology_v2_->patch_table_v2_coupled() &&
      ecology_v2_->patch_table_v2() != nullptr) {
    write_patch_table_v2_provenance_json(out, c, *ecology_v2_);
  } else if (ecology_v2_ != nullptr) {
    out << "    \"patch_table_version\": "
        << json_quote(ecology_v2_->patch_table_version()) << ",\n";
  }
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
        << applied_exit_scale(r)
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
      << "    \"luminal_immigrations\": " << ledger_.luminal_immigrations
      << ",\n"
      << "    \"stool_exports\": " << ledger_.stool_exports << ",\n"
      << "    \"luminal_deaths\": " << ledger_.luminal_deaths << ",\n"
      << "    \"mucosal_toxin_deaths\": " << ledger_.mucosal_toxin_deaths
      << ",\n"
      << "    \"mucosal_sos_deaths\": " << ledger_.mucosal_sos_deaths << ",\n"
      << "    \"mucosal_prophage_deaths\": "
      << ledger_.mucosal_prophage_deaths << ",\n"
      << "    \"luminal_toxin_deaths\": " << ledger_.luminal_toxin_deaths
      << ",\n"
      << "    \"luminal_sos_deaths\": " << ledger_.luminal_sos_deaths << ",\n"
      << "    \"luminal_prophage_deaths\": "
      << ledger_.luminal_prophage_deaths << ",\n"
      << "    \"mutation_conversions\": " << ledger_.mutation_conversions
      << ",\n"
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
    const Real patch_cells_rep =
        (ecology_v2_ != nullptr)
            ? ecology_v2_->region_mucosal_total(r)
            : static_cast<Real>(obs.patch_cells);
    const Real fraction =
        obs.segment_mean_cfu_ml / regions_cfg_[idx].flora_density_cfu_ml;
    out << "      {\"name\": "
        << json_quote(region_name(static_cast<RegionKind>(r)))
        << ", \"occupancy_frac\": " << cobs.active_occupancy_frac
        << ", \"patch_cells\": " << patch_cells_rep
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

namespace {

void write_stool_group(hid_t fid, const StoolFluxCompartment& stool) {
  make_group(fid, "/stool");
  std::set<TagID> all_ids;
  for (const auto& [id, c] : stool.cum_lineage_counts) {
    (void)c;
    all_ids.insert(id);
  }
  for (const auto& [id, c] : stool.window_lineage_counts) {
    (void)c;
    all_ids.insert(id);
  }
  std::vector<int64_t> lineage_ids;
  std::vector<int64_t> strain_ids;
  std::vector<double> window_counts;
  std::vector<double> cum_counts;
  lineage_ids.reserve(all_ids.size());
  strain_ids.reserve(all_ids.size());
  window_counts.reserve(all_ids.size());
  cum_counts.reserve(all_ids.size());

  for (const TagID id : all_ids) {
    lineage_ids.push_back(static_cast<int64_t>(id));
    Int sid = 0;
    if (const auto it = stool.lineage_strain_ids.find(id);
        it != stool.lineage_strain_ids.end()) {
      sid = it->second;
    }
    strain_ids.push_back(static_cast<int64_t>(sid));
    double wc = 0.0;
    if (const auto it = stool.window_lineage_counts.find(id);
        it != stool.window_lineage_counts.end()) {
      wc = it->second;
    }
    double cc = 0.0;
    if (const auto it = stool.cum_lineage_counts.find(id);
        it != stool.cum_lineage_counts.end()) {
      cc = it->second;
    }
    window_counts.push_back(wc);
    cum_counts.push_back(cc);
  }

  write_scalar_i64(fid, "/stool/n_lineages",
                   static_cast<int64_t>(lineage_ids.size()));
  write_vec(fid, "/stool/lineage_ids", H5T_NATIVE_INT64, lineage_ids);
  write_vec(fid, "/stool/lineage_strain_ids", H5T_NATIVE_INT64, strain_ids);
  write_vec(fid, "/stool/window_counts", H5T_NATIVE_DOUBLE, window_counts);
  write_vec(fid, "/stool/cum_counts", H5T_NATIVE_DOUBLE, cum_counts);
  write_scalar_f64(fid, "/stool/window_start_s", stool.window_start_s);
  write_scalar_f64(fid, "/stool/window_end_s", stool.window_end_s);
  write_scalar_f64(fid, "/stool/total_stool_exports",
                   stool.total_stool_exports);
  write_scalar_f64(fid, "/stool/pre_v4_unallocated_exports",
                   stool.pre_v4_unallocated_exports);
}

void read_stool_group(hid_t fid, StoolFluxCompartment& stool) {
  stool.clear();
  const int64_t n = read_scalar_i64(fid, "/stool/n_lineages");
  const auto lineage_ids =
      read_vec<int64_t>(fid, "/stool/lineage_ids", H5T_NATIVE_INT64);
  const auto strain_ids =
      read_vec<int64_t>(fid, "/stool/lineage_strain_ids", H5T_NATIVE_INT64);
  const auto window_counts =
      read_vec<double>(fid, "/stool/window_counts", H5T_NATIVE_DOUBLE);
  const auto cum_counts =
      read_vec<double>(fid, "/stool/cum_counts", H5T_NATIVE_DOUBLE);
  if (static_cast<int64_t>(lineage_ids.size()) != n ||
      static_cast<int64_t>(strain_ids.size()) != n ||
      static_cast<int64_t>(window_counts.size()) != n ||
      static_cast<int64_t>(cum_counts.size()) != n) {
    throw HDF5Error("layer3 checkpoint /stool arrays inconsistent");
  }
  stool.window_start_s = read_scalar_f64(fid, "/stool/window_start_s");
  stool.window_end_s = read_scalar_f64(fid, "/stool/window_end_s");
  stool.total_stool_exports =
      read_scalar_f64(fid, "/stool/total_stool_exports");
  stool.pre_v4_unallocated_exports =
      read_scalar_f64_opt(fid, "/stool/pre_v4_unallocated_exports", 0.0);
  for (int64_t i = 0; i < n; ++i) {
    const auto idx = static_cast<size_t>(i);
    const auto lid = static_cast<TagID>(lineage_ids[idx]);
    const auto sid = static_cast<Int>(strain_ids[idx]);
    stool.lineage_strain_ids[lid] = sid;
    if (window_counts[idx] > 0.0) {
      stool.window_lineage_counts[lid] = window_counts[idx];
      stool.window_strain_counts[sid] += window_counts[idx];
    }
    if (cum_counts[idx] > 0.0) {
      stool.cum_lineage_counts[lid] = cum_counts[idx];
      stool.cum_strain_counts[sid] += cum_counts[idx];
    }
  }
}

}  // namespace

void LumenCompartment::write_state(hid_t fid,
                                   const std::string& prefix) const {
  auto p = [&](const char* leaf) { return prefix + "/" + leaf; };
  make_group(fid, prefix);
  write_scalar_f64(fid, p("carbon_mol_m3").c_str(),
                   scalars_.carbon_mol_m3);
  write_scalar_f64(fid, p("acetate_mol_m3").c_str(),
                   scalars_.acetate_mol_m3);
  const std::vector<double> tox_v(scalars_.lumen_toxin_mol_m3.begin(),
                                  scalars_.lumen_toxin_mol_m3.end());
  write_vec(fid, p("lumen_toxin_mol_m3").c_str(), H5T_NATIVE_DOUBLE, tox_v);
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
  scalars_.lumen_toxin_mol_m3 = {0.0, 0.0, 0.0, 0.0};
  if (const std::string tox_path = gp("lumen_toxin_mol_m3");
      H5Lexists(fid, tox_path.c_str(), H5P_DEFAULT) > 0) {
    const auto tox_v =
        read_vec<double>(fid, tox_path.c_str(), H5T_NATIVE_DOUBLE);
    for (size_t k = 0; k < std::min<size_t>(4, tox_v.size()); ++k) {
      scalars_.lumen_toxin_mol_m3[k] = tox_v[k];
    }
  }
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
    const Layer3Config& c = cfg_->layer3;
    write_scalar_i64(fg.f, "/format_version", 4);
    write_scalar_i64(fg.f, "/seed", static_cast<int64_t>(cfg_->seed));
    write_scalar_f64(fg.f, "/time", time_);
    write_scalar_i64(fg.f, "/step_count", step_count_);
    write_scalar_i64(fg.f, "/purged_flag", purged_ ? 1 : 0);

    make_group(fg.f, "/metadata");
    write_scalar_str(fg.f, "/metadata/contract_id", "INTERFACES_V2_STAGE1_V4");
    write_scalar_str(fg.f, "/metadata/coupling_mode",
                     interfaces_v2::to_string(c.coupling_mode));
    write_scalar_i64(fg.f, "/metadata/acid_inhibition_enabled",
                     cfg_->fixes.metabolism.acid_inhibition_enabled ? 1 : 0);
    write_scalar_str(fg.f, "/metadata/mucosal_ph_mode",
                     interfaces_v2::to_string(c.mucosal_ph_mode));
    write_scalar_f64(fg.f, "/metadata/bio_dt_s", cfg_->time.bio_dt);
    write_scalar_f64(fg.f, "/metadata/ecological_macro_dt_s",
                     c.ecological_macro_dt_s);
    write_scalar_str(fg.f, "/metadata/t_unit_recalibration_status",
                     c.t_unit_recalibration_status);
    write_scalar_str(fg.f, "/metadata/prophage_recalibration_status",
                     c.prophage_recalibration_status);
    write_scalar_i64(fg.f, "/metadata/ecology_v2_enabled",
                     ecology_v2_ != nullptr ? 1 : 0);
    write_scalar_f64(fg.f, "/metadata/stool_window_s", c.stool_window_s);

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
    write_scalar_f64(fg.f, "/ledger/mucosal_toxin_deaths",
                     ledger_.mucosal_toxin_deaths);
    write_scalar_f64(fg.f, "/ledger/mucosal_sos_deaths",
                     ledger_.mucosal_sos_deaths);
    write_scalar_f64(fg.f, "/ledger/mucosal_prophage_deaths",
                     ledger_.mucosal_prophage_deaths);
    write_scalar_f64(fg.f, "/ledger/luminal_toxin_deaths",
                     ledger_.luminal_toxin_deaths);
    write_scalar_f64(fg.f, "/ledger/luminal_sos_deaths",
                     ledger_.luminal_sos_deaths);
    write_scalar_f64(fg.f, "/ledger/luminal_prophage_deaths",
                     ledger_.luminal_prophage_deaths);
    write_scalar_f64(fg.f, "/ledger/luminal_immigrations",
                     ledger_.luminal_immigrations);
    write_scalar_i64(fg.f, "/ledger/mutation_conversions",
                     static_cast<int64_t>(ledger_.mutation_conversions));
    write_scalar_f64(fg.f, "/ledger/colicin_release_lyses_mucosal",
                     ledger_.colicin_release_lyses_mucosal);
    write_scalar_f64(fg.f, "/ledger/colicin_release_lyses_luminal",
                     ledger_.colicin_release_lyses_luminal);
    write_scalar_f64(fg.f, "/ledger/coprophagy_ingested_cells",
                     ledger_.coprophagy_ingested_cells);
    write_scalar_f64(fg.f, "/ledger/coprophagy_exported_cells",
                     ledger_.coprophagy_exported_cells);

    write_stool_group(fg.f, stool_);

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

    if (ecology_v2_ != nullptr) {
      ecology_v2_->write_state(fg.f, "/ecology");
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
  const int64_t fmt = read_scalar_i64(fg.f, "/format_version");
  if (fmt != 3 && fmt != 4) {
    throw HDF5Error(std::format(
        "layer3 checkpoint format_version mismatch (expected 3 or 4, got {})",
        fmt));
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
    rs.exit_upscale = read_scalar_f64_opt(fg.f, base + "/exit_upscale", 0.0);
    rs.cont_mucosal_births =
        read_scalar_f64_opt(fg.f, base + "/cont_mucosal_births", 0.0);
    rs.cont_mucosal_deaths =
        read_scalar_f64_opt(fg.f, base + "/cont_mucosal_deaths", 0.0);
    rs.lumen.read_state(fg.f, base + "/lumen");
    wire_region(r);
  }

  purged_ = read_scalar_i64(fg.f, "/purged_flag") != 0;
  time_ = read_scalar_f64(fg.f, "/time");
  step_count_ = read_scalar_i64(fg.f, "/step_count");

  const bool has_v4_stool =
      (fmt >= 4 && H5Lexists(fg.f, "/stool", H5P_DEFAULT) > 0);
  if (has_v4_stool) {
    read_stool_group(fg.f, stool_);
  } else {
    stool_.clear();
    stool_.window_start_s = time_;
    stool_.window_end_s = time_;
  }

  ecology_v2_.reset();
  if (cfg.layer3.ecology_v2_enabled) {
    if (fmt < 4 || H5Lexists(fg.f, "/ecology", H5P_DEFAULT) <= 0) {
      throw HDF5Error(
          "layer3 Track C checkpoint restore requires format_version=4 with "
          "/ecology group");
    }
    auto shared_pt_v2 = load_shared_patch_table_v2(cfg);
    ecology_v2_ = std::make_unique<ColicinEcologyEngine>();
    ecology_v2_->init(cfg, regions_cfg_, std::move(shared_pt_v2));
    ecology_v2_->read_state(fg.f, "/ecology");
    sync_from_ecology_v2();
  } else {
    ledger_ = {};
    ledger_.initial_cells = read_scalar_f64(fg.f, "/ledger/initial_cells");
    refresh_mucosal_ledger();
    ledger_.luminal_births =
        read_scalar_f64(fg.f, "/ledger/luminal_births");
    ledger_.stool_exports = read_scalar_f64(fg.f, "/ledger/stool_exports");
    ledger_.luminal_deaths =
        read_scalar_f64(fg.f, "/ledger/luminal_deaths");
    ledger_.purged = read_scalar_f64(fg.f, "/ledger/purged");
    ledger_.mucosal_toxin_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/mucosal_toxin_deaths", 0.0);
    ledger_.mucosal_sos_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/mucosal_sos_deaths", 0.0);
    ledger_.mucosal_prophage_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/mucosal_prophage_deaths", 0.0);
    ledger_.luminal_toxin_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/luminal_toxin_deaths", 0.0);
    ledger_.luminal_sos_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/luminal_sos_deaths", 0.0);
    ledger_.luminal_prophage_deaths =
        read_scalar_f64_opt(fg.f, "/ledger/luminal_prophage_deaths", 0.0);
    ledger_.luminal_immigrations =
        read_scalar_f64_opt(fg.f, "/ledger/luminal_immigrations", 0.0);
    ledger_.mutation_conversions = static_cast<Int>(
        read_scalar_i64_opt(fg.f, "/ledger/mutation_conversions", 0));
    ledger_.colicin_release_lyses_mucosal =
        read_scalar_f64_opt(fg.f, "/ledger/colicin_release_lyses_mucosal", 0.0);
    ledger_.colicin_release_lyses_luminal =
        read_scalar_f64_opt(fg.f, "/ledger/colicin_release_lyses_luminal", 0.0);
    ledger_.coprophagy_ingested_cells =
        read_scalar_f64_opt(fg.f, "/ledger/coprophagy_ingested_cells", 0.0);
    ledger_.coprophagy_exported_cells =
        read_scalar_f64_opt(fg.f, "/ledger/coprophagy_exported_cells", 0.0);
  }

  if (!has_v4_stool) {
    stool_.pre_v4_unallocated_exports = ledger_.stool_exports;
    stool_.total_stool_exports = ledger_.stool_exports;
  }

  restored_from_checkpoint_ = true;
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
