/* -----------------------------------------------------------------------
   GutIBM – Layer-3 Multi-Host Co-Housing Cage Engine implementation.
   ----------------------------------------------------------------------- */

#include "cohousing_cage.h"

#include "error.h"
#include "h5_util.h"
#include "path_utils.h"
#include "random.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <numeric>
#include <random>
#include <set>

namespace gutibm {

namespace {

constexpr uint64_t kSaltCoprophagy = 0x434F50524F504841ULL;  // "COPROPHA"
constexpr uint64_t kSaltCoprophagyBolus = 0x434F50424F4C5553ULL;  // "COPBOLUS"
constexpr Real kDiscreteBolusThreshold = 100.0;

const char* const kCageTimeseriesHeader =
    "step,time_s,day,n_hosts,host_id,host_seed,host_stocks,"
    "host_c_cells,host_s_cells,host_r_cells,"
    "host_c_frac,host_s_frac,host_r_frac,"
    "host_stool_gross_cum,host_coprophagy_ingested_cum,"
    "host_coprophagy_exported_cum,"
    "cage_stocks,cage_c_cells,cage_s_cells,cage_r_cells,"
    "cage_c_frac,cage_s_frac,cage_r_frac,cage_csr_coexistence,"
    "cage_coprophagy_ingested_cum,cage_coprophagy_exported_cum,"
    "cage_coprophagy_events_cum,cage_ledger_ok";

std::string csv_escape(const std::string& s) {
  if (s.find_first_of(",\"\n\r") == std::string::npos) {
    return s;
  }
  std::string out = "\"";
  for (const char ch : s) {
    if (ch == '"') {
      out += "\"\"";
    } else {
      out.push_back(ch);
    }
  }
  out.push_back('"');
  return out;
}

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

Int draw_poisson_events(RNG& rng, Real lambda) {
  if (lambda <= 0.0 || !std::isfinite(lambda)) return 0;
  std::poisson_distribution<int64_t> pdist(lambda);
  return static_cast<Int>(pdist(rng.engine()));
}

void validate_single_host_strain_list(const std::vector<Int>& host_strains,
                                      Int n_strains) {
  if (host_strains.empty()) {
    throw ConfigError(
        "layer3.cohousing_initial_host_strains entries must be non-empty");
  }
  std::set<Int> seen;
  for (const Int sid : host_strains) {
    if (sid < 0 || sid >= n_strains) {
      throw ConfigError(
          "layer3.cohousing_initial_host_strains index out of range");
    }
    if (!seen.insert(sid).second) {
      throw ConfigError(
          "layer3.cohousing_initial_host_strains contains duplicate strain index");
    }
  }
}

void validate_initial_host_strains(const Layer3Config& c, Int n_strains) {
  if (c.cohousing_initial_host_strains.empty()) {
    return;
  }
  if (c.cohousing_initial_host_strains.size() !=
      static_cast<size_t>(c.cohousing_n_hosts)) {
    throw ConfigError(
        "layer3.cohousing_initial_host_strains length must equal "
        "layer3.cohousing_n_hosts");
  }
  for (const auto& host_strains : c.cohousing_initial_host_strains) {
    validate_single_host_strain_list(host_strains, n_strains);
  }
}

SimulationConfig make_host_config(const SimulationConfig& base_cfg,
                                  size_t host_idx, uint64_t host_seed) {
  SimulationConfig hcfg = base_cfg;
  hcfg.seed = host_seed;
  hcfg.layer3.cohousing_n_hosts = 1;
  hcfg.layer3.cohousing_initial_host_strains.clear();

  if (base_cfg.layer3.cohousing_initial_host_strains.empty()) {
    return hcfg;
  }
  const auto& active = base_cfg.layer3.cohousing_initial_host_strains[host_idx];
  const std::set<Int> active_set(active.begin(), active.end());
  for (size_t s = 0; s < hcfg.initial_strains.size(); ++s) {
    if (!active_set.contains(static_cast<Int>(s))) {
      hcfg.initial_strains[s].count = 0;
    } else if (hcfg.initial_strains[s].count <= 0) {
      hcfg.initial_strains[s].count = 1;
    }
  }
  return hcfg;
}

struct AggRegionMetrics {
  Real occ_sum = 0.0;
  Real patch_cells = 0.0;
  Real pool_cells = 0.0;
  Real births_cum = 0.0;
  Real lumen_cells = 0.0;
  Int lumen_lineages = 0;
  Real mu_sum = 0.0;
  Real carbon_sum = 0.0;
  Real acetate_sum = 0.0;
  Real occ_dens_sum = 0.0;
  Real exit_scale_sum = 0.0;
  int hapc_any = 0;
  RegionPhenotypeCensus cen;
};

void accumulate_region_census(RegionPhenotypeCensus& dst,
                              const RegionPhenotypeCensus& src) {
  dst.mucosa_c_cells += src.mucosa_c_cells;
  dst.mucosa_s_cells += src.mucosa_s_cells;
  dst.mucosa_r_cells += src.mucosa_r_cells;
  dst.lumen_c_cells += src.lumen_c_cells;
  dst.lumen_s_cells += src.lumen_s_cells;
  dst.lumen_r_cells += src.lumen_r_cells;
  dst.stool_window_c_cells += src.stool_window_c_cells;
  dst.stool_window_s_cells += src.stool_window_s_cells;
  dst.stool_window_r_cells += src.stool_window_r_cells;
  dst.toxin_kill_deaths_cum += src.toxin_kill_deaths_cum;
  dst.sos_lysis_deaths_cum += src.sos_lysis_deaths_cum;
  dst.prophage_lytic_deaths_cum += src.prophage_lytic_deaths_cum;
  dst.mucosa_inner_cells += src.mucosa_inner_cells;
  dst.mucosa_outer_cells += src.mucosa_outer_cells;
}

void accumulate_host_region_metrics(const ColonicChain& chain, Int r,
                                    AggRegionMetrics& agg) {
  const auto idx = static_cast<size_t>(r);
  const RegionMucosalCouplingObservables cobs =
      chain.region_coupling_observables(r);
  const LumenObservables lobs = chain.lumen_observables(r);

  agg.occ_sum += cobs.active_occupancy_frac;
  agg.occ_dens_sum += cobs.local_occupied_density_per_mm2;
  agg.exit_scale_sum += cobs.exit_scale;
  if (const ColicinEcologyEngine* eco = chain.ecology_v2(); eco != nullptr) {
    agg.patch_cells += eco->region_mucosal_total(r);
    agg.births_cum += eco->region_mucosal_births(r);
  } else {
    const SegmentObservables sobs = chain.region(r).segment.observables();
    agg.patch_cells += static_cast<Real>(sobs.patch_cells);
    agg.pool_cells += static_cast<Real>(sobs.pool_cells);
    agg.births_cum += static_cast<Real>(chain.region(r).segment.ledger().births);
  }
  agg.lumen_cells += lobs.total_cells;
  agg.lumen_lineages += lobs.n_lineages;
  agg.mu_sum += lobs.mean_mu_per_s;
  agg.carbon_sum += lobs.scalars.carbon_mol_m3;
  agg.acetate_sum += lobs.scalars.acetate_mol_m3;
  if (chain.last_hapc().fired && chain.last_hapc().regions[idx]) {
    agg.hapc_any = 1;
  }
  accumulate_region_census(agg.cen, chain.region_phenotype_census(r));
}

struct AggStrainRow {
  Int strain_id = 0;
  std::string name;
  ColicinPhenotype phenotype = ColicinPhenotype::Neutral;
  Int guild_id = 0;
  StrainOrigin origin = StrainOrigin::Seed;
  Real mucosa_inner = 0.0;
  Real mucosa_outer = 0.0;
  Real lumen_cells = 0.0;
  Real stool_window = 0.0;
  Real stool_cum = 0.0;
  Real tox_deaths = 0.0;
  Real sos_deaths = 0.0;
  Real pro_deaths = 0.0;
};

ColicinPhenotype infer_legacy_phenotype(
    const SimulationConfig::InitialStrain& src) {
  if (const auto ph = colicin_phenotype_from_string(src.phenotype);
      ph.has_value()) {
    return *ph;
  }
  return src.plasmids.empty() ? ColicinPhenotype::Neutral
                              : ColicinPhenotype::Producer;
}

void insert_map_keys(const std::map<Int, Real>& m, std::set<Int>& out) {
  for (const auto& [sid, val] : m) {
    (void)val;
    out.insert(sid);
  }
}

std::set<Int> collect_eco_v2_strain_ids(const ColonicChain& chain,
                                        const ColicinEcologyEngine& eco,
                                        Int r) {
  std::set<Int> sids;
  for (const auto& s : eco.registry().strains()) {
    sids.insert(s.strain_id);
  }
  insert_map_keys(eco.region_strain_toxin_deaths(r), sids);
  insert_map_keys(eco.region_strain_sos_deaths(r), sids);
  insert_map_keys(eco.region_strain_prophage_deaths(r), sids);
  if (r == kRegionCount - 1) {
    insert_map_keys(chain.stool().cum_strain_counts, sids);
  }
  return sids;
}

void populate_extinct_strain_metadata(const StrainRegistry& reg, Int sid,
                                      AggStrainRow& row) {
  if (!row.name.empty()) {
    return;
  }
  const auto nit = reg.all_names().find(sid);
  row.name = (nit != reg.all_names().end())
                 ? nit->second
                 : ("strain_" + std::to_string(sid));
  if (const auto ph = reg.phenotype_of(sid); ph.has_value()) {
    row.phenotype = *ph;
  }
  if (const auto oit = reg.all_origins().find(sid);
      oit != reg.all_origins().end()) {
    row.origin = oit->second;
  }
}

void add_stool_strain_counts(const ColonicChain& chain, Int r, Int sid,
                             AggStrainRow& row) {
  if (r != kRegionCount - 1) {
    return;
  }
  if (const auto it = chain.stool().window_strain_counts.find(sid);
      it != chain.stool().window_strain_counts.end()) {
    row.stool_window += it->second;
  }
  if (const auto it = chain.stool().cum_strain_counts.find(sid);
      it != chain.stool().cum_strain_counts.end()) {
    row.stool_cum += it->second;
  }
}

void accumulate_eco_v2_host_strains(const ColonicChain& chain,
                                    const ColicinEcologyEngine& eco, Int r,
                                    std::map<Int, AggStrainRow>& agg) {
  const auto& reg = eco.registry();
  const auto& active = reg.strains();
  const auto m_by_s = eco.region_mucosal_by_strain(r);
  const auto l_by_s = eco.region_luminal_by_strain(r);
  const Real inner_f = eco.region_inner_mucus_fraction(r);

  std::map<Int, size_t> pos;
  for (size_t s = 0; s < active.size(); ++s) {
    pos[active[s].strain_id] = s;
  }
  for (const Int sid : collect_eco_v2_strain_ids(chain, eco, r)) {
    AggStrainRow& row = agg[sid];
    row.strain_id = sid;
    if (const auto pit = pos.find(sid); pit != pos.end()) {
      const StrainSpecV2& sp = active[pit->second];
      if (row.name.empty()) {
        row.name = sp.name;
        row.phenotype = sp.phenotype;
        row.guild_id = sp.guild_id;
        row.origin = sp.origin;
      }
      const Real m_tot = m_by_s[pit->second];
      row.mucosa_inner += m_tot * inner_f;
      row.mucosa_outer += m_tot * (1.0 - inner_f);
      row.lumen_cells += l_by_s[pit->second];
    } else {
      populate_extinct_strain_metadata(reg, sid, row);
    }
    add_stool_strain_counts(chain, r, sid, row);
    row.tox_deaths += eco.strain_toxin_deaths(r, sid);
    row.sos_deaths += eco.strain_sos_deaths(r, sid);
    row.pro_deaths += eco.strain_prophage_deaths(r, sid);
  }
}

void accumulate_legacy_host_strains(const ColonicChain& chain, Int r,
                                    std::map<Int, AggStrainRow>& agg) {
  const size_t n_init = chain.config().initial_strains.size();
  for (size_t s = 0; s < n_init; ++s) {
    const auto sid = static_cast<Int>(s);
    AggStrainRow& row = agg[sid];
    row.strain_id = sid;
    if (row.name.empty()) {
      const auto& src = chain.config().initial_strains[s];
      row.name = src.name.empty() ? ("strain_" + std::to_string(s)) : src.name;
      row.phenotype = infer_legacy_phenotype(src);
      row.guild_id = src.guild_id;
      row.origin = StrainOrigin::Seed;
    }
    add_stool_strain_counts(chain, r, sid, row);
  }
  const auto rv = chain.region(r);
  for (const auto& [lid, lin] : rv.lumen.lineages()) {
    (void)lid;
    const auto sid = static_cast<Int>(lin.exemplar.identity.type);
    if (sid >= 0 && static_cast<size_t>(sid) < n_init) {
      agg[sid].lumen_cells += lin.count;
    }
  }
}

std::ofstream open_csv_stream(const std::filesystem::path& path,
                              const char* header, const char* label) {
  validate_output_file_path(path);
  std::ofstream out(path);
  if (!out) {
    throw IOError(std::string("cannot open ") + label + ": " + path.string());
  }
  out << std::setprecision(15) << header << '\n';
  return out;
}

std::filesystem::path normalize_cage_output_path(
    const std::filesystem::path& path) {
  std::error_code ec;
  const std::filesystem::path canonical =
      std::filesystem::weakly_canonical(path, ec);
  if (!ec) return canonical;
  return std::filesystem::absolute(path, ec).lexically_normal();
}

bool same_cage_output_destination(const std::filesystem::path& lhs,
                                  const std::filesystem::path& rhs) {
  if (lhs.empty() || rhs.empty()) return false;
  if (normalize_cage_output_path(lhs) == normalize_cage_output_path(rhs)) {
    return true;
  }
  std::error_code ec1;
  std::error_code ec2;
  if (std::filesystem::exists(lhs, ec1) && std::filesystem::exists(rhs, ec2)) {
    std::error_code eq_ec;
    return std::filesystem::equivalent(lhs, rhs, eq_ec) && !eq_ec;
  }
  return false;
}

void validate_distinct_cage_outputs(
    const std::vector<std::pair<std::string, std::filesystem::path>>& outputs) {
  for (size_t i = 0; i < outputs.size(); ++i) {
    validate_output_file_path(outputs[i].second);
    for (size_t j = i + 1; j < outputs.size(); ++j) {
      if (same_cage_output_destination(outputs[i].second, outputs[j].second)) {
        throw IOError("cohousing output path collision between " +
                      outputs[i].first + " and " + outputs[j].first + ": " +
                      outputs[i].second.string());
      }
    }
  }
}

struct CageTelemetryStreams {
  std::ofstream agg_ts;
  std::ofstream cage_ts;
  std::vector<std::ofstream> host_ts;
  std::ofstream agg_strain_ts;
  std::vector<std::ofstream> host_strain_ts;

  void open(const Layer3Config& c, size_t n_hosts) {
    host_ts.resize(n_hosts);
    host_strain_ts.resize(n_hosts);

    std::vector<std::pair<std::string, std::filesystem::path>> planned;
    std::filesystem::path cage_path;
    std::vector<std::filesystem::path> host_ts_paths;
    std::vector<std::filesystem::path> host_strain_paths;

    if (!c.timeseries_file.empty()) {
      planned.emplace_back("timeseries_file", c.timeseries_file);
      cage_path =
          MultiHostCageDriver::derive_cage_timeseries_path(c.timeseries_file);
      planned.emplace_back("cage_timeseries", cage_path);
      host_ts_paths.reserve(n_hosts);
      for (size_t h = 0; h < n_hosts; ++h) {
        auto hp =
            MultiHostCageDriver::derive_host_file_path(c.timeseries_file, h);
        planned.emplace_back("host_timeseries_" + std::to_string(h), hp);
        host_ts_paths.push_back(std::move(hp));
      }
    }
    if (!c.strain_timeseries_file.empty()) {
      planned.emplace_back("strain_timeseries_file", c.strain_timeseries_file);
      host_strain_paths.reserve(n_hosts);
      for (size_t h = 0; h < n_hosts; ++h) {
        auto sp = MultiHostCageDriver::derive_host_file_path(
            c.strain_timeseries_file, h);
        planned.emplace_back("host_strain_timeseries_" + std::to_string(h), sp);
        host_strain_paths.push_back(std::move(sp));
      }
    }
    if (!c.provenance_file.empty()) {
      planned.emplace_back("provenance_file", c.provenance_file);
    }
    if (!c.checkpoint_file.empty()) {
      planned.emplace_back("checkpoint_file", c.checkpoint_file);
    }
    validate_distinct_cage_outputs(planned);

    if (!c.timeseries_file.empty()) {
      agg_ts = open_csv_stream(c.timeseries_file,
                               ColonicChain::timeseries_header(),
                               "cohousing timeseries file");
      cage_ts = open_csv_stream(cage_path, kCageTimeseriesHeader,
                                "cohousing cage_timeseries file");
      for (size_t h = 0; h < n_hosts; ++h) {
        host_ts[h] = open_csv_stream(host_ts_paths[h],
                                     ColonicChain::timeseries_header(),
                                     "host timeseries file");
      }
    }
    if (!c.strain_timeseries_file.empty()) {
      agg_strain_ts = open_csv_stream(c.strain_timeseries_file,
                                      ColonicChain::strain_timeseries_header(),
                                      "cohousing strain_timeseries file");
      for (size_t h = 0; h < n_hosts; ++h) {
        host_strain_ts[h] = open_csv_stream(
            host_strain_paths[h], ColonicChain::strain_timeseries_header(),
            "host strain_timeseries file");
      }
    }
  }

  void flush() {
    if (agg_ts.is_open()) {
      agg_ts.flush();
      cage_ts.flush();
      for (auto& f : host_ts) f.flush();
    }
    if (agg_strain_ts.is_open()) {
      agg_strain_ts.flush();
      for (auto& f : host_strain_ts) f.flush();
    }
  }
};

#ifdef GUTIBM_HDF5
void write_cage_ckpt_metadata(hid_t file_id, const SimulationConfig& base_cfg,
                              size_t n_hosts) {
  const Layer3Config& c = base_cfg.layer3;
  h5::make_group(file_id, "/metadata");
  h5::write_scalar_str(file_id, "/metadata/contract_id",
                       "INTERFACES_V2_STAGE1_V4");
  h5::write_scalar_i64(file_id, "/metadata/cohousing_n_hosts",
                       static_cast<int64_t>(n_hosts));
  h5::write_scalar_f64(file_id, "/metadata/coprophagy_transfer_rate_per_day",
                       c.coprophagy_transfer_rate_per_day);
  h5::write_scalar_f64(file_id, "/metadata/coprophagy_bolus_cells",
                       c.coprophagy_bolus_cells);
  h5::write_scalar_f64(file_id, "/metadata/coprophagy_pellet_halflife_h",
                       c.coprophagy_pellet_halflife_h);
  h5::write_scalar_f64(file_id, "/metadata/bio_dt_s", base_cfg.time.bio_dt);
  h5::write_scalar_str(file_id, "/metadata/t_unit_recalibration_status",
                       c.t_unit_recalibration_status);
  h5::write_scalar_str(file_id, "/metadata/prophage_recalibration_status",
                       c.prophage_recalibration_status);
  h5::write_scalar_i64(file_id, "/metadata/ecology_v2_enabled",
                       c.ecology_v2_enabled ? 1 : 0);
  h5::write_scalar_f64(file_id, "/metadata/stool_window_s", c.stool_window_s);
}

void write_cage_ckpt_ledger(hid_t file_id, const CageLedger& ledger) {
  h5::make_group(file_id, "/ledger");
  h5::write_scalar_f64(file_id, "/ledger/initial_cells", ledger.initial_cells);
  h5::write_scalar_f64(file_id, "/ledger/mucosal_births",
                       ledger.mucosal_births);
  h5::write_scalar_f64(file_id, "/ledger/luminal_births",
                       ledger.luminal_births);
  h5::write_scalar_f64(file_id, "/ledger/mucosal_exit_upscale",
                       ledger.mucosal_exit_upscale);
  h5::write_scalar_f64(file_id, "/ledger/luminal_immigrations",
                       ledger.luminal_immigrations);
  h5::write_scalar_f64(file_id, "/ledger/stool_exports",
                       ledger.gross_stool_exports);
  h5::write_scalar_f64(file_id, "/ledger/net_stool_exports",
                       ledger.net_stool_exports());
  h5::write_scalar_f64(file_id, "/ledger/coprophagy_ingested_cells",
                       ledger.coprophagy_ingested_cells);
  h5::write_scalar_f64(file_id, "/ledger/coprophagy_exported_cells",
                       ledger.coprophagy_exported_cells);
  h5::write_scalar_f64(file_id, "/ledger/coprophagy_pellet_cleared_cells",
                       ledger.coprophagy_pellet_cleared_cells);
  h5::write_scalar_i64(file_id, "/ledger/coprophagy_events",
                       static_cast<int64_t>(ledger.coprophagy_events));
  h5::write_scalar_f64(file_id, "/ledger/luminal_deaths",
                       ledger.luminal_deaths);
  h5::write_scalar_f64(file_id, "/ledger/mucosal_deaths",
                       ledger.mucosal_deaths);
  h5::write_scalar_f64(file_id, "/ledger/purged", ledger.purged);
}

void write_cage_ckpt_stool(hid_t file_id,
                           const std::vector<std::unique_ptr<ColonicChain>>& hosts,
                           const std::vector<size_t>& sorted_hosts) {
  std::map<TagID, Int> lineage_sids;
  std::map<TagID, Real> win_counts;
  std::map<TagID, Real> cum_counts;
  std::set<TagID> all_ids;
  Real total_stool = 0.0;
  const Real win_start =
      sorted_hosts.empty() ? 0.0 : hosts[sorted_hosts[0]]->stool().window_start_s;
  const Real win_end =
      sorted_hosts.empty() ? 0.0 : hosts[sorted_hosts[0]]->stool().window_end_s;

  for (const size_t h : sorted_hosts) {
    const StoolFluxCompartment& st = hosts[h]->stool();
    total_stool += st.total_stool_exports;
    for (const auto& [lid, sid] : st.lineage_strain_ids) {
      lineage_sids[lid] = sid;
    }
    for (const auto& [lid, cnt] : st.window_lineage_counts) {
      win_counts[lid] += cnt;
      all_ids.insert(lid);
    }
    for (const auto& [lid, cnt] : st.cum_lineage_counts) {
      cum_counts[lid] += cnt;
      all_ids.insert(lid);
    }
  }

  std::vector<int64_t> lids;
  std::vector<int64_t> sids;
  std::vector<double> wv;
  std::vector<double> cv;
  lids.reserve(all_ids.size());
  sids.reserve(all_ids.size());
  wv.reserve(all_ids.size());
  cv.reserve(all_ids.size());
  for (const TagID lid : all_ids) {
    lids.push_back(static_cast<int64_t>(lid));
    sids.push_back(static_cast<int64_t>(lineage_sids[lid]));
    wv.push_back(win_counts[lid]);
    cv.push_back(cum_counts[lid]);
  }
  h5::make_group(file_id, "/stool");
  h5::write_scalar_i64(file_id, "/stool/n_lineages",
                       static_cast<int64_t>(lids.size()));
  h5::write_vec(file_id, "/stool/lineage_ids", H5T_NATIVE_INT64, lids);
  h5::write_vec(file_id, "/stool/lineage_strain_ids", H5T_NATIVE_INT64, sids);
  h5::write_vec(file_id, "/stool/window_counts", H5T_NATIVE_DOUBLE, wv);
  h5::write_vec(file_id, "/stool/cum_counts", H5T_NATIVE_DOUBLE, cv);
  h5::write_scalar_f64(file_id, "/stool/window_start_s", win_start);
  h5::write_scalar_f64(file_id, "/stool/window_end_s", win_end);
  h5::write_scalar_f64(file_id, "/stool/total_stool_exports", total_stool);
}

void write_cage_ckpt_bedding(
    hid_t file_id, const std::vector<uint64_t>& host_seeds,
    const std::vector<std::map<Int, Real>>& available_stool) {
  h5::make_group(file_id, "/bedding");
  std::vector<int64_t> seeds_i64;
  seeds_i64.reserve(host_seeds.size());
  for (const uint64_t s : host_seeds) {
    seeds_i64.push_back(static_cast<int64_t>(s));
  }
  h5::write_vec(file_id, "/bedding/host_seeds", H5T_NATIVE_INT64, seeds_i64);
  for (size_t h = 0; h < available_stool.size(); ++h) {
    const std::string grp = "/bedding/host_" + std::to_string(h);
    h5::make_group(file_id, grp);
    std::vector<int64_t> sids;
    std::vector<double> cnts;
    sids.reserve(available_stool[h].size());
    cnts.reserve(available_stool[h].size());
    for (const auto& [sid, cnt] : available_stool[h]) {
      sids.push_back(static_cast<int64_t>(sid));
      cnts.push_back(cnt);
    }
    h5::write_vec(file_id, (grp + "/strain_ids").c_str(), H5T_NATIVE_INT64,
                  sids);
    h5::write_vec(file_id, (grp + "/counts").c_str(), H5T_NATIVE_DOUBLE, cnts);
  }
}
#endif

}  // namespace

const char* MultiHostCageDriver::cage_timeseries_header() noexcept {
  return kCageTimeseriesHeader;
}

std::filesystem::path MultiHostCageDriver::derive_host_file_path(
    const std::string& base_path, size_t host_idx) {
  const std::filesystem::path p(base_path);
  const std::string filename = p.stem().string() + "_host_" +
                               std::to_string(host_idx) +
                               p.extension().string();
  return p.has_parent_path() ? (p.parent_path() / filename)
                             : std::filesystem::path(filename);
}

std::filesystem::path MultiHostCageDriver::derive_cage_timeseries_path(
    const std::string& timeseries_path) {
  const std::filesystem::path p(timeseries_path);
  const std::string stem = p.stem().string();
  std::string filename;
  if (stem == "timeseries") {
    filename = "cage_timeseries.csv";
  } else if (stem.size() > 11 &&
             stem.compare(stem.size() - 11, 11, "_timeseries") == 0) {
    filename = stem.substr(0, stem.size() - 11) + "_cage_timeseries.csv";
  } else {
    filename = stem + "_cage_timeseries.csv";
  }
  return p.has_parent_path() ? (p.parent_path() / filename)
                             : std::filesystem::path(filename);
}

void MultiHostCageDriver::validate_cage_config(
    const SimulationConfig& cfg,
    const std::vector<uint64_t>& host_seeds) const {
  const Layer3Config& c = cfg.layer3;
  if (c.cohousing_n_hosts < 1) {
    throw ConfigError("layer3.cohousing_n_hosts must be >= 1");
  }
  if (host_seeds.size() != static_cast<size_t>(c.cohousing_n_hosts)) {
    throw ConfigError(
        "MultiHostCageDriver host_seeds size must equal layer3.cohousing_n_hosts");
  }
  if (!std::isfinite(c.coprophagy_transfer_rate_per_day) ||
      c.coprophagy_transfer_rate_per_day < 0.0) {
    throw ConfigError(
        "layer3.coprophagy_transfer_rate_per_day must be finite and >= 0");
  }
  if (!std::isfinite(c.coprophagy_bolus_cells) ||
      c.coprophagy_bolus_cells <= 0.0) {
    throw ConfigError(
        "layer3.coprophagy_bolus_cells must be finite and > 0");
  }
  if (!std::isfinite(c.coprophagy_pellet_halflife_h) ||
      c.coprophagy_pellet_halflife_h <= 0.0) {
    throw ConfigError(
        "layer3.coprophagy_pellet_halflife_h must be finite and > 0");
  }
  if (cfg.initial_strains.empty()) {
    throw ConfigError("layer3 cohousing requires at least one initial_strains entry");
  }
  validate_initial_host_strains(c, static_cast<Int>(cfg.initial_strains.size()));
}

void MultiHostCageDriver::init(const SimulationConfig& cfg) {
  const auto n = static_cast<size_t>(std::max<Int>(1, cfg.layer3.cohousing_n_hosts));
  std::vector<uint64_t> seeds(n);
  for (size_t h = 0; h < n; ++h) {
    seeds[h] = cfg.seed + static_cast<uint64_t>(h);
  }
  init(cfg, seeds);
}

void MultiHostCageDriver::init(const SimulationConfig& cfg,
                               const std::vector<uint64_t>& host_seeds) {
  validate_cage_config(cfg, host_seeds);
  base_cfg_ = cfg;
  host_seeds_ = host_seeds;
  const size_t n = host_seeds_.size();

  sorted_hosts_.resize(n);
  std::iota(sorted_hosts_.begin(), sorted_hosts_.end(), 0);
  std::ranges::sort(sorted_hosts_, [this](size_t a, size_t b) {
    return (host_seeds_[a] != host_seeds_[b]) ? (host_seeds_[a] < host_seeds_[b])
                                              : (a < b);
  });

  host_cfgs_.clear();
  host_cfgs_.reserve(n);
  hosts_.clear();
  hosts_.reserve(n);
  available_stool_by_strain_.assign(n, {});
  donor_strain_specs_.assign(n, {});

  for (size_t h = 0; h < n; ++h) {
    host_cfgs_.push_back(make_host_config(base_cfg_, h, host_seeds_[h]));
    auto chain = std::make_unique<ColonicChain>();
    chain->init(host_cfgs_[h]);
    if (const ColicinEcologyEngine* eco = chain->ecology_v2(); eco != nullptr) {
      for (const StrainSpecV2& sp : eco->registry().strains()) {
        donor_strain_specs_[h][sp.strain_id] = sp;
      }
    }
    hosts_.push_back(std::move(chain));
  }

  time_ = 0.0;
  step_count_ = 0;
  termination_cause_ = TerminationCause::IncompleteUnknown;
  termination_detail_.clear();
  cage_ledger_ = {};
  refresh_cage_ledger();
}

void MultiHostCageDriver::terminate(TerminationCause cause,
                                    std::string detail) {
  termination_cause_ = cause;
  termination_detail_ = std::move(detail);
}

void MultiHostCageDriver::refresh_cage_ledger() {
  const Int prev_events = cage_ledger_.coprophagy_events;
  const Real prev_cleared = cage_ledger_.coprophagy_pellet_cleared_cells;
  cage_ledger_ = {};
  cage_ledger_.coprophagy_events = prev_events;
  cage_ledger_.coprophagy_pellet_cleared_cells = prev_cleared;

  bool all_comp = !sorted_hosts_.empty();
  Real comp_sum = 0.0;
  for (const size_t h : sorted_hosts_) {
    const ChainLedger& hl = hosts_[h]->ledger();
    cage_ledger_.initial_cells += hl.initial_cells;
    cage_ledger_.mucosal_births += hl.mucosal_births;
    cage_ledger_.luminal_births += hl.luminal_births;
    cage_ledger_.mucosal_exit_upscale += hl.mucosal_exit_upscale;
    cage_ledger_.luminal_immigrations += hl.luminal_immigrations;
    cage_ledger_.gross_stool_exports += hl.stool_exports;
    cage_ledger_.coprophagy_ingested_cells += hl.coprophagy_ingested_cells;
    cage_ledger_.coprophagy_exported_cells += hl.coprophagy_exported_cells;
    cage_ledger_.luminal_deaths += hl.luminal_deaths;
    cage_ledger_.mucosal_deaths += hl.mucosal_deaths;
    cage_ledger_.purged += hl.purged;
    if (hl.has_compensated_expected) {
      comp_sum += hl.expected_stocks();
    } else {
      all_comp = false;
    }
  }
  cage_ledger_.compensated_expected_stocks = comp_sum;
  cage_ledger_.has_compensated_expected = all_comp;
}

std::vector<Real> MultiHostCageDriver::snapshot_donor_stool_totals() const {
  std::vector<Real> avail_total(hosts_.size(), 0.0);
  for (const size_t j : sorted_hosts_) {
    Real sum = 0.0;
    for (const auto& [sid, cnt] : available_stool_by_strain_[j]) {
      (void)sid;
      if (cnt > 0.0) sum += cnt;
    }
    avail_total[j] = sum;
  }
  return avail_total;
}

std::vector<std::vector<Real>> MultiHostCageDriver::sample_single_donor_demands(
    Real dt, const std::vector<Real>& avail_total) {
  const size_t n = hosts_.size();
  const Real lambda =
      (base_cfg_.layer3.coprophagy_transfer_rate_per_day / 86400.0) * dt;
  const Real bolus = base_cfg_.layer3.coprophagy_bolus_cells;
  std::vector<std::vector<Real>> demand(n, std::vector<Real>(n, 0.0));

  for (const size_t i : sorted_hosts_) {
    RNG rng_i(ecology_mix_seed(host_seeds_[i], kSaltCoprophagy,
                               static_cast<uint64_t>(step_count_)));
    const Int ev = draw_poisson_events(rng_i, lambda);
    if (ev <= 0) continue;

    Real mate_avail = 0.0;
    size_t last_positive_mate = n;
    for (const size_t j : sorted_hosts_) {
      if (j != i && avail_total[j] > 0.0) {
        mate_avail += avail_total[j];
        last_positive_mate = j;
      }
    }
    if (mate_avail <= 0.0 || last_positive_mate == n) continue;

    std::uniform_real_distribution<Real> udist(0.0, mate_avail);
    for (Int e = 0; e < ev; ++e) {
      const Real u = udist(rng_i.engine());
      Real cum = 0.0;
      size_t chosen = last_positive_mate;
      for (const size_t j : sorted_hosts_) {
        if (j == i || avail_total[j] <= 0.0) continue;
        cum += avail_total[j];
        if (u < cum) {
          chosen = j;
          break;
        }
      }
      demand[i][chosen] += bolus;
    }
    cage_ledger_.coprophagy_events += ev;
  }
  return demand;
}

Real MultiHostCageDriver::transfer_donor_strains_to_recipient(
    size_t donor_idx, size_t recip_idx, Real transfer_ij, Real avail_total_j,
    const std::map<Int, Real>& snapshot_j) {
  RNG rng_bolus(ecology_mix_seed(host_seeds_[recip_idx], kSaltCoprophagyBolus,
                                 host_seeds_[donor_idx],
                                 static_cast<uint64_t>(step_count_)));
  Real exported = 0.0;
  for (const auto& [sid, snap_cnt] : snapshot_j) {
    if (snap_cnt <= 0.0) continue;
    const auto rem_it = available_stool_by_strain_[donor_idx].find(sid);
    if (rem_it == available_stool_by_strain_[donor_idx].end() ||
        rem_it->second <= 0.0) {
      continue;
    }
    const Real max_whole = std::floor(std::max<Real>(0.0, rem_it->second));
    if (max_whole < 1.0) continue;

    const Real mu_sid = transfer_ij * (snap_cnt / avail_total_j);
    Real actual = 0.0;
    if (mu_sid <= kDiscreteBolusThreshold) {
      const Int drawn = draw_poisson_events(rng_bolus, mu_sid);
      actual = std::min<Real>(static_cast<Real>(drawn), max_whole);
    } else {
      actual = std::min(std::floor(mu_sid), max_whole);
    }
    if (actual < 1.0) continue;

    rem_it->second -= actual;
    if (rem_it->second < 1.0e-15) {
      cage_ledger_.coprophagy_pellet_cleared_cells +=
          std::max<Real>(0.0, rem_it->second);
      available_stool_by_strain_[donor_idx].erase(rem_it);
    }
    exported += actual;

    const auto it = donor_strain_specs_[donor_idx].find(sid);
    const StrainSpecV2* spec_ptr =
        (it != donor_strain_specs_[donor_idx].end()) ? &it->second : nullptr;
    hosts_[recip_idx]->inject_coprophagy_cells(sid, spec_ptr, actual);
  }
  return exported;
}

void MultiHostCageDriver::execute_donor_transfers(
    size_t donor_idx, Real avail_total_j,
    const std::vector<std::vector<Real>>& demand) {
  if (avail_total_j <= 0.0) return;
  Real total_demand_j = 0.0;
  for (const size_t i : sorted_hosts_) {
    if (i != donor_idx) total_demand_j += demand[i][donor_idx];
  }
  if (total_demand_j <= 0.0) return;

  const Real scale_j = (total_demand_j > avail_total_j)
                           ? (avail_total_j / total_demand_j)
                           : 1.0;
  const std::map<Int, Real> snapshot_j = available_stool_by_strain_[donor_idx];
  Real exported_j = 0.0;

  for (const size_t i : sorted_hosts_) {
    if (i == donor_idx || demand[i][donor_idx] <= 0.0) continue;
    const Real transfer_ij = demand[i][donor_idx] * scale_j;
    if (transfer_ij > 0.0) {
      exported_j += transfer_donor_strains_to_recipient(
          donor_idx, i, transfer_ij, avail_total_j, snapshot_j);
    }
  }
  if (exported_j > 0.0) {
    hosts_[donor_idx]->record_coprophagy_export(exported_j);
  }
}

void MultiHostCageDriver::apply_coprophagy_step(Real dt) {
  const size_t n = hosts_.size();
  const Layer3Config& c = base_cfg_.layer3;
  if (n <= 1 || c.coprophagy_transfer_rate_per_day <= 0.0 ||
      c.coprophagy_bolus_cells <= 0.0 || dt <= 0.0) {
    return;
  }

  const std::vector<Real> avail_total = snapshot_donor_stool_totals();
  const auto demand = sample_single_donor_demands(dt, avail_total);
  for (const size_t j : sorted_hosts_) {
    execute_donor_transfers(j, avail_total[j], demand);
  }
}

void MultiHostCageDriver::decay_host_bedding_pool(size_t h, Real dt) {
  auto& pool = available_stool_by_strain_[h];
  if (pool.empty() || dt <= 0.0) return;
  const Real halflife_s =
      base_cfg_.layer3.coprophagy_pellet_halflife_h * 3600.0;
  const Real factor = std::exp(-std::numbers::ln2 * dt / halflife_s);
  for (auto it = pool.begin(); it != pool.end();) {
    const Real prev = it->second;
    const Real decayed = prev * factor;
    const Real kept = (decayed < 1.0) ? 0.0 : decayed;
    cage_ledger_.coprophagy_pellet_cleared_cells += (prev - kept);
    if (kept <= 0.0) {
      it = pool.erase(it);
    } else {
      it->second = kept;
      ++it;
    }
  }
}

bool MultiHostCageDriver::advance_host_step(size_t h, Real dt,
                                            bool& all_extinct) {
  decay_host_bedding_pool(h, dt);
  hosts_[h]->step(dt);
  const TerminationCause hc = hosts_[h]->termination_cause();
  if (hc == TerminationCause::ClosureViolation) {
    terminate(TerminationCause::ClosureViolation,
              std::format("host {} closure violation: {}", h,
                          hosts_[h]->termination_detail()));
    return false;
  }
  if (hc != TerminationCause::PopulationStop) {
    all_extinct = false;
  }
  if (const ColicinEcologyEngine* eco = hosts_[h]->ecology_v2();
      eco != nullptr) {
    for (const StrainSpecV2& sp : eco->registry().strains()) {
      donor_strain_specs_[h][sp.strain_id] = sp;
    }
  }
  for (const auto& [sid, exported] : hosts_[h]->last_step_stool_by_strain()) {
    if (exported > 0.0) {
      available_stool_by_strain_[h][sid] += exported;
    }
  }
  return true;
}

void MultiHostCageDriver::step(Real dt) {
  if (termination_cause_ != TerminationCause::IncompleteUnknown) return;

  bool all_extinct = true;
  for (const size_t h : sorted_hosts_) {
    if (!advance_host_step(h, dt, all_extinct)) return;
  }

  apply_coprophagy_step(dt);
  refresh_cage_ledger();

  const Real transfer_ref =
      std::max<Real>(1.0, cage_ledger_.coprophagy_ingested_cells);
  if (cage_ledger_.transfer_imbalance() > 1.0e-12 * transfer_ref ||
      !cage_ledger_closed() || bedding_ledger_rel_err() > 1.0e-12) {
    terminate(
        TerminationCause::ClosureViolation,
        std::format("cage ledger diverged: stocks {:.6e} vs expected {:.6e} "
                    "(ingested {:.6e}, exported {:.6e}, bedding_err {:.6e})",
                    cage_stocks(), cage_ledger_.expected_stocks(),
                    cage_ledger_.coprophagy_ingested_cells,
                    cage_ledger_.coprophagy_exported_cells,
                    bedding_ledger_rel_err()));
    return;
  }

  if (all_extinct || cage_stocks() <= 0.0) {
    terminate(TerminationCause::PopulationStop,
              "all cells lost across all co-housed hosts");
    return;
  }

  time_ += dt;
  ++step_count_;
}

Real MultiHostCageDriver::cage_stocks() const noexcept {
  Real s = 0.0;
  for (const size_t h : sorted_hosts_) {
    s += hosts_[h]->stocks();
  }
  return s;
}

Real MultiHostCageDriver::cage_ledger_rel_err() const noexcept {
  const Real expected = cage_ledger_.expected_stocks();
  return std::abs(cage_stocks() - expected) /
         std::max<Real>(1.0, std::abs(expected));
}

Real MultiHostCageDriver::remaining_bedding_cells() const noexcept {
  Real s = 0.0;
  for (const size_t h : sorted_hosts_) {
    for (const auto& [sid, cnt] : available_stool_by_strain_[h]) {
      (void)sid;
      if (cnt > 0.0) s += cnt;
    }
  }
  return s;
}

Real MultiHostCageDriver::bedding_ledger_rel_err() const noexcept {
  const Real gross = cage_ledger_.gross_stool_exports;
  const Real accounted = remaining_bedding_cells() +
                         cage_ledger_.coprophagy_pellet_cleared_cells +
                         cage_ledger_.coprophagy_exported_cells;
  return std::abs(accounted - gross) / std::max<Real>(1.0, std::abs(gross));
}

bool MultiHostCageDriver::cage_ledger_closed() const noexcept {
  return cage_ledger_rel_err() <= 1.0e-12 &&
         bedding_ledger_rel_err() <= 1.0e-12;
}

Real MultiHostCageDriver::purge_strain_in_host(size_t h, Int strain_id) {
  const Real removed = hosts_.at(h)->purge_strain(strain_id);
  refresh_cage_ledger();
  return removed;
}

Real MultiHostCageDriver::purge_strain_in_all_hosts(Int strain_id) {
  Real total = 0.0;
  for (const size_t h : sorted_hosts_) {
    total += hosts_[h]->purge_strain(strain_id);
  }
  refresh_cage_ledger();
  return total;
}

void MultiHostCageDriver::immigrate_strain_in_host(size_t h,
                                                   const StrainSpecV2& spec,
                                                   Real count) {
  hosts_.at(h)->immigrate_strain(spec, count);
  donor_strain_specs_[h][spec.strain_id] = spec;
  refresh_cage_ledger();
}

void MultiHostCageDriver::set_coprophagy_transfer_rate_per_day(Real rate) {
  if (!std::isfinite(rate) || rate < 0.0) {
    throw ConfigError(
        "layer3.coprophagy_transfer_rate_per_day must be finite and >= 0");
  }
  base_cfg_.layer3.coprophagy_transfer_rate_per_day = rate;
}

std::map<Int, Real> MultiHostCageDriver::host_strain_totals(size_t h) const {
  std::map<Int, Real> totals;
  const ColonicChain& chain = *hosts_.at(h);
  if (const ColicinEcologyEngine* eco = chain.ecology_v2(); eco != nullptr) {
    const auto& strains = eco->registry().strains();
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto m_by_s = eco->region_mucosal_by_strain(r);
      const auto l_by_s = eco->region_luminal_by_strain(r);
      for (size_t g = 0; g < strains.size(); ++g) {
        const Real cnt = m_by_s[g] + l_by_s[g];
        if (cnt > 0.0) totals[strains[g].strain_id] += cnt;
      }
    }
    return totals;
  }
  const size_t n_init = chain.config().initial_strains.size();
  for (Int r = 0; r < kRegionCount; ++r) {
    for (const auto& [lid, lin] : chain.region(r).lumen.lineages()) {
      (void)lid;
      const auto s = static_cast<Int>(lin.exemplar.identity.type);
      if (s >= 0 && static_cast<size_t>(s) < n_init) totals[s] += lin.count;
    }
  }
  return totals;
}

std::map<Int, Real> MultiHostCageDriver::cage_strain_totals() const {
  std::map<Int, Real> totals;
  for (const size_t h : sorted_hosts_) {
    for (const auto& [sid, cnt] : host_strain_totals(h)) {
      totals[sid] += cnt;
    }
  }
  return totals;
}

CageCsrTotals MultiHostCageDriver::host_csr_totals(size_t h) const {
  CageCsrTotals out;
  const ColonicChain& chain = *hosts_.at(h);
  for (Int r = 0; r < kRegionCount; ++r) {
    const RegionPhenotypeCensus cen = chain.region_phenotype_census(r);
    out.c_cells += cen.mucosa_c_cells + cen.lumen_c_cells;
    out.s_cells += cen.mucosa_s_cells + cen.lumen_s_cells;
    out.r_cells += cen.mucosa_r_cells + cen.lumen_r_cells;
  }
  out.total_cells = out.c_cells + out.s_cells + out.r_cells;
  return out;
}

CageCsrTotals MultiHostCageDriver::cage_csr_totals() const {
  CageCsrTotals out;
  for (const size_t h : sorted_hosts_) {
    const CageCsrTotals ht = host_csr_totals(h);
    out.c_cells += ht.c_cells;
    out.s_cells += ht.s_cells;
    out.r_cells += ht.r_cells;
  }
  out.total_cells = out.c_cells + out.s_cells + out.r_cells;
  return out;
}

void MultiHostCageDriver::emit_aggregate_timeseries_rows(
    std::ofstream& out) const {
  const Real n_hosts_real =
      static_cast<Real>(std::max<size_t>(1, hosts_.size()));
  const Real stocks_now = cage_stocks();
  const Real expected = cage_ledger_.expected_stocks();
  const int ok = cage_ledger_closed() ? 1 : 0;
  const Real patch_vol_ml = base_cfg_.layer2.patch_lateral_m *
                            base_cfg_.layer2.patch_lateral_m *
                            base_cfg_.layer2.patch_depth_m * 1.0e6;
  const Real n_patches_real = static_cast<Real>(
      std::max<Int>(1, base_cfg_.layer3.n_patches_per_region));

  for (Int r = 0; r < kRegionCount; ++r) {
    AggRegionMetrics agg;
    for (const size_t h : sorted_hosts_) {
      accumulate_host_region_metrics(*hosts_[h], r, agg);
    }
    const Real mean_cfu_ml =
        (patch_vol_ml > 0.0)
            ? ((agg.patch_cells / n_hosts_real) / (n_patches_real * patch_vol_ml))
            : 0.0;

    out << step_count_ << ',' << time_ << ','
        << region_name(static_cast<RegionKind>(r)) << ','
        << (agg.occ_sum / n_hosts_real) << ',' << agg.patch_cells << ','
        << agg.pool_cells << ',' << agg.births_cum << ",0,0,0,0,0,0,"
        << mean_cfu_ml << ',' << agg.lumen_cells << ',' << agg.lumen_lineages
        << ',' << (agg.mu_sum / n_hosts_real) << ','
        << (agg.carbon_sum / n_hosts_real) << ','
        << (agg.acetate_sum / n_hosts_real) << ','
        << cage_ledger_.net_stool_exports() << ',' << cage_ledger_.luminal_deaths
        << ',' << cage_ledger_.purged << ',' << stocks_now << ',' << expected
        << ',' << ok << ',' << agg.hapc_any << ',' << agg.cen.mucosa_c_cells
        << ',' << agg.cen.mucosa_s_cells << ',' << agg.cen.mucosa_r_cells << ','
        << agg.cen.lumen_c_cells << ',' << agg.cen.lumen_s_cells << ','
        << agg.cen.lumen_r_cells << ',' << agg.cen.stool_window_c_cells << ','
        << agg.cen.stool_window_s_cells << ',' << agg.cen.stool_window_r_cells
        << ',' << agg.cen.toxin_kill_deaths_cum << ','
        << agg.cen.sos_lysis_deaths_cum << ','
        << agg.cen.prophage_lytic_deaths_cum << ','
        << agg.cen.mucosa_inner_cells << ',' << agg.cen.mucosa_outer_cells
        << ',' << (agg.occ_dens_sum / n_hosts_real) << ','
        << (agg.exit_scale_sum / n_hosts_real) << '\n';
  }
}

void MultiHostCageDriver::emit_aggregate_strain_timeseries_rows(
    std::ofstream& out) const {
  for (Int r = 0; r < kRegionCount; ++r) {
    const char* rname = region_name(static_cast<RegionKind>(r));
    std::map<Int, AggStrainRow> agg;
    for (const size_t h : sorted_hosts_) {
      const ColonicChain& chain = *hosts_[h];
      if (const ColicinEcologyEngine* eco = chain.ecology_v2(); eco != nullptr) {
        accumulate_eco_v2_host_strains(chain, *eco, r, agg);
      } else {
        accumulate_legacy_host_strains(chain, r, agg);
      }
    }
    for (const auto& [sid, row] : agg) {
      (void)sid;
      out << step_count_ << ',' << time_ << ',' << rname << ',' << row.strain_id
          << ',' << csv_escape(row.name) << ',' << to_string(row.phenotype)
          << ',' << row.guild_id << ',' << to_string(row.origin) << ','
          << row.mucosa_inner << ',' << row.mucosa_outer << ','
          << row.lumen_cells << ',' << row.stool_window << ',' << row.stool_cum
          << ',' << row.tox_deaths << ',' << row.sos_deaths << ','
          << row.pro_deaths << '\n';
    }
  }
}

void MultiHostCageDriver::emit_cage_timeseries_rows(std::ofstream& out) const {
  const Real day = time_ / 86400.0;
  const Real c_stocks = cage_stocks();
  const CageCsrTotals cage_csr = cage_csr_totals();
  const Real cage_denom = std::max<Real>(1.0, cage_csr.total_cells);
  const Real cage_c_frac = cage_csr.c_cells / cage_denom;
  const Real cage_s_frac = cage_csr.s_cells / cage_denom;
  const Real cage_r_frac = cage_csr.r_cells / cage_denom;
  const int cage_coex =
      (cage_c_frac >= 0.01 && cage_s_frac >= 0.01 && cage_r_frac >= 0.01) ? 1 : 0;
  const int ok = cage_ledger_closed() ? 1 : 0;

  for (size_t h = 0; h < hosts_.size(); ++h) {
    const ColonicChain& chain = *hosts_[h];
    const CageCsrTotals h_csr = host_csr_totals(h);
    const Real h_denom = std::max<Real>(1.0, h_csr.total_cells);
    const ChainLedger& hl = chain.ledger();

    out << step_count_ << ',' << time_ << ',' << day << ',' << hosts_.size()
        << ',' << h << ',' << host_seeds_[h] << ',' << chain.stocks() << ','
        << h_csr.c_cells << ',' << h_csr.s_cells << ',' << h_csr.r_cells << ','
        << (h_csr.c_cells / h_denom) << ',' << (h_csr.s_cells / h_denom) << ','
        << (h_csr.r_cells / h_denom) << ',' << hl.stool_exports << ','
        << hl.coprophagy_ingested_cells << ',' << hl.coprophagy_exported_cells
        << ',' << c_stocks << ',' << cage_csr.c_cells << ',' << cage_csr.s_cells
        << ',' << cage_csr.r_cells << ',' << cage_c_frac << ',' << cage_s_frac
        << ',' << cage_r_frac << ',' << cage_coex << ','
        << cage_ledger_.coprophagy_ingested_cells << ','
        << cage_ledger_.coprophagy_exported_cells << ','
        << cage_ledger_.coprophagy_events << ',' << ok << '\n';
  }
}

void MultiHostCageDriver::write_provenance(const std::string& path) const {
  validate_output_file_path(path);
  std::ofstream out(path);
  if (!out) {
    throw IOError("cannot open cohousing provenance file: " + path);
  }
  const auto& c = base_cfg_.layer3;
  out << std::setprecision(15);
  out << "{\n  \"cohousing_cage\": {\n";
  out << "    \"host_preset\": " << json_quote(c.host_preset) << ",\n";
  out << "    \"cohousing_n_hosts\": " << hosts_.size() << ",\n";
  out << "    \"coprophagy_transfer_rate_per_day\": "
      << c.coprophagy_transfer_rate_per_day << ",\n";
  out << "    \"coprophagy_bolus_cells\": " << c.coprophagy_bolus_cells << ",\n";
  out << "    \"coprophagy_pellet_halflife_h\": " << c.coprophagy_pellet_halflife_h << ",\n";
  out << "    \"host_seeds\": [";
  for (size_t h = 0; h < host_seeds_.size(); ++h) {
    if (h > 0) out << ", ";
    out << host_seeds_[h];
  }
  out << "],\n";
  out << "    \"steps\": " << step_count_ << ",\n";
  out << "    \"time_s\": " << time_ << ",\n";
  out << "    \"cage_stocks\": " << cage_stocks() << ",\n";
  out << "    \"cage_expected_stocks\": " << cage_ledger_.expected_stocks()
      << ",\n";
  out << "    \"cage_ledger_rel_err\": " << cage_ledger_rel_err() << ",\n";
  out << "    \"cage_coprophagy_ingested_cells\": "
      << cage_ledger_.coprophagy_ingested_cells << ",\n";
  out << "    \"cage_coprophagy_exported_cells\": "
      << cage_ledger_.coprophagy_exported_cells << ",\n";
  out << "    \"cage_coprophagy_pellet_cleared_cells\": "
      << cage_ledger_.coprophagy_pellet_cleared_cells << ",\n";
  out << "    \"cage_bedding_remaining_cells\": "
      << remaining_bedding_cells() << ",\n";
  out << "    \"cage_bedding_ledger_rel_err\": "
      << bedding_ledger_rel_err() << ",\n";
  out << "    \"cage_coprophagy_events\": " << cage_ledger_.coprophagy_events
      << "\n  }\n}\n";
}

#ifdef GUTIBM_HDF5
void MultiHostCageDriver::write_checkpoint(
    const std::filesystem::path& path) const {
  validate_output_file_path(path);
  for (size_t h = 0; h < hosts_.size(); ++h) {
    hosts_[h]->write_checkpoint(derive_host_file_path(path.string(), h));
  }

  const std::filesystem::path parent =
      path.has_parent_path() ? path.parent_path() : std::filesystem::path(".");
  const std::filesystem::path staged =
      secure_temp_file_in(parent.string(), ".gutibm_cage_ckpt_");

  {
    h5::FileGuard fg{
        H5Fcreate(staged.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT)};
    if (fg.f < 0) {
      std::error_code ec;
      std::filesystem::remove(staged, ec);
      throw HDF5Error("cannot create cage checkpoint: " + staged.string());
    }
    h5::write_scalar_i64(fg.f, "/format_version", 4);
    h5::write_scalar_i64(fg.f, "/seed", static_cast<int64_t>(base_cfg_.seed));
    h5::write_scalar_f64(fg.f, "/time", time_);
    h5::write_scalar_i64(fg.f, "/step_count", step_count_);

    write_cage_ckpt_metadata(fg.f, base_cfg_, hosts_.size());
    write_cage_ckpt_ledger(fg.f, cage_ledger_);
    write_cage_ckpt_stool(fg.f, hosts_, sorted_hosts_);
    write_cage_ckpt_bedding(fg.f, host_seeds_, available_stool_by_strain_);
  }

  std::error_code ec;
  std::filesystem::rename(staged, path, ec);
  if (ec) {
    std::error_code rm_ec;
    std::filesystem::remove(staged, rm_ec);
    throw IOError("cannot publish cage checkpoint " + path.string() + ": " +
                  ec.message());
  }
}

void MultiHostCageDriver::init_from_checkpoint(const SimulationConfig& cfg,
                                               const std::string& h5_file) {
  h5::FileGuard fg{H5Fopen(h5_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
  if (fg.f < 0) {
    throw HDF5Error("cannot open cage checkpoint: " + h5_file);
  }
  const int64_t fmt = h5::read_scalar_i64(fg.f, "/format_version");
  if (fmt != 4) {
    throw HDF5Error(std::format(
        "cage checkpoint format_version mismatch (expected 4, got {})", fmt));
  }
  const int64_t ckpt_seed = h5::read_scalar_i64(fg.f, "/seed");
  if (ckpt_seed != static_cast<int64_t>(cfg.seed)) {
    throw HDF5Error("cage checkpoint seed does not match config");
  }
  const int64_t ckpt_hosts =
      h5::read_scalar_i64(fg.f, "/metadata/cohousing_n_hosts");
  if (ckpt_hosts != static_cast<int64_t>(cfg.layer3.cohousing_n_hosts)) {
    throw HDF5Error(std::format(
        "cage checkpoint cohousing_n_hosts ({}) does not match config ({})",
        ckpt_hosts, cfg.layer3.cohousing_n_hosts));
  }

  const auto n = static_cast<size_t>(ckpt_hosts);
  std::vector<uint64_t> seeds(n);
  if (H5Lexists(fg.f, "/bedding/host_seeds", H5P_DEFAULT) > 0) {
    const auto raw_seeds =
        h5::read_vec<int64_t>(fg.f, "/bedding/host_seeds", H5T_NATIVE_INT64);
    if (raw_seeds.size() != n) {
      throw HDF5Error("cage checkpoint /bedding/host_seeds length mismatch");
    }
    for (size_t h = 0; h < n; ++h) {
      seeds[h] = static_cast<uint64_t>(raw_seeds[h]);
    }
  } else {
    for (size_t h = 0; h < n; ++h) {
      seeds[h] = cfg.seed + static_cast<uint64_t>(h);
    }
  }

  validate_cage_config(cfg, seeds);
  base_cfg_ = cfg;
  host_seeds_ = seeds;

  sorted_hosts_.resize(n);
  std::iota(sorted_hosts_.begin(), sorted_hosts_.end(), 0);
  std::ranges::sort(sorted_hosts_, [this](size_t a, size_t b) {
    return (host_seeds_[a] != host_seeds_[b]) ? (host_seeds_[a] < host_seeds_[b])
                                              : (a < b);
  });

  host_cfgs_.clear();
  host_cfgs_.reserve(n);
  hosts_.clear();
  hosts_.reserve(n);
  available_stool_by_strain_.assign(n, {});
  donor_strain_specs_.assign(n, {});

  for (size_t h = 0; h < n; ++h) {
    host_cfgs_.push_back(make_host_config(base_cfg_, h, host_seeds_[h]));
    auto chain = std::make_unique<ColonicChain>();
    const auto host_ckpt = derive_host_file_path(h5_file, h);
    chain->init_from_checkpoint(host_cfgs_[h], host_ckpt.string());
    if (const ColicinEcologyEngine* eco = chain->ecology_v2(); eco != nullptr) {
      for (const StrainSpecV2& sp : eco->registry().strains()) {
        donor_strain_specs_[h][sp.strain_id] = sp;
      }
    }
    hosts_.push_back(std::move(chain));

    const std::string grp = "/bedding/host_" + std::to_string(h);
    if (H5Lexists(fg.f, grp.c_str(), H5P_DEFAULT) > 0) {
      const auto sids = h5::read_vec<int64_t>(
          fg.f, (grp + "/strain_ids").c_str(), H5T_NATIVE_INT64);
      const auto cnts = h5::read_vec<double>(
          fg.f, (grp + "/counts").c_str(), H5T_NATIVE_DOUBLE);
      if (sids.size() != cnts.size()) {
        throw HDF5Error("cage checkpoint bedding strain_ids/counts mismatch");
      }
      for (size_t k = 0; k < sids.size(); ++k) {
        if (cnts[k] > 0.0) {
          available_stool_by_strain_[h][static_cast<Int>(sids[k])] = cnts[k];
        }
      }
    }
  }

  time_ = h5::read_scalar_f64(fg.f, "/time");
  step_count_ = static_cast<Int>(h5::read_scalar_i64(fg.f, "/step_count"));
  termination_cause_ = TerminationCause::IncompleteUnknown;
  termination_detail_.clear();
  cage_ledger_ = {};
  cage_ledger_.coprophagy_events =
      static_cast<Int>(h5::read_scalar_i64(fg.f, "/ledger/coprophagy_events"));
  cage_ledger_.coprophagy_pellet_cleared_cells = h5::read_scalar_f64_opt(
      fg.f, "/ledger/coprophagy_pellet_cleared_cells", 0.0);
  refresh_cage_ledger();

  if (!cage_ledger_closed()) {
    throw HDF5Error(std::format(
        "restored cage checkpoint failed mass closure (cage_err={:.3e}, "
        "bedding_err={:.3e})",
        cage_ledger_rel_err(), bedding_ledger_rel_err()));
  }
}
#else
void MultiHostCageDriver::write_checkpoint(const std::filesystem::path&) const {
  throw HDF5Error("gut_ibm was built without HDF5 support");
}

void MultiHostCageDriver::init_from_checkpoint(const SimulationConfig&,
                                               const std::string&) {
  throw HDF5Error("gut_ibm was built without HDF5 support");
}
#endif

void MultiHostCageDriver::emit_periodic_telemetry(
    std::ofstream& agg_ts, std::ofstream& cage_ts,
    std::vector<std::ofstream>& host_ts, std::ofstream& agg_strain_ts,
    std::vector<std::ofstream>& host_strain_ts) const {
  const size_t n = hosts_.size();
  if (agg_ts.is_open()) {
    emit_aggregate_timeseries_rows(agg_ts);
    emit_cage_timeseries_rows(cage_ts);
    for (size_t h = 0; h < n; ++h) {
      hosts_[h]->emit_timeseries_row(host_ts[h]);
    }
  }
  if (agg_strain_ts.is_open()) {
    emit_aggregate_strain_timeseries_rows(agg_strain_ts);
    for (size_t h = 0; h < n; ++h) {
      hosts_[h]->emit_strain_timeseries_rows(host_strain_ts[h]);
    }
  }
}

int MultiHostCageDriver::run() {
  const Layer3Config& c = base_cfg_.layer3;
  const Real dt = base_cfg_.time.bio_dt;
  const size_t n = hosts_.size();

  CageTelemetryStreams streams;
  streams.open(c, n);

  while (time_ < base_cfg_.time.total_time &&
         termination_cause_ == TerminationCause::IncompleteUnknown) {
    step(dt);
    if (termination_cause_ != TerminationCause::IncompleteUnknown) break;
    bool emitted_this_step = false;
    if (c.summary_interval_steps > 0 &&
        step_count_ % c.summary_interval_steps == 0) {
      emit_periodic_telemetry(streams.agg_ts, streams.cage_ts, streams.host_ts,
                              streams.agg_strain_ts, streams.host_strain_ts);
      emitted_this_step = true;
    }
    if (time_ >= base_cfg_.time.total_time) {
      if (!emitted_this_step && c.summary_interval_steps > 0) {
        emit_periodic_telemetry(streams.agg_ts, streams.cage_ts,
                                streams.host_ts, streams.agg_strain_ts,
                                streams.host_strain_ts);
      }
      terminate(TerminationCause::HorizonReached, "reached configured horizon");
      break;
    }
    if (c.checkpoint_interval_steps > 0 && !c.checkpoint_file.empty() &&
        step_count_ % c.checkpoint_interval_steps == 0) {
      write_checkpoint(c.checkpoint_file);
    }
  }

  streams.flush();
  if (c.checkpoint_final && !c.checkpoint_file.empty()) {
    write_checkpoint(c.checkpoint_file);
  }
  if (!c.provenance_file.empty()) {
    write_provenance(c.provenance_file);
  }

  std::cout << std::format(
      "layer3 cohousing cage terminated: hosts={} cause={} steps={} "
      "cage_stocks={:.6e} expected={:.6e} coprophagy_events={} "
      "transferred={:.6e}\n",
      hosts_.size(), static_cast<int>(to_underlying(termination_cause_)),
      step_count_, cage_stocks(), cage_ledger_.expected_stocks(),
      cage_ledger_.coprophagy_events, cage_ledger_.coprophagy_ingested_cells);
  if (!termination_detail_.empty()) {
    std::cout << "  detail: " << termination_detail_ << '\n';
  }
  return static_cast<int>(to_underlying(termination_cause_));
}

}  // namespace gutibm
