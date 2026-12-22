/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A4b):
   Unit tests for C++ lean microscopy HDF5 snapshot writer, exact packed
   record layout parity with lean_snapshot.py, extraction helpers, and
   live-slot HDF5 checkpoint round-trip bit-identity.
   ----------------------------------------------------------------------- */

#include "error.h"
#include "input_parser.h"
#include "path_utils.h"
#include "segment.h"
#include "segment_microscopy_io.h"
#include "simulation.h"
#include "types.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

using gutibm::ConfigError;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Layer2Config;
using gutibm::LeanAgentRecord;
using gutibm::LeanLatticePatchRecord;
using gutibm::LeanSnapshotOptions;
using gutibm::MucusSegment;
using gutibm::Real;
using gutibm::SegmentEcologySummary;
using gutibm::SimulationConfig;

namespace {

constexpr Real kBioDt = 60.0;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

SimulationConfig::InitialStrain make_strain(Int type_id,
                                            Int count,
                                            bool producer,
                                            bool resistant) {
  SimulationConfig::InitialStrain s;
  s.type = type_id;
  s.count = count;
  s.mu_max = 3.5e-4;
  if (producer) {
    s.plasmids.emplace_back("ColE2");
  }
  s.receptor_expression["BtuB"] = resistant ? 0.0 : 1.0;
  return s;
}

SimulationConfig make_dualzone_live_option_b_config() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = 440101;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = 86400.0;
  cfg.domain.grid_dx = 4.0e-6;
  cfg.initial_strains.clear();
  cfg.initial_strains.push_back(make_strain(0, 8, true, false));
  cfg.initial_strains.push_back(make_strain(1, 8, false, false));
  cfg.initial_strains.push_back(make_strain(2, 8, false, true));

  Layer2Config& l2 = cfg.layer2;
  l2.enabled = true;
  l2.n_patches = 4;
  l2.lattice_enabled = true;
  l2.lattice_nx = 2;
  l2.lattice_ny = 2;
  l2.patch_spacing_um = 75.0;
  l2.patch_lateral_m = 60.0e-6;
  l2.patch_depth_m = 150.0e-6;
  l2.mucus_thickness_m = 150.0e-6;
  l2.crypt = {0.25, 0.10, 5.6e-6, 1.0};
  l2.exposed_proximal = {0.50, 0.50, 2.8e-5, 1.0};
  l2.exposed_distal = {0.25, 0.50, 5.6e-5, 1.0};
  l2.initial_patch_fraction = 1.0;
  l2.initial_founder_cells = 18;
  l2.bloom_factor = 0.0;
  l2.use_patch_table_v2 = true;
  l2.allow_reference_patch_table_v2 = true;
  l2.genotype_aware_tabulated = true;
  l2.use_dualzone_150um_stratum = true;
  l2.colicin_receptor = "BtuB";
  l2.colicin_ligand_conc_mol_m3 = 1.0e-9;
  l2.sos_basal_lysis_rate_per_s = 1.0e-5;
  l2.inner_penetration = 0.5;
  l2.outer_retention = 0.5;
  l2.live_physics_mode = "inherit";
  l2.live_oxygen_preset = "tissue_robin_healthy_150um";
  l2.audit.patch_indices = {0, 3};
  l2.audit.halt_on_exceed = false;
  return cfg;
}

void step_n(MucusSegment& seg, Int steps, Real dt) {
  for (Int i = 0; i < steps; ++i) {
    seg.step(dt);
  }
}

// ── Test 1: PackedStructLayoutMatchesPython ──────────────────────────────────

void test_packed_struct_layout_matches_python() {
  std::cout << "[test] PackedStructLayoutMatchesPython\n";

  check(sizeof(LeanAgentRecord) == 30, "sizeof(LeanAgentRecord) == 30");
  check(offsetof(LeanAgentRecord, patch_id) == 0, "agent.patch_id offset 0");
  check(offsetof(LeanAgentRecord, patch_type) == 2, "agent.patch_type offset 2");
  check(offsetof(LeanAgentRecord, stratum_id) == 3, "agent.stratum_id offset 3");
  check(offsetof(LeanAgentRecord, strain_id) == 4, "agent.strain_id offset 4");
  check(offsetof(LeanAgentRecord, state_flags) == 5, "agent.state_flags offset 5");
  check(offsetof(LeanAgentRecord, lineage_id) == 6, "agent.lineage_id offset 6");
  check(offsetof(LeanAgentRecord, x_um) == 10, "agent.x_um offset 10");
  check(offsetof(LeanAgentRecord, y_um) == 14, "agent.y_um offset 14");
  check(offsetof(LeanAgentRecord, z_um) == 18, "agent.z_um offset 18");
  check(offsetof(LeanAgentRecord, mu_realized_per_s) == 22,
        "agent.mu_realized_per_s offset 22");
  check(offsetof(LeanAgentRecord, mass_fg) == 26, "agent.mass_fg offset 26");

  check(sizeof(LeanLatticePatchRecord) == 18,
        "sizeof(LeanLatticePatchRecord) == 18");
  check(offsetof(LeanLatticePatchRecord, patch_id) == 0,
        "lattice.patch_id offset 0");
  check(offsetof(LeanLatticePatchRecord, ix) == 2, "lattice.ix offset 2");
  check(offsetof(LeanLatticePatchRecord, iy) == 3, "lattice.iy offset 3");
  check(offsetof(LeanLatticePatchRecord, patch_type) == 4,
        "lattice.patch_type offset 4");
  check(offsetof(LeanLatticePatchRecord, pad) == 5, "lattice.pad offset 5");
  check(offsetof(LeanLatticePatchRecord, n_inner_c) == 6,
        "lattice.n_inner_c offset 6");
  check(offsetof(LeanLatticePatchRecord, n_inner_s) == 8,
        "lattice.n_inner_s offset 8");
  check(offsetof(LeanLatticePatchRecord, n_inner_r) == 10,
        "lattice.n_inner_r offset 10");
  check(offsetof(LeanLatticePatchRecord, n_outer_c) == 12,
        "lattice.n_outer_c offset 12");
  check(offsetof(LeanLatticePatchRecord, n_outer_s) == 14,
        "lattice.n_outer_s offset 14");
  check(offsetof(LeanLatticePatchRecord, n_outer_r) == 16,
        "lattice.n_outer_r offset 16");

  check(gutibm::kLeanSnapshotSchemaVersion == "1.0.0",
        "schema version is 1.0.0");
  check(gutibm::kStratumInner == 0 && gutibm::kStratumOuter == 1,
        "stratum ids match python");
  check(gutibm::kStateFlagSosInduced == 1U, "SOS flag == 1");
  check(gutibm::kStateFlagRespiring == 2U, "Respiring flag == 2");
  check(gutibm::kStateFlagFermenting == 4U, "Fermenting flag == 4");
  check(gutibm::kStateFlagMucinBound == 8U, "Mucin-bound flag == 8");
}

// ── Test 2: CollectRecordsAndProfilesOnLiveDualZoneSegment ───────────────────

void verify_collected_agent_records(const MucusSegment& seg) {
  const auto agents = gutibm::collect_lean_agent_records(seg, 100.0);
  check(!agents.empty(), "lean agent records non-empty");

  size_t expected_live_agents = 0;
  for (size_t s = 0; s < seg.live_slot_count(); ++s) {
    const gutibm::Simulation* sim = seg.live_slot_simulation(s);
    check(sim != nullptr, "live slot simulation non-null");
    for (const gutibm::Agent& a : sim->agents()) {
      if (a.state != gutibm::PhenoState::DEAD && !a.flags.is_ghost) {
        ++expected_live_agents;
      }
    }
  }
  check(agents.size() == expected_live_agents,
        "agent record count equals active live-slot agents");

  for (const LeanAgentRecord& r : agents) {
    check(r.patch_id == 0 || r.patch_id == 3, "patch_id belongs to live slot");
    check(r.strain_id <= 2, "strain_id in [0, 2]");
    check(std::isfinite(r.x_um) && std::isfinite(r.y_um) && std::isfinite(r.z_um),
          "agent coordinates finite");
    check(std::isfinite(r.mu_realized_per_s), "mu_realized finite");
    check(std::isfinite(r.mass_fg) && r.mass_fg > 0.0F, "mass_fg positive");
    const uint8_t expected_stratum =
        (static_cast<Real>(r.z_um) >= 100.0) ? gutibm::kStratumOuter
                                             : gutibm::kStratumInner;
    check(r.stratum_id == expected_stratum, "stratum_id matches z >= 100 um");
  }
}

void verify_collected_z_profiles(const MucusSegment& seg) {
  constexpr int kBins = 38;
  const auto profiles = gutibm::collect_radial_z_profiles(seg, kBins);
  check(profiles.size() == seg.live_slot_count() * static_cast<size_t>(kBins) * 4,
        "z_profiles has shape [n_live, 38, 4]");
  bool saw_positive_o2 = false;
  bool saw_positive_vbf = false;
  for (size_t i = 0; i < profiles.size(); i += 4) {
    for (size_t c = 0; c < 4; ++c) {
      check(std::isfinite(profiles[i + c]) && profiles[i + c] >= 0.0F,
            "z_profile entry finite and non-negative");
    }
    saw_positive_o2 = saw_positive_o2 || (profiles[i + 0] > 0.0F);
    saw_positive_vbf = saw_positive_vbf || (profiles[i + 3] > 0.0F);
  }
  check(saw_positive_o2, "oxygen profile positive under tissue_robin_healthy_150um");
  check(saw_positive_vbf, "VBF density channel positive");
}

void verify_collected_lattice_records(const MucusSegment& seg) {
  const auto lattice = gutibm::collect_lean_lattice_records(seg);
  const auto raw_snaps = seg.lattice_patch_snapshots();
  check(lattice.size() == 4 && lattice.size() == raw_snaps.size(),
        "lattice record count matches 2x2 lattice");

  double tabulated_inner_sum = 0.0;
  double tabulated_outer_sum = 0.0;
  for (size_t i = 0; i < lattice.size(); ++i) {
    check(lattice[i].patch_id == raw_snaps[i].patch_id, "lattice patch_id match");
    check(lattice[i].ix == raw_snaps[i].ix && lattice[i].iy == raw_snaps[i].iy,
          "lattice (ix, iy) match");
    check(lattice[i].patch_type == raw_snaps[i].patch_type,
          "lattice patch_type match");
    check(lattice[i].pad == 0, "lattice pad byte is zero");
    check(lattice[i].n_inner_c == raw_snaps[i].n_inner_c &&
              lattice[i].n_inner_s == raw_snaps[i].n_inner_s &&
              lattice[i].n_inner_r == raw_snaps[i].n_inner_r &&
              lattice[i].n_outer_c == raw_snaps[i].n_outer_c &&
              lattice[i].n_outer_s == raw_snaps[i].n_outer_s &&
              lattice[i].n_outer_r == raw_snaps[i].n_outer_r,
          "lattice stratum/strain counts match snapshot");
    tabulated_inner_sum += static_cast<double>(
        lattice[i].n_inner_c + lattice[i].n_inner_s + lattice[i].n_inner_r);
    tabulated_outer_sum += static_cast<double>(
        lattice[i].n_outer_c + lattice[i].n_outer_s + lattice[i].n_outer_r);
  }

  const SegmentEcologySummary eco = seg.ecology_summary();
  // Each continuous patch rounds 3 strain stocks independently; live audit
  // patch counts are exact integers.
  check(std::abs(tabulated_inner_sum - eco.inner_cells) <= 3.5,
        "lattice inner totals match ecology_summary");
  check(std::abs(tabulated_outer_sum - eco.outer_cells) <= 3.5,
        "lattice outer totals match ecology_summary");
}

void test_collect_records_and_profiles_on_live_dualzone_segment() {
  std::cout << "[test] CollectRecordsAndProfilesOnLiveDualZoneSegment\n";

  const SimulationConfig cfg = make_dualzone_live_option_b_config();
  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 3, kBioDt);

  check(seg.live_slot_count() == 2, "two live slots active");
  check(seg.ledger_closed(), "dual-zone segment ledger closed");

  verify_collected_agent_records(seg);
  verify_collected_z_profiles(seg);
  verify_collected_lattice_records(seg);

  // Invalid n_z_bins throws ConfigError.
  bool caught_bad_bins = false;
  try {
    [[maybe_unused]] const auto unused = gutibm::collect_radial_z_profiles(seg, 0);
  } catch (const ConfigError&) {
    caught_bad_bins = true;
  }
  check(caught_bad_bins, "n_z_bins <= 0 throws ConfigError");

#ifndef GUTIBM_HDF5
  bool caught_no_hdf5 = false;
  try {
    gutibm::write_lean_microscopy_snapshot("unused_no_hdf5.h5", seg, 0, 0.0, false);
  } catch (const ConfigError&) {
    caught_no_hdf5 = true;
  }
  check(caught_no_hdf5, "non-HDF5 build throws ConfigError on snapshot write");
#endif
}

#ifdef GUTIBM_HDF5

enum class TestH5Kind : uint8_t {
  File = 0,
  Group = 1,
  Dataset = 2,
  Dataspace = 3,
  Datatype = 4,
  Attribute = 5,
};

struct TestH5Handle {
  hid_t id = -1;
  TestH5Kind kind = TestH5Kind::File;

  TestH5Handle(hid_t h, TestH5Kind k) noexcept : id(h), kind(k) {}
  ~TestH5Handle() {
    if (id < 0) return;
    using enum TestH5Kind;
    switch (kind) {
      case File: (void)H5Fclose(id); break;
      case Group: (void)H5Gclose(id); break;
      case Dataset: (void)H5Dclose(id); break;
      case Dataspace: (void)H5Sclose(id); break;
      case Datatype: (void)H5Tclose(id); break;
      case Attribute: (void)H5Aclose(id); break;
    }
  }
  TestH5Handle(const TestH5Handle&) = delete;
  TestH5Handle& operator=(const TestH5Handle&) = delete;
  TestH5Handle(TestH5Handle&&) = delete;
  TestH5Handle& operator=(TestH5Handle&&) = delete;
};

struct TempFileCleaner {
  std::string path;
  explicit TempFileCleaner(std::string p) : path(std::move(p)) {}
  ~TempFileCleaner() {
    std::error_code ec;
    if (!path.empty()) {
      std::filesystem::remove(path, ec);
    }
  }
  TempFileCleaner(const TempFileCleaner&) = delete;
  TempFileCleaner& operator=(const TempFileCleaner&) = delete;
  TempFileCleaner(TempFileCleaner&&) = delete;
  TempFileCleaner& operator=(TempFileCleaner&&) = delete;
};

std::string read_str_attr(hid_t loc_id, const char* name) {
  TestH5Handle attr{H5Aopen(loc_id, name, H5P_DEFAULT), TestH5Kind::Attribute};
  check(attr.id >= 0, std::string("attribute exists: ") + name);
  TestH5Handle atype{H5Aget_type(attr.id), TestH5Kind::Datatype};
  check(atype.id >= 0, "attr type valid");
  const size_t sz = H5Tget_size(atype.id);
  std::string out(sz, '\0');
  check(H5Aread(attr.id, atype.id, out.data()) >= 0, "attr read ok");
  while (!out.empty() && out.back() == '\0') {
    out.pop_back();
  }
  return out;
}

template <typename T>
T read_num_attr(hid_t loc_id, const char* name, hid_t mem_type) {
  TestH5Handle attr{H5Aopen(loc_id, name, H5P_DEFAULT), TestH5Kind::Attribute};
  check(attr.id >= 0, std::string("numeric attribute exists: ") + name);
  T value{};
  check(H5Aread(attr.id, mem_type, &value) >= 0, "numeric attr read ok");
  return value;
}

// ── Test 3: WriteAndInspectLeanHDF5Snapshot ──────────────────────────────────

void test_write_and_inspect_lean_hdf5_snapshot() {
  std::cout << "[test] WriteAndInspectLeanHDF5Snapshot\n";

  const SimulationConfig cfg = make_dualzone_live_option_b_config();
  MucusSegment seg;
  seg.init(cfg);

  const std::string h5_path =
      gutibm::resolve_test_h5_path("GUTIBM_TEST_MICROSCOPY_H5", "lean_snap");
  TempFileCleaner cleaner{h5_path};

  gutibm::write_lean_microscopy_snapshot(h5_path, seg, 0, 0.0, false);

  step_n(seg, 2, kBioDt);
  const auto expected_agents = gutibm::collect_lean_agent_records(seg, 100.0);
  const auto expected_lattice = gutibm::collect_lean_lattice_records(seg);
  gutibm::write_lean_microscopy_snapshot(h5_path, seg, 60, 3600.0, true);

  const auto file_bytes = std::filesystem::file_size(h5_path);
  check(file_bytes > 0 && file_bytes < 2ULL * 1024ULL * 1024ULL,
        "lean HDF5 snapshot size is positive and < 2.0 MB");

  TestH5Handle fid{H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT),
                   TestH5Kind::File};
  check(fid.id >= 0, "open lean HDF5 file");
  check(read_str_attr(fid.id, "schema_version") == "1.0.0",
        "root schema_version == 1.0.0");

  check(H5Lexists(fid.id, "/snapshots/step_000000", H5P_DEFAULT) > 0,
        "step_000000 group exists");
  check(H5Lexists(fid.id, "/snapshots/step_000060", H5P_DEFAULT) > 0,
        "step_000060 group exists");

  TestH5Handle grp{H5Gopen2(fid.id, "/snapshots/step_000060", H5P_DEFAULT),
                   TestH5Kind::Group};
  check(grp.id >= 0, "open step_000060 group");
  check(read_str_attr(grp.id, "schema_version") == "1.0.0",
        "step schema_version == 1.0.0");
  check(read_num_attr<uint64_t>(grp.id, "step_idx", H5T_NATIVE_UINT64) == 60ULL,
        "step_idx == 60");
  check(std::abs(read_num_attr<double>(grp.id, "time_s", H5T_NATIVE_DOUBLE) -
                 3600.0) < 1.0e-9,
        "time_s == 3600.0");
  check(read_num_attr<int64_t>(grp.id, "n_live_patches", H5T_NATIVE_INT64) == 2,
        "n_live_patches == 2");
  check(read_num_attr<int64_t>(grp.id, "n_z_bins", H5T_NATIVE_INT64) == 38,
        "n_z_bins == 38");
  check(read_num_attr<int64_t>(grp.id, "lattice_nx", H5T_NATIVE_INT64) == 2,
        "lattice_nx == 2");
  check(read_num_attr<int64_t>(grp.id, "lattice_ny", H5T_NATIVE_INT64) == 2,
        "lattice_ny == 2");
  check(std::abs(read_num_attr<double>(grp.id, "z_barrier_um", H5T_NATIVE_DOUBLE) -
                 100.0) < 1.0e-9,
        "z_barrier_um == 100.0");

  // Verify agents compound dataset type size (30) and member count (11).
  {
    TestH5Handle ds{H5Dopen2(grp.id, "agents", H5P_DEFAULT), TestH5Kind::Dataset};
    check(ds.id >= 0, "agents dataset exists");
    TestH5Handle dt{H5Dget_type(ds.id), TestH5Kind::Datatype};
    check(H5Tget_size(dt.id) == 30, "agents HDF5 compound size == 30");
    check(H5Tget_nmembers(dt.id) == 11, "agents HDF5 compound members == 11");
    TestH5Handle sp{H5Dget_space(ds.id), TestH5Kind::Dataspace};
    std::array<hsize_t, 1> dims{0};
    check(H5Sget_simple_extent_ndims(sp.id) == 1, "agents is 1D");
    H5Sget_simple_extent_dims(sp.id, dims.data(), nullptr);
    check(dims[0] == expected_agents.size(), "agents count matches");
    if (dims[0] > 0) {
      std::vector<LeanAgentRecord> read_back(dims[0]);
      check(H5Dread(ds.id, dt.id, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                    read_back.data()) >= 0,
            "read back agents compound dataset");
      check(std::memcmp(read_back.data(), expected_agents.data(),
                        dims[0] * sizeof(LeanAgentRecord)) == 0,
            "agents payload matches byte-for-byte");
    }
  }

  // Verify lattice_summary compound dataset type size (18) and member count (11).
  {
    TestH5Handle ds{H5Dopen2(grp.id, "lattice_summary", H5P_DEFAULT), TestH5Kind::Dataset};
    check(ds.id >= 0, "lattice_summary dataset exists");
    TestH5Handle dt{H5Dget_type(ds.id), TestH5Kind::Datatype};
    check(H5Tget_size(dt.id) == 18, "lattice_summary HDF5 compound size == 18");
    check(H5Tget_nmembers(dt.id) == 11,
          "lattice_summary HDF5 compound members == 11");
    TestH5Handle sp{H5Dget_space(ds.id), TestH5Kind::Dataspace};
    std::array<hsize_t, 1> dims{0};
    check(H5Sget_simple_extent_ndims(sp.id) == 1, "lattice_summary is 1D");
    H5Sget_simple_extent_dims(sp.id, dims.data(), nullptr);
    check(dims[0] == expected_lattice.size(), "lattice_summary count matches");
    std::vector<LeanLatticePatchRecord> read_back(dims[0]);
    check(H5Dread(ds.id, dt.id, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                  read_back.data()) >= 0,
          "read back lattice_summary compound dataset");
    check(std::memcmp(read_back.data(), expected_lattice.data(),
                      dims[0] * sizeof(LeanLatticePatchRecord)) == 0,
          "lattice_summary payload matches byte-for-byte");
  }

  // Verify z_profiles dataset shape [2, 38, 4].
  {
    TestH5Handle ds{H5Dopen2(grp.id, "z_profiles", H5P_DEFAULT), TestH5Kind::Dataset};
    check(ds.id >= 0, "z_profiles dataset exists");
    TestH5Handle sp{H5Dget_space(ds.id), TestH5Kind::Dataspace};
    check(H5Sget_simple_extent_ndims(sp.id) == 3, "z_profiles is 3D");
    std::array<hsize_t, 3> dims{0, 0, 0};
    H5Sget_simple_extent_dims(sp.id, dims.data(), nullptr);
    check(dims[0] == 2 && dims[1] == 38 && dims[2] == 4,
          "z_profiles dims == [2, 38, 4]");
  }
}

// ── Test 4: LiveSlotCheckpointRoundTrip ──────────────────────────────────────

void verify_live_checkpoint_roundtrip(const SimulationConfig& cfg,
                                      Int half_steps,
                                      std::string_view tag) {
  MucusSegment seg_ref;
  seg_ref.init(cfg);
  step_n(seg_ref, half_steps * 2, kBioDt);

  MucusSegment seg_a;
  seg_a.init(cfg);
  step_n(seg_a, half_steps, kBioDt);

  const std::string ckpt_path =
      gutibm::resolve_test_h5_path("GUTIBM_TEST_LIVE_CKPT_H5", std::string(tag));
  TempFileCleaner cleaner{ckpt_path};
  seg_a.write_checkpoint(ckpt_path);

  MucusSegment seg_b;
  seg_b.init_from_checkpoint(cfg, ckpt_path);
  step_n(seg_b, half_steps, kBioDt);

  check(seg_ref.ledger_closed(), "uninterrupted live segment ledger closed");
  check(seg_b.ledger_closed(), "restored live segment ledger closed");
  check(seg_b.live_slot_count() == seg_ref.live_slot_count(),
        "restored live_slot_count matches uninterrupted");
  check(seg_b.fingerprint() == seg_ref.fingerprint(),
        "restored live-slot segment fingerprint is bit-identical");

  const auto ref_agents = gutibm::collect_lean_agent_records(seg_ref, 100.0);
  const auto res_agents = gutibm::collect_lean_agent_records(seg_b, 100.0);
  check(res_agents.size() == ref_agents.size(),
        "restored live-slot agent count matches uninterrupted");
  if (!ref_agents.empty()) {
    check(std::memcmp(res_agents.data(), ref_agents.data(),
                      ref_agents.size() * sizeof(LeanAgentRecord)) == 0,
          "restored live-slot agent records match uninterrupted byte-for-byte");
  }
}

void test_live_slot_checkpoint_roundtrip() {
  std::cout << "[test] LiveSlotCheckpointRoundTrip\n";

  // (a) Standard Layer-2 multi-live-slot checkpoint round-trip.
  SimulationConfig std_cfg = InputParser::default_config();
  std_cfg.seed = 440202;
  std_cfg.time.bio_dt = kBioDt;
  std_cfg.time.total_time = 86400.0;
  std_cfg.domain.grid_dx = 4.0e-6;
  std_cfg.layer2.enabled = true;
  std_cfg.layer2.n_patches = 6;
  std_cfg.layer2.patch_lateral_m = 60.0e-6;
  std_cfg.layer2.patch_depth_m = 60.0e-6;
  std_cfg.layer2.initial_patch_fraction = 1.0;
  std_cfg.layer2.initial_founder_cells = 12;
  std_cfg.layer2.bloom_factor = 0.0;
  std_cfg.layer2.audit.patch_indices = {0, 2};
  std_cfg.layer2.audit.halt_on_exceed = false;
  verify_live_checkpoint_roundtrip(std_cfg, 3, "l2_live_std");

  // (b) Option B genotype-aware dual-zone live-slot checkpoint round-trip.
  const SimulationConfig optb_cfg = make_dualzone_live_option_b_config();
  verify_live_checkpoint_roundtrip(optb_cfg, 2, "l2_live_optb");
}

void test_live_slot_checkpoint_restores_from_read_only_directory() {
  std::cout << "[test] LiveSlotCheckpointRestoresFromReadOnlyDirectory\n";

  const SimulationConfig cfg = make_dualzone_live_option_b_config();
  MucusSegment seg;
  seg.init(cfg);
  step_n(seg, 2, kBioDt);

  const std::filesystem::path parent =
      gutibm::secure_temp_dir("gutibm_ro_l2_ckpt_");
  const std::string ckpt_path = (parent / "checkpoint.h5").string();
  seg.write_checkpoint(ckpt_path);

  std::error_code ec;
  std::filesystem::permissions(parent, std::filesystem::perms::owner_write,
                               std::filesystem::perm_options::remove, ec);
  check(!ec, "failed to make checkpoint directory read-only");
  MucusSegment resumed;
  resumed.init_from_checkpoint(cfg, ckpt_path);
  check(resumed.fingerprint() == seg.fingerprint(),
        "read-only checkpoint restore must preserve the live-slot state");

  std::filesystem::permissions(parent, std::filesystem::perms::owner_write,
                               std::filesystem::perm_options::add, ec);
  std::filesystem::remove_all(parent, ec);
  std::cout << "  PASS\n";
}

void test_live_checkpoint_preserves_continuing_trajectory_bit_exact() {
  std::cout << "[test] LiveCheckpointPreservesContinuingTrajectoryBitExact\n";

  // Exercise agent-sampling QSSA mode with active ColE2 nuclease producer so
  // any mutation of cached sampled fields/bursts during write_closed_restart
  // would immediately diverge on subsequent steps.
  SimulationConfig cfg = make_dualzone_live_option_b_config();
  cfg.qssa.toxin_evaluation = "agents";
  cfg.fixes.bacteriocin.sos_basal_rate = 5.0e-3;
  cfg.fixes.bacteriocin.sos_cross_induction_rate_per_occ = 1.0e-2;

  MucusSegment seg_ref;
  seg_ref.init(cfg);
  step_n(seg_ref, 4, kBioDt);

  MucusSegment seg_ckpt;
  seg_ckpt.init(cfg);
  step_n(seg_ckpt, 2, kBioDt);
  const std::string ckpt_path = gutibm::resolve_test_h5_path(
      "GUTIBM_TEST_LIVE_INVARIANCE_H5", "l2_live_inv");
  TempFileCleaner cleaner{ckpt_path};
  seg_ckpt.write_checkpoint(ckpt_path);
  // Continue the SAME running live instance after checkpoint save.
  step_n(seg_ckpt, 2, kBioDt);

  check(seg_ckpt.fingerprint() == seg_ref.fingerprint(),
        "writing a live-slot checkpoint must not alter the continuing live trajectory");

  // Restoring and continuing must also match bit-for-bit.
  MucusSegment seg_resumed;
  seg_resumed.init_from_checkpoint(cfg, ckpt_path);
  step_n(seg_resumed, 2, kBioDt);
  check(seg_resumed.fingerprint() == seg_ref.fingerprint(),
        "resumed live-slot trajectory in agent-sampling mode must be bit-identical");
}

void test_restart_preserves_live_audit_halt() {
  std::cout << "[test] RestartPreservesLiveAuditHalt\n";

  SimulationConfig cfg = make_dualzone_live_option_b_config();
  cfg.time.total_time = 20.0 * kBioDt;
  cfg.layer2.audit.interval_s = kBioDt;
  cfg.layer2.audit.tolerance = 0.0;
  cfg.layer2.audit.halt_on_exceed = true;

  MucusSegment seg;
  seg.init(cfg);
  const int rc_initial = seg.run();
  if (seg.termination_cause() == gutibm::TerminationCause::AuditDivergence) {
    const Int halted_step = seg.step_count();
    const Real halted_time = seg.time();
    const std::string ckpt_path = gutibm::resolve_test_h5_path(
        "GUTIBM_TEST_LIVE_HALT_H5", "l2_live_halt");
    TempFileCleaner cleaner{ckpt_path};
    seg.write_checkpoint(ckpt_path);

    MucusSegment resumed;
    resumed.init_from_checkpoint(cfg, ckpt_path);
    check(resumed.termination_cause() ==
              gutibm::TerminationCause::AuditDivergence,
          "restored segment must retain AuditDivergence termination_cause");
    check(!resumed.termination_detail().empty(),
          "restored segment must retain non-empty termination_detail");
    const int rc_resumed = resumed.run();
    check(rc_resumed == rc_initial,
          "restarted halted segment must immediately return AuditDivergence");
    check(resumed.step_count() == halted_step &&
              std::abs(resumed.time() - halted_time) <= 1.0e-12,
          "restarted halted segment must not advance past the failed audit");
  }
}

#else

void test_non_hdf5_lean_snapshot_init_fails_closed() {
  std::cout << "[test] NonHdf5LeanSnapshotInitFailsClosed\n";
  SimulationConfig cfg = make_dualzone_live_option_b_config();
  cfg.layer2.lean_snapshot_file = "non_hdf5_lean_snapshot.h5";
  cfg.layer2.lean_snapshot_interval_steps = 2;
  bool threw = false;
  try {
    MucusSegment seg;
    seg.init(cfg);
  } catch (const ConfigError&) {
    threw = true;
  }
  check(threw,
        "MucusSegment::init must throw ConfigError when lean_snapshot_file is "
        "set in a non-HDF5 build");
}

#endif  // GUTIBM_HDF5

void test_lean_snapshot_interval_validation() {
  std::cout << "[test] LeanSnapshotIntervalValidation\n";
  SimulationConfig cfg = make_dualzone_live_option_b_config();
  cfg.layer2.lean_snapshot_file = "missing_interval_lean_snapshot.h5";
  cfg.layer2.lean_snapshot_interval_steps = 0;
  bool threw = false;
  try {
    MucusSegment seg;
    seg.init(cfg);
  } catch (const ConfigError&) {
    threw = true;
  }
  check(threw,
        "MucusSegment::init must throw ConfigError when lean_snapshot_file is "
        "set with lean_snapshot_interval_steps == 0");
}

}  // namespace

int main() {
  test_packed_struct_layout_matches_python();
  test_collect_records_and_profiles_on_live_dualzone_segment();
#ifdef GUTIBM_HDF5
  test_write_and_inspect_lean_hdf5_snapshot();
  test_live_slot_checkpoint_roundtrip();
  test_live_slot_checkpoint_restores_from_read_only_directory();
  test_live_checkpoint_preserves_continuing_trajectory_bit_exact();
  test_restart_preserves_live_audit_halt();
#else
  test_non_hdf5_lean_snapshot_init_fails_closed();
  std::cout << "[skip] WriteAndInspectLeanHDF5Snapshot (no GUTIBM_HDF5)\n";
  std::cout << "[skip] LiveSlotCheckpointRoundTrip (no GUTIBM_HDF5)\n";
#endif
  test_lean_snapshot_interval_validation();
  std::cout << "ALL segment_microscopy_io tests passed.\n";
  return 0;
}
