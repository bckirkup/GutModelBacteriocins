/* -----------------------------------------------------------------------
   GutIBM – Cycle 8 Pre-Freeze Hygiene (Part A):
   End-to-end HDF5 integration test for MucusSegment::init() +
   MucusSegment::run() lean microscopy snapshot wiring via strict JSON
   InputParser::parse().
   ----------------------------------------------------------------------- */

#include "error.h"
#include "input_parser.h"
#include "path_utils.h"
#include "segment.h"
#include "segment_microscopy_io.h"
#include "types.h"

extern "C" {
#include <hdf5.h>
}

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

using gutibm::ConfigError;
using gutibm::InputParser;
using gutibm::LeanAgentRecord;
using gutibm::LeanLatticePatchRecord;
using gutibm::MucusSegment;
using gutibm::SimulationConfig;

namespace {

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

struct TempDirGuard {
  std::filesystem::path dir;
  explicit TempDirGuard(std::string path) : dir(std::move(path)) {}
  ~TempDirGuard() {
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
  }
  TempDirGuard(const TempDirGuard&) = delete;
  TempDirGuard& operator=(const TempDirGuard&) = delete;
};

std::string json_escape_path(const std::filesystem::path& p) {
  std::string out;
  for (const char ch : p.string()) {
    if (ch == '\\') {
      out += R"(\\)";
    } else if (ch == '"') {
      out += R"(\")";
    } else {
      out += ch;
    }
  }
  return out;
}

void write_text(const std::filesystem::path& p, const std::string& content) {
  std::ofstream out(p, std::ios::trunc);
  check(out.good(), "failed to open temp JSON config for writing");
  out << content;
  out.close();
  check(out.good(), "failed to write temp JSON config");
}

std::string read_str_attr(hid_t loc_id, const char* name) {
  const hid_t attr = H5Aopen(loc_id, name, H5P_DEFAULT);
  check(attr >= 0, std::format("missing string attribute '{}'", name));
  const hid_t atype = H5Aget_type(attr);
  check(atype >= 0, std::format("cannot inspect attr type '{}'", name));
  const size_t sz = H5Tget_size(atype);
  std::string buf(sz, '\0');
  check(H5Aread(attr, atype, buf.data()) >= 0,
        std::format("cannot read string attribute '{}'", name));
  H5Tclose(atype);
  H5Aclose(attr);
  while (!buf.empty() && buf.back() == '\0') {
    buf.pop_back();
  }
  return buf;
}

template <typename T>
T read_scalar_attr(hid_t loc_id, const char* name, hid_t mem_type) {
  const hid_t attr = H5Aopen(loc_id, name, H5P_DEFAULT);
  check(attr >= 0, std::format("missing scalar attribute '{}'", name));
  T val{};
  check(H5Aread(attr, mem_type, &val) >= 0,
        std::format("cannot read scalar attribute '{}'", name));
  H5Aclose(attr);
  return val;
}

void verify_step_group(hid_t fid,
                       uint64_t expected_step,
                       double expected_time_s,
                       int expected_n_z_bins,
                       double expected_z_barrier_um,
                       double expected_patch_spacing_um) {
  const std::string grp_path = std::format("/snapshots/step_{:06}", expected_step);
  check(H5Lexists(fid, grp_path.c_str(), H5P_DEFAULT) > 0,
        std::format("expected snapshot group '{}' to exist", grp_path));

  const hid_t grp = H5Gopen2(fid, grp_path.c_str(), H5P_DEFAULT);
  check(grp >= 0, std::format("cannot open snapshot group '{}'", grp_path));

  check(read_str_attr(grp, "schema_version") == "1.0.0",
        "step schema_version must be 1.0.0");
  check(read_scalar_attr<uint64_t>(grp, "step_idx", H5T_NATIVE_UINT64) ==
            expected_step,
        "step_idx attribute mismatch");
  check(std::abs(read_scalar_attr<double>(grp, "time_s", H5T_NATIVE_DOUBLE) -
                 expected_time_s) <= 1.0e-9,
        "time_s attribute mismatch");
  check(read_scalar_attr<int64_t>(grp, "n_live_patches", H5T_NATIVE_INT64) == 2,
        "n_live_patches attribute must equal 2");
  check(read_scalar_attr<int64_t>(grp, "n_z_bins", H5T_NATIVE_INT64) ==
            expected_n_z_bins,
        "n_z_bins attribute mismatch");
  check(std::abs(read_scalar_attr<double>(grp, "z_barrier_um",
                                          H5T_NATIVE_DOUBLE) -
                 expected_z_barrier_um) <= 1.0e-9,
        "z_barrier_um attribute mismatch");
  check(std::abs(read_scalar_attr<double>(grp, "patch_spacing_um",
                                          H5T_NATIVE_DOUBLE) -
                 expected_patch_spacing_um) <= 1.0e-9,
        "patch_spacing_um attribute mismatch");
  check(read_scalar_attr<int64_t>(grp, "lattice_nx", H5T_NATIVE_INT64) == 2 &&
            read_scalar_attr<int64_t>(grp, "lattice_ny", H5T_NATIVE_INT64) == 2,
        "lattice_nx/lattice_ny attributes must equal 2x2");

  // 1. agents dataset (30-byte compound, non-empty)
  {
    const hid_t ds = H5Dopen2(grp, "agents", H5P_DEFAULT);
    check(ds >= 0, "missing agents dataset");
    const hid_t dtype = H5Dget_type(ds);
    const hid_t space = H5Dget_space(ds);
    check(H5Tget_class(dtype) == H5T_COMPOUND,
          "agents dataset must use H5T_COMPOUND");
    check(H5Tget_size(dtype) == sizeof(LeanAgentRecord) &&
              H5Tget_size(dtype) == 30,
          "agents compound record size must be 30 bytes");
    std::array<hsize_t, 1> dims{0};
    check(H5Sget_simple_extent_ndims(space) == 1, "agents must be 1D");
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    check(dims[0] > 0, "agents dataset must be non-empty");
    H5Sclose(space);
    H5Tclose(dtype);
    H5Dclose(ds);
  }

  // 2. z_profiles dataset ([2, n_z_bins, 4], non-empty)
  {
    const hid_t ds = H5Dopen2(grp, "z_profiles", H5P_DEFAULT);
    check(ds >= 0, "missing z_profiles dataset");
    const hid_t space = H5Dget_space(ds);
    check(H5Sget_simple_extent_ndims(space) == 3, "z_profiles must be 3D");
    std::array<hsize_t, 3> dims{0, 0, 0};
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    check(dims[0] == 2 &&
              dims[1] == static_cast<hsize_t>(expected_n_z_bins) &&
              dims[2] == 4,
          "z_profiles dims must be [2, n_z_bins, 4]");
    H5Sclose(space);
    H5Dclose(ds);
  }

  // 3. z_bins_um dataset ([n_z_bins], non-empty and strictly increasing)
  {
    const hid_t ds = H5Dopen2(grp, "z_bins_um", H5P_DEFAULT);
    check(ds >= 0, "missing z_bins_um dataset");
    const hid_t space = H5Dget_space(ds);
    check(H5Sget_simple_extent_ndims(space) == 1, "z_bins_um must be 1D");
    std::array<hsize_t, 1> dims{0};
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    check(dims[0] == static_cast<hsize_t>(expected_n_z_bins),
          "z_bins_um length mismatch");
    std::vector bins(dims[0], 0.0F);
    check(H5Dread(ds, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                  bins.data()) >= 0,
          "cannot read z_bins_um");
    for (size_t i = 0; i < bins.size(); ++i) {
      check(std::isfinite(bins[i]) && bins[i] > 0.0F && bins[i] < 150.0F,
            "z_bins_um value out of (0, 150) um range");
      if (i > 0) {
        check(bins[i] > bins[i - 1], "z_bins_um must be strictly increasing");
      }
    }
    H5Sclose(space);
    H5Dclose(ds);
  }

  // 4. lattice_summary dataset (18-byte compound, non-empty)
  {
    const hid_t ds = H5Dopen2(grp, "lattice_summary", H5P_DEFAULT);
    check(ds >= 0, "missing lattice_summary dataset");
    const hid_t dtype = H5Dget_type(ds);
    const hid_t space = H5Dget_space(ds);
    check(H5Tget_class(dtype) == H5T_COMPOUND,
          "lattice_summary dataset must use H5T_COMPOUND");
    check(H5Tget_size(dtype) == sizeof(LeanLatticePatchRecord) &&
              H5Tget_size(dtype) == 18,
          "lattice_summary compound record size must be 18 bytes");
    std::array<hsize_t, 1> dims{0};
    check(H5Sget_simple_extent_ndims(space) == 1, "lattice_summary must be 1D");
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    check(dims[0] == 4, "lattice_summary must contain 4 patches");
    H5Sclose(space);
    H5Tclose(dtype);
    H5Dclose(ds);
  }

  H5Gclose(grp);
}

std::string build_strict_json_config(const std::filesystem::path& snap_path,
                                     double total_time_s,
                                     int interval_steps,
                                     const std::string& extra_layer2_fields) {
  return std::format(
      R"({{
  "seed": 440199,
  "bio_dt": 60.0,
  "total_time": {},
  "grid_dx": 4.0e-6,
  "initial_strains": [
    {{"type": 0, "name": "producer", "count": 8, "mu_max": 3.5e-4, "plasmids": ["ColE2"], "receptor_expression": {{"BtuB": 1.0}}}},
    {{"type": 1, "name": "sensitive", "count": 8, "mu_max": 3.5e-4, "plasmids": [], "receptor_expression": {{"BtuB": 1.0}}}},
    {{"type": 2, "name": "resistant", "count": 8, "mu_max": 3.5e-4, "plasmids": [], "receptor_expression": {{"BtuB": 0.0}}}}
  ],
  "layer2": {{
    "enabled": true,
    "n_patches": 4,
    "lattice_enabled": true,
    "lattice_nx": 2,
    "lattice_ny": 2,
    "patch_spacing_um": 60.0,
    "patch_lateral_m": 60.0e-6,
    "patch_depth_m": 150.0e-6,
    "mucus_thickness_m": 150.0e-6,
    "initial_patch_fraction": 1.0,
    "initial_founder_cells": 18,
    "bloom_factor": 0.0,
    "use_patch_table_v2": true,
    "allow_reference_patch_table_v2": true,
    "genotype_aware_tabulated": true,
    "use_dualzone_150um_stratum": true,
    "colicin_receptor": "BtuB",
    "colicin_ligand_conc_mol_m3": 1.0e-9,
    "sos_basal_lysis_rate_per_s": 1.0e-5,
    "inner_penetration": 0.5,
    "outer_retention": 0.5,
    "live_physics_mode": "inherit",
    "live_oxygen_preset": "tissue_robin_healthy_150um",
    "audit": {{
      "patch_indices": [0, 3],
      "halt_on_exceed": false
    }},
    "lean_snapshot_file": "{}",
    "lean_snapshot_interval_steps": {},
    "lean_snapshot_z_barrier_um": 95.0,
    "lean_snapshot_n_z_bins": 24,
    "lean_snapshot_patch_spacing_um": 60.0,
    "lean_snapshot_compression_level": 4{}
  }}
}}
)",
      total_time_s, json_escape_path(snap_path), interval_steps,
      extra_layer2_fields);
}

void test_e2e_strict_json_run_emits_lean_snapshots(
    const std::filesystem::path& work_dir) {
  std::cout << "[test] E2EStrictJsonRunEmitsLeanSnapshots\n";
  const std::filesystem::path snap_path = work_dir / "e2e_lean.h5";
  const std::filesystem::path cfg_path = work_dir / "e2e_config.json";

  // 5 steps (300 s at bio_dt = 60 s) with interval 2 => steps 0, 2, 4, and final 5.
  write_text(cfg_path, build_strict_json_config(snap_path, 300.0, 2, ""));

  const SimulationConfig cfg = InputParser::parse(cfg_path.string());
  check(cfg.layer2.lean_snapshot_file == snap_path.string(),
        "parsed lean_snapshot_file mismatch");
  check(cfg.layer2.lean_snapshot_interval_steps == 2,
        "parsed lean_snapshot_interval_steps mismatch");
  check(std::abs(cfg.layer2.lean_snapshot_z_barrier_um - 95.0) <= 1.0e-12,
        "parsed lean_snapshot_z_barrier_um mismatch");
  check(cfg.layer2.lean_snapshot_n_z_bins == 24,
        "parsed lean_snapshot_n_z_bins mismatch");
  check(std::abs(cfg.layer2.lean_snapshot_patch_spacing_um - 60.0) <= 1.0e-12,
        "parsed lean_snapshot_patch_spacing_um mismatch");
  check(cfg.layer2.lean_snapshot_compression_level == 4,
        "parsed lean_snapshot_compression_level mismatch");

  MucusSegment seg;
  seg.init(cfg);
  const int rc = seg.run();
  check(rc == 0, "MucusSegment::run() must return 0");
  check(std::filesystem::exists(snap_path), "lean snapshot HDF5 file not created");

  const hid_t fid = H5Fopen(snap_path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  check(fid >= 0, "cannot open emitted lean snapshot HDF5 file");
  check(read_str_attr(fid, "schema_version") == "1.0.0",
        "root schema_version must be 1.0.0");

  verify_step_group(fid, 0, 0.0, 24, 95.0, 60.0);
  verify_step_group(fid, 2, 120.0, 24, 95.0, 60.0);
  verify_step_group(fid, 4, 240.0, 24, 95.0, 60.0);
  verify_step_group(fid, 5, 300.0, 24, 95.0, 60.0);

  check(H5Lexists(fid, "/snapshots/step_000001", H5P_DEFAULT) == 0,
        "step_000001 must not be emitted when interval is 2");
  check(H5Lexists(fid, "/snapshots/step_000003", H5P_DEFAULT) == 0,
        "step_000003 must not be emitted when interval is 2");

  H5Fclose(fid);
}

void test_checkpoint_resume_appends_without_truncating(
    const std::filesystem::path& work_dir) {
  std::cout << "[test] CheckpointResumeAppendsWithoutTruncating\n";
  const std::filesystem::path snap_path = work_dir / "resume_lean.h5";
  const std::filesystem::path ckpt_path = work_dir / "resume_ckpt.h5";
  const std::filesystem::path cfg1_path = work_dir / "resume_part1.json";
  const std::filesystem::path cfg2_path = work_dir / "resume_part2.json";

  const std::string ckpt_extra = std::format(
      R"(,
    "checkpoint_file": "{}",
    "checkpoint_final": true)",
      json_escape_path(ckpt_path));
  write_text(cfg1_path, build_strict_json_config(snap_path, 120.0, 2, ckpt_extra));

  const SimulationConfig cfg1 = InputParser::parse(cfg1_path.string());
  MucusSegment seg1;
  seg1.init(cfg1);
  check(seg1.run() == 0, "phase-1 run must succeed");
  check(std::filesystem::exists(ckpt_path), "phase-1 checkpoint missing");

  write_text(cfg2_path, build_strict_json_config(snap_path, 240.0, 2, ""));
  const SimulationConfig cfg2 = InputParser::parse(cfg2_path.string());
  MucusSegment seg2;
  seg2.init_from_checkpoint(cfg2, ckpt_path.string());
  check(seg2.run() == 0, "resumed phase-2 run must succeed");

  const hid_t fid = H5Fopen(snap_path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  check(fid >= 0, "cannot open resumed lean snapshot HDF5 file");
  verify_step_group(fid, 0, 0.0, 24, 95.0, 60.0);
  verify_step_group(fid, 2, 120.0, 24, 95.0, 60.0);
  verify_step_group(fid, 4, 240.0, 24, 95.0, 60.0);
  H5Fclose(fid);
}

void test_checkpoint_rewind_prunes_superseded_snapshots(
    const std::filesystem::path& work_dir) {
  std::cout << "[test] CheckpointRewindPrunesSupersededSnapshots\n";
  const std::filesystem::path snap_path = work_dir / "rewind_lean.h5";
  const std::filesystem::path ckpt_path = work_dir / "rewind_step2_ckpt.h5";
  const std::filesystem::path cfg1_path = work_dir / "rewind_part1.json";
  const std::filesystem::path cfg2_path = work_dir / "rewind_part2.json";
  const std::filesystem::path cfg3_path = work_dir / "rewind_part3.json";

  // Phase 1: run to step 2 (120 s) and save checkpoint at step 2.
  const std::string ckpt_extra = std::format(
      R"(,
    "checkpoint_file": "{}",
    "checkpoint_final": true)",
      json_escape_path(ckpt_path));
  write_text(cfg1_path, build_strict_json_config(snap_path, 120.0, 2, ckpt_extra));
  {
    const SimulationConfig cfg1 = InputParser::parse(cfg1_path.string());
    MucusSegment seg1;
    seg1.init(cfg1);
    check(seg1.run() == 0, "rewind phase-1 run must succeed");
  }

  // Phase 2: continue from step-2 checkpoint to step 6 (360 s) into same archive.
  write_text(cfg2_path, build_strict_json_config(snap_path, 360.0, 2, ""));
  {
    const SimulationConfig cfg2 = InputParser::parse(cfg2_path.string());
    MucusSegment seg2;
    seg2.init_from_checkpoint(cfg2, ckpt_path.string());
    check(seg2.run() == 0, "rewind phase-2 run must succeed");
  }
  {
    const hid_t fid = H5Fopen(snap_path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    check(fid >= 0, "cannot open phase-2 rewind archive");
    check(H5Lexists(fid, "/snapshots/step_000006", H5P_DEFAULT) > 0,
          "phase-2 must write step_000006 before rewind");
    H5Fclose(fid);
  }

  // Phase 3: rewind to step-2 checkpoint and stop earlier at step 4 (240 s).
  write_text(cfg3_path, build_strict_json_config(snap_path, 240.0, 2, ""));
  {
    const SimulationConfig cfg3 = InputParser::parse(cfg3_path.string());
    MucusSegment seg3;
    seg3.init_from_checkpoint(cfg3, ckpt_path.string());
    check(seg3.run() == 0, "rewind phase-3 run must succeed");
  }

  const hid_t fid = H5Fopen(snap_path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  check(fid >= 0, "cannot open rewound lean snapshot HDF5 file");
  verify_step_group(fid, 0, 0.0, 24, 95.0, 60.0);
  verify_step_group(fid, 2, 120.0, 24, 95.0, 60.0);
  verify_step_group(fid, 4, 240.0, 24, 95.0, 60.0);
  check(H5Lexists(fid, "/snapshots/step_000006", H5P_DEFAULT) == 0,
        "superseded step_000006 must be pruned when rewinding from step 2");
  H5Fclose(fid);
}

void test_wave_f2b_config_shape_initializes_and_writes(
    const std::filesystem::path& work_dir) {
  std::cout << "[test] WaveF2bConfigShapeInitializesAndWrites\n";
  const std::filesystem::path snap_path = work_dir / "f2b_shape_lean.h5";
  const std::filesystem::path cfg_path = work_dir / "f2b_shape_config.json";
  const std::string cfg_json = std::format(
      R"({{
  "seed": 20262501,
  "bio_dt": 60.0,
  "total_time": 120.0,
  "domain_x": 300.0e-6,
  "domain_y": 300.0e-6,
  "domain_z": 150.0e-6,
  "qssa.drift_envelope_policy": "auto",
  "closure.enforce_reaction_clip": true,
  "qssa.fmm_near_cutoff": 20.0e-6,
  "metabolism.yield_carbon": 50.0,
  "metabolism.acid_inhibition_enabled": false,
  "metabolism.acid_inhibition_Ki": 100.0,
  "oxygen.preset": "tissue_robin_healthy_dtn",
  "_oxygen_preset_hash": "7bfe901346d98657",
  "initial_strains": [
    {{"type": 1, "name": "focal_ecoli", "count": 20, "plasmids": []}}
  ],
  "layer2": {{
    "enabled": true,
    "n_patches": 36,
    "patch_lateral_m": 60.0e-6,
    "patch_depth_m": 150.0e-6,
    "mucus_thickness_m": 150.0e-6,
    "use_dualzone_150um_stratum": true,
    "inner_penetration": 0.40,
    "outer_retention": 0.50,
    "lattice_enabled": true,
    "lattice_nx": 6,
    "lattice_ny": 6,
    "patch_spacing_um": 60.0,
    "lattice_p_local": 0.80,
    "lattice_periodic_bc": true,
    "live_physics_mode": "inherit",
    "live_oxygen_preset": "tissue_robin_healthy_dtn",
    "audit": {{
      "patch_indices": [7, 10, 25, 28],
      "halt_on_exceed": false
    }},
    "summary_interval_steps": 2,
    "lean_snapshot_file": "{}",
    "lean_snapshot_interval_steps": 2,
    "lean_snapshot_patch_spacing_um": 60.0
  }},
  "_wave_f2_layer2_spec": {{"cpp_lean_snapshot_writer_wiring_required": false}}
}}
)",
      json_escape_path(snap_path));
  write_text(cfg_path, cfg_json);

  const SimulationConfig cfg = InputParser::parse(cfg_path.string());
  MucusSegment seg;
  seg.init(cfg);
  check(seg.live_slot_count() == 4, "F2b config must initialize 4 live slots");
  check(seg.run() == 0, "F2b config MucusSegment::run() must return 0");
  check(std::filesystem::exists(snap_path), "F2b lean snapshot file not created");

  const hid_t fid = H5Fopen(snap_path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  check(fid >= 0, "cannot open F2b lean snapshot file");
  check(H5Lexists(fid, "/snapshots/step_000000", H5P_DEFAULT) > 0,
        "F2b step_000000 missing");
  check(H5Lexists(fid, "/snapshots/step_000002", H5P_DEFAULT) > 0,
        "F2b step_000002 missing");
  const hid_t grp = H5Gopen2(fid, "/snapshots/step_000002", H5P_DEFAULT);
  check(grp >= 0, "cannot open F2b step_000002 group");
  check(read_scalar_attr<int64_t>(grp, "n_live_patches", H5T_NATIVE_INT64) == 4,
        "F2b n_live_patches attribute must equal 4");
  H5Gclose(grp);
  H5Fclose(fid);
}

void test_strict_parsing_and_fail_closed_validation(
    const std::filesystem::path& work_dir) {
  std::cout << "[test] StrictParsingAndFailClosedValidation\n";

  // 1. Omitted lean_snapshot_* keys remain disabled (backward-compatible default)
  {
    const std::filesystem::path cfg_path = work_dir / "default_disabled.json";
    write_text(cfg_path, R"({"seed": 42, "layer2": {"enabled": true}})");
    const SimulationConfig cfg = InputParser::parse(cfg_path.string());
    check(cfg.layer2.lean_snapshot_file.empty(),
          "lean_snapshot_file must default to empty");
    check(cfg.layer2.lean_snapshot_interval_steps == 0,
          "lean_snapshot_interval_steps must default to 0");
    check(cfg.layer2.lean_snapshot_n_z_bins == 38,
          "lean_snapshot_n_z_bins must default to 38");
    check(cfg.layer2.lean_snapshot_compression_level == 6,
          "lean_snapshot_compression_level must default to 6");
  }

  // 2. Unknown layer2.lean_snapshot_* key rejected fail-closed
  {
    const std::filesystem::path cfg_path = work_dir / "unknown_key.json";
    write_text(cfg_path,
               R"({"layer2": {"enabled": true, "lean_snapshot_unknown": 1}})");
    bool threw = false;
    try {
      (void)InputParser::parse(cfg_path.string());
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw, "unknown layer2.lean_snapshot_unknown key must throw ConfigError");
  }

  // 3. Non-string lean_snapshot_file rejected fail-closed
  {
    const std::filesystem::path cfg_path = work_dir / "bad_file_type.json";
    write_text(cfg_path,
               R"({"layer2": {"enabled": true, "lean_snapshot_file": 123}})");
    bool threw = false;
    try {
      (void)InputParser::parse(cfg_path.string());
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw, "non-string layer2.lean_snapshot_file must throw ConfigError");
  }

  // 4. Out-of-bounds compression_level rejected fail-closed
  {
    const std::filesystem::path cfg_path = work_dir / "bad_compression.json";
    write_text(
        cfg_path,
        R"({"layer2": {"enabled": true, "lean_snapshot_compression_level": 10}})");
    bool threw = false;
    try {
      (void)InputParser::parse(cfg_path.string());
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "out-of-range lean_snapshot_compression_level must throw ConfigError");
  }

  // 5. lean_snapshot_file with interval == 0 rejected in MucusSegment::init()
  {
    const std::filesystem::path snap_path = work_dir / "bad_interval.h5";
    const std::filesystem::path cfg_path = work_dir / "bad_interval.json";
    write_text(cfg_path, build_strict_json_config(snap_path, 120.0, 0, ""));
    const SimulationConfig cfg = InputParser::parse(cfg_path.string());
    bool threw = false;
    try {
      MucusSegment seg;
      seg.init(cfg);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw,
          "MucusSegment::init must reject lean_snapshot_file with interval 0");
    check(!std::filesystem::exists(snap_path),
          "rejected init must not create snapshot file");
  }
}

}  // namespace

int main() {
  const TempDirGuard work{gutibm::secure_temp_dir("l2_lean_e2e_")};
  test_e2e_strict_json_run_emits_lean_snapshots(work.dir);
  test_checkpoint_resume_appends_without_truncating(work.dir);
  test_checkpoint_rewind_prunes_superseded_snapshots(work.dir);
  test_wave_f2b_config_shape_initializes_and_writes(work.dir);
  test_strict_parsing_and_fail_closed_validation(work.dir);
  std::cout << "ALL layer2_lean_snapshot_e2e tests passed.\n";
  return 0;
}
