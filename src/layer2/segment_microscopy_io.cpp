/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A4b):
   Lean live-patch microscopy HDF5 snapshot writer implementation.
   ----------------------------------------------------------------------- */

#include "segment_microscopy_io.h"

#include "chemical_field.h"
#include "domain.h"
#include "error.h"
#include "path_utils.h"
#include "simulation.h"
#include "species_names.h"
#include "vbf.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#include <format>
#endif

#include <algorithm>
#include <charconv>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm {

namespace {

constexpr Real kUmPerMeter = 1.0e6;
constexpr Real kFgPerKg = 1.0e18;
// 42 mmHg oxygen tension corresponds to 5.5e-2 mol/m^3 (chem_environment_config.h).
constexpr Real kO2MmHgPerMolPerM3 = 42.0 / 5.5e-2;
constexpr Real kColicinNmPerMolPerM3 = 1.0e6;
constexpr Real kDefaultPatchExtentUm = 60.0;

[[nodiscard]] uint8_t resolve_patch_type_code(const MucusSegment& seg,
                                              Int patch_id) {
  const auto& patches = seg.patches();
  if (patch_id >= 0 && static_cast<size_t>(patch_id) < patches.size()) {
    const Patch& direct = patches[static_cast<size_t>(patch_id)];
    if (direct.id == patch_id) {
      return static_cast<uint8_t>(to_underlying(direct.type));
    }
  }
  for (const Patch& patch : patches) {
    if (patch.id == patch_id) {
      return static_cast<uint8_t>(to_underlying(patch.type));
    }
  }
  return static_cast<uint8_t>(to_underlying(PatchType::ExposedProximal));
}

[[nodiscard]] uint8_t encode_agent_state_flags(const Agent& agent) noexcept {
  unsigned int flags = 0U;
  if (agent.state == PhenoState::SOS_INDUCED) {
    flags |= static_cast<unsigned int>(kStateFlagSosInduced);
  }
  if (agent.respired_oxygen_rate > 0.0) {
    flags |= static_cast<unsigned int>(kStateFlagRespiring);
  }
  if (agent.realized_fermentation_fraction > 0.0) {
    flags |= static_cast<unsigned int>(kStateFlagFermenting);
  }
  if (agent.motility.is_stopped) {
    flags |= static_cast<unsigned int>(kStateFlagMucinBound);
  }
  return static_cast<uint8_t>(flags);
}

[[nodiscard]] LeanAgentRecord make_agent_record(const Agent& agent,
                                                uint16_t patch_id,
                                                uint8_t patch_type,
                                                Real z_barrier_um) noexcept {
  LeanAgentRecord rec;
  rec.patch_id = patch_id;
  rec.patch_type = patch_type;
  const Real z_um = agent.x[2] * kUmPerMeter;
  rec.stratum_id = (z_um >= z_barrier_um) ? kStratumOuter : kStratumInner;
  const Int clamped_strain = std::clamp<Int>(agent.identity.type, 0, 255);
  rec.strain_id = static_cast<uint8_t>(clamped_strain);
  rec.state_flags = encode_agent_state_flags(agent);
  rec.lineage_id = static_cast<uint32_t>(agent.genome.lineage_id & 0xFFFFFFFFULL);
  rec.x_um = static_cast<float>(agent.x[0] * kUmPerMeter);
  rec.y_um = static_cast<float>(agent.x[1] * kUmPerMeter);
  rec.z_um = static_cast<float>(z_um);
  rec.mu_realized_per_s = static_cast<float>(agent.mu_realized);
  const Real cell_mass_kg = (agent.biomass > 0.0) ? agent.biomass : agent.mass;
  rec.mass_fg = static_cast<float>(cell_mass_kg * kFgPerKg);
  return rec;
}

[[nodiscard]] std::vector<Int> find_colicin_species(const ChemicalField& chem) {
  static constexpr std::array<const char*, 5> kColicinNames = {
      species::BACTERIOCIN_BTUB,
      species::BACTERIOCIN_FEPA,
      species::BACTERIOCIN_CIRA,
      species::BACTERIOCIN_FHUA,
      species::BACTERIOCIN_LUMPED,
  };
  std::vector<Int> indices;
  for (const char* name : kColicinNames) {
    if (const Int idx = chem.find(name); idx >= 0) {
      indices.push_back(idx);
    }
  }
  return indices;
}

struct SliceFieldAverages {
  Real o2_mmhg = 0.0;
  Real carbon_mm = 0.0;
  Real colicin_nm = 0.0;
};

[[nodiscard]] SliceFieldAverages average_z_slice(
    const Domain& domain,
    const ChemicalField& chem,
    Int iz,
    Int o2_idx,
    Int carbon_idx,
    const std::vector<Int>& colicin_indices) {
  const Int x_begin = domain.local_grid_x_begin();
  const Int x_end = domain.local_grid_x_end();
  const Int ny = domain.ny();
  const Int xy_count = std::max<Int>(1, (x_end - x_begin) * ny);

  Real o2_sum = 0.0;
  Real carbon_sum = 0.0;
  Real colicin_sum = 0.0;

  for (Int iy = 0; iy < ny; ++iy) {
    for (Int ix = x_begin; ix < x_end; ++ix) {
      const Int cell = domain.cell_index(ix, iy, iz);
      if (o2_idx >= 0) {
        o2_sum += chem.conc_global(o2_idx, cell);
      }
      if (carbon_idx >= 0) {
        carbon_sum += chem.conc_global(carbon_idx, cell);
      }
      for (const Int col_idx : colicin_indices) {
        colicin_sum += chem.conc_global(col_idx, cell);
      }
    }
  }

  const Real inv_n = 1.0 / static_cast<Real>(xy_count);
  SliceFieldAverages avg;
  avg.o2_mmhg = std::max<Real>(0.0, o2_sum * inv_n * kO2MmHgPerMolPerM3);
  avg.carbon_mm = std::max<Real>(0.0, carbon_sum * inv_n);
  avg.colicin_nm = std::max<Real>(0.0, colicin_sum * inv_n * kColicinNmPerMolPerM3);
  return avg;
}

void fill_slot_z_profile(const Simulation& sim,
                         int n_z_bins,
                         float* slot_out) {
  const Domain& domain = sim.domain();
  const ChemicalField& chem = sim.chemical_field();
  const Int nz = domain.nz();
  const auto vbf_density = static_cast<float>(sim.vbf().density());
  if (nz <= 0) {
    for (int b = 0; b < n_z_bins; ++b) {
      const auto base = static_cast<size_t>(b) * kRadialZProfileChannels;
      slot_out[base + 3] = vbf_density;
    }
    return;
  }

  const Int o2_idx = chem.find(species::OXYGEN);
  const Int carbon_idx = chem.find(species::CARBON);
  const std::vector<Int> colicin_indices = find_colicin_species(chem);

  std::vector<SliceFieldAverages> slices(static_cast<size_t>(nz));
  for (Int iz = 0; iz < nz; ++iz) {
    slices[static_cast<size_t>(iz)] =
        average_z_slice(domain, chem, iz, o2_idx, carbon_idx, colicin_indices);
  }

  std::vector bin_o2(static_cast<size_t>(n_z_bins), Real{0.0});
  std::vector bin_c(static_cast<size_t>(n_z_bins), Real{0.0});
  std::vector bin_col(static_cast<size_t>(n_z_bins), Real{0.0});
  std::vector bin_counts(static_cast<size_t>(n_z_bins), 0);

  for (Int iz = 0; iz < nz; ++iz) {
    const Real z_frac = (static_cast<Real>(iz) + 0.5) / static_cast<Real>(nz);
    const int bin = std::clamp(
        static_cast<int>(std::floor(z_frac * static_cast<Real>(n_z_bins))),
        0, n_z_bins - 1);
    const auto b_idx = static_cast<size_t>(bin);
    const auto z_idx = static_cast<size_t>(iz);
    bin_o2[b_idx] += slices[z_idx].o2_mmhg;
    bin_c[b_idx] += slices[z_idx].carbon_mm;
    bin_col[b_idx] += slices[z_idx].colicin_nm;
    ++bin_counts[b_idx];
  }

  for (int b = 0; b < n_z_bins; ++b) {
    const auto b_idx = static_cast<size_t>(b);
    const size_t base = b_idx * kRadialZProfileChannels;
    if (bin_counts[b_idx] > 0) {
      const Real inv_c = 1.0 / static_cast<Real>(bin_counts[b_idx]);
      slot_out[base + 0] = static_cast<float>(bin_o2[b_idx] * inv_c);
      slot_out[base + 1] = static_cast<float>(bin_c[b_idx] * inv_c);
      slot_out[base + 2] = static_cast<float>(bin_col[b_idx] * inv_c);
    } else {
      const Real bin_frac =
          (static_cast<Real>(b) + 0.5) / static_cast<Real>(n_z_bins);
      const Int nearest_iz = std::clamp<Int>(
          static_cast<Int>(std::floor(bin_frac * static_cast<Real>(nz))),
          0, nz - 1);
      const auto z_idx = static_cast<size_t>(nearest_iz);
      slot_out[base + 0] = static_cast<float>(slices[z_idx].o2_mmhg);
      slot_out[base + 1] = static_cast<float>(slices[z_idx].carbon_mm);
      slot_out[base + 2] = static_cast<float>(slices[z_idx].colicin_nm);
    }
    slot_out[base + 3] = vbf_density;
  }
}

#ifdef GUTIBM_HDF5

enum class H5HandleKind : uint8_t {
  None = 0,
  File = 1,
  Group = 2,
  Dataset = 3,
  Dataspace = 4,
  Datatype = 5,
  Attribute = 6,
  PropertyList = 7,
};

struct H5Handle {
  hid_t id = -1;
  H5HandleKind kind = H5HandleKind::None;

  H5Handle() = default;
  H5Handle(hid_t handle, H5HandleKind handle_kind) noexcept
      : id(handle), kind(handle_kind) {}
  ~H5Handle() { reset(); }
  H5Handle(const H5Handle&) = delete;
  H5Handle& operator=(const H5Handle&) = delete;
  H5Handle(H5Handle&& other) noexcept : id(other.id), kind(other.kind) {
    other.id = -1;
    other.kind = H5HandleKind::None;
  }
  H5Handle& operator=(H5Handle&& other) noexcept {
    if (this != &other) {
      reset();
      id = other.id;
      kind = other.kind;
      other.id = -1;
      other.kind = H5HandleKind::None;
    }
    return *this;
  }
  void reset() noexcept {
    if (id < 0) return;
    using enum H5HandleKind;
    switch (kind) {
      case File: (void)H5Fclose(id); break;
      case Group: (void)H5Gclose(id); break;
      case Dataset: (void)H5Dclose(id); break;
      case Dataspace: (void)H5Sclose(id); break;
      case Datatype: (void)H5Tclose(id); break;
      case Attribute: (void)H5Aclose(id); break;
      case PropertyList: (void)H5Pclose(id); break;
      case None: break;
    }
    id = -1;
    kind = H5HandleKind::None;
  }
  [[nodiscard]] bool valid() const noexcept { return id >= 0; }
};

void insert_compound_member(hid_t compound_tid,
                            const char* field_name,
                            size_t offset,
                            hid_t member_tid) {
  if (H5Tinsert(compound_tid, field_name, offset, member_tid) < 0) {
    throw HDF5Error(std::format("H5Tinsert failed for field '{}'", field_name));
  }
}

[[nodiscard]] H5Handle make_agent_compound_type(bool native_mem) {
  H5Handle tid{H5Tcreate(H5T_COMPOUND, sizeof(LeanAgentRecord)), H5HandleKind::Datatype};
  if (!tid.valid()) {
    throw HDF5Error("cannot create LeanAgentRecord HDF5 compound type");
  }
  const hid_t u8 = native_mem ? H5T_NATIVE_UINT8 : H5T_STD_U8LE;
  const hid_t u16 = native_mem ? H5T_NATIVE_UINT16 : H5T_STD_U16LE;
  const hid_t u32 = native_mem ? H5T_NATIVE_UINT32 : H5T_STD_U32LE;
  const hid_t f32 = native_mem ? H5T_NATIVE_FLOAT : H5T_IEEE_F32LE;

  insert_compound_member(tid.id, "patch_id", offsetof(LeanAgentRecord, patch_id), u16);
  insert_compound_member(tid.id, "patch_type", offsetof(LeanAgentRecord, patch_type), u8);
  insert_compound_member(tid.id, "stratum_id", offsetof(LeanAgentRecord, stratum_id), u8);
  insert_compound_member(tid.id, "strain_id", offsetof(LeanAgentRecord, strain_id), u8);
  insert_compound_member(tid.id, "state_flags", offsetof(LeanAgentRecord, state_flags), u8);
  insert_compound_member(tid.id, "lineage_id", offsetof(LeanAgentRecord, lineage_id), u32);
  insert_compound_member(tid.id, "x_um", offsetof(LeanAgentRecord, x_um), f32);
  insert_compound_member(tid.id, "y_um", offsetof(LeanAgentRecord, y_um), f32);
  insert_compound_member(tid.id, "z_um", offsetof(LeanAgentRecord, z_um), f32);
  insert_compound_member(tid.id, "mu_realized_per_s",
                         offsetof(LeanAgentRecord, mu_realized_per_s), f32);
  insert_compound_member(tid.id, "mass_fg", offsetof(LeanAgentRecord, mass_fg), f32);
  return tid;
}

[[nodiscard]] H5Handle make_lattice_compound_type(bool native_mem) {
  H5Handle tid{H5Tcreate(H5T_COMPOUND, sizeof(LeanLatticePatchRecord)), H5HandleKind::Datatype};
  if (!tid.valid()) {
    throw HDF5Error("cannot create LeanLatticePatchRecord HDF5 compound type");
  }
  const hid_t u8 = native_mem ? H5T_NATIVE_UINT8 : H5T_STD_U8LE;
  const hid_t u16 = native_mem ? H5T_NATIVE_UINT16 : H5T_STD_U16LE;

  insert_compound_member(tid.id, "patch_id", offsetof(LeanLatticePatchRecord, patch_id), u16);
  insert_compound_member(tid.id, "ix", offsetof(LeanLatticePatchRecord, ix), u8);
  insert_compound_member(tid.id, "iy", offsetof(LeanLatticePatchRecord, iy), u8);
  insert_compound_member(tid.id, "patch_type", offsetof(LeanLatticePatchRecord, patch_type), u8);
  insert_compound_member(tid.id, "pad", offsetof(LeanLatticePatchRecord, pad), u8);
  insert_compound_member(tid.id, "n_inner_c", offsetof(LeanLatticePatchRecord, n_inner_c), u16);
  insert_compound_member(tid.id, "n_inner_s", offsetof(LeanLatticePatchRecord, n_inner_s), u16);
  insert_compound_member(tid.id, "n_inner_r", offsetof(LeanLatticePatchRecord, n_inner_r), u16);
  insert_compound_member(tid.id, "n_outer_c", offsetof(LeanLatticePatchRecord, n_outer_c), u16);
  insert_compound_member(tid.id, "n_outer_s", offsetof(LeanLatticePatchRecord, n_outer_s), u16);
  insert_compound_member(tid.id, "n_outer_r", offsetof(LeanLatticePatchRecord, n_outer_r), u16);
  return tid;
}

void write_str_attr(hid_t loc_id, const char* name, std::string_view value) {
  if (H5Aexists(loc_id, name) > 0 && H5Adelete(loc_id, name) < 0) {
    throw HDF5Error(std::format("cannot replace HDF5 attribute '{}'", name));
  }
  H5Handle atype{H5Tcopy(H5T_C_S1), H5HandleKind::Datatype};
  if (!atype.valid() ||
      H5Tset_size(atype.id, value.empty() ? 1 : value.size()) < 0 ||
      H5Tset_cset(atype.id, H5T_CSET_UTF8) < 0 ||
      H5Tset_strpad(atype.id, H5T_STR_NULLPAD) < 0) {
    throw HDF5Error(std::format("cannot configure string type for attr '{}'", name));
  }
  H5Handle space{H5Screate(H5S_SCALAR), H5HandleKind::Dataspace};
  H5Handle attr{H5Acreate2(loc_id, name, atype.id, space.id, H5P_DEFAULT, H5P_DEFAULT),
                H5HandleKind::Attribute};
  const char empty_byte = '\0';
  const void* ptr = value.empty() ? static_cast<const void*>(&empty_byte)
                                  : static_cast<const void*>(value.data());
  if (!space.valid() || !attr.valid() || H5Awrite(attr.id, atype.id, ptr) < 0) {
    throw HDF5Error(std::format("cannot write string attribute '{}'", name));
  }
}

template <typename T>
void write_scalar_attr(hid_t loc_id,
                       const char* name,
                       hid_t file_type,
                       hid_t mem_type,
                       T value) {
  if (H5Aexists(loc_id, name) > 0 && H5Adelete(loc_id, name) < 0) {
    throw HDF5Error(std::format("cannot replace HDF5 attribute '{}'", name));
  }
  H5Handle space{H5Screate(H5S_SCALAR), H5HandleKind::Dataspace};
  H5Handle attr{H5Acreate2(loc_id, name, file_type, space.id, H5P_DEFAULT, H5P_DEFAULT),
                H5HandleKind::Attribute};
  if (!space.valid() || !attr.valid() || H5Awrite(attr.id, mem_type, &value) < 0) {
    throw HDF5Error(std::format("cannot write scalar attribute '{}'", name));
  }
}

struct DatasetWriteDesc {
  const char* name = nullptr;
  hid_t file_type = -1;
  hid_t mem_type = -1;
  const void* data = nullptr;
  int compression_level = 6;
};

void write_nd_dataset(hid_t group_id,
                      const DatasetWriteDesc& desc,
                      const std::vector<hsize_t>& dims,
                      const std::vector<hsize_t>& chunks) {
  const auto rank = static_cast<int>(dims.size());
  bool non_empty = !dims.empty();
  for (const hsize_t d : dims) {
    if (d == 0) {
      non_empty = false;
    }
  }

  H5Handle space{H5Screate_simple(rank, dims.data(), nullptr), H5HandleKind::Dataspace};
  if (!space.valid()) {
    throw HDF5Error(std::format("cannot create dataspace for '{}'", desc.name));
  }

  H5Handle dcpl;
  hid_t dcpl_id = H5P_DEFAULT;
  if (non_empty && desc.compression_level > 0) {
    dcpl = H5Handle{H5Pcreate(H5P_DATASET_CREATE), H5HandleKind::PropertyList};
    if (!dcpl.valid() ||
        H5Pset_chunk(dcpl.id, rank, chunks.data()) < 0 ||
        H5Pset_shuffle(dcpl.id) < 0 ||
        H5Pset_deflate(dcpl.id, static_cast<unsigned>(desc.compression_level)) < 0) {
      throw HDF5Error(std::format("cannot configure gzip+shuffle for '{}'", desc.name));
    }
    dcpl_id = dcpl.id;
  }

  H5Handle dset{
      H5Dcreate2(group_id, desc.name, desc.file_type, space.id, H5P_DEFAULT,
                 dcpl_id, H5P_DEFAULT),
      H5HandleKind::Dataset};
  if (!dset.valid()) {
    throw HDF5Error(std::format("cannot create dataset '{}'", desc.name));
  }
  if (non_empty &&
      H5Dwrite(dset.id, desc.mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, desc.data) < 0) {
    throw HDF5Error(std::format("cannot write dataset '{}'", desc.name));
  }
}

struct SnapshotGeometryMeta {
  int64_t lattice_nx = 0;
  int64_t lattice_ny = 0;
  double patch_width_um = kDefaultPatchExtentUm;
  double patch_height_um = kDefaultPatchExtentUm;
  double inner_thickness_um = 100.0;
  double outer_thickness_um = 50.0;
  double total_depth_um = 150.0;
};

[[nodiscard]] SnapshotGeometryMeta infer_geometry_meta(
    const MucusSegment& seg,
    const std::vector<LeanLatticePatchRecord>& lattice) {
  SnapshotGeometryMeta meta;
  const SegmentEcologySummary eco = seg.ecology_summary();
  meta.inner_thickness_um = eco.inner_thickness_um;
  meta.outer_thickness_um = eco.outer_thickness_um;

  if (!lattice.empty()) {
    uint8_t max_ix = 0;
    uint8_t max_iy = 0;
    for (const LeanLatticePatchRecord& rec : lattice) {
      max_ix = std::max(max_ix, rec.ix);
      max_iy = std::max(max_iy, rec.iy);
    }
    meta.lattice_nx = static_cast<int64_t>(max_ix) + 1;
    meta.lattice_ny = static_cast<int64_t>(max_iy) + 1;
    if (meta.lattice_nx == 1 && meta.lattice_ny == 1 && lattice.size() > 1) {
      meta.lattice_nx = static_cast<int64_t>(lattice.size());
      meta.lattice_ny = 1;
    }
  }

  if (seg.live_slot_count() > 0) {
    if (const Simulation* sim = seg.live_slot_simulation(0); sim != nullptr) {
      const Vec3 sz = sim->domain().size();
      meta.patch_width_um = sz[0] * kUmPerMeter;
      meta.patch_height_um = sz[1] * kUmPerMeter;
      meta.total_depth_um = sz[2] * kUmPerMeter;
      return meta;
    }
  }
  if (eco.segment_area_mm2 > 0.0 && !seg.patches().empty()) {
    const double per_patch_mm2 =
        eco.segment_area_mm2 / static_cast<double>(seg.patches().size());
    const double side_um = std::sqrt(per_patch_mm2) * 1000.0;
    meta.patch_width_um = side_um;
    meta.patch_height_um = side_um;
  }
  meta.total_depth_um = meta.inner_thickness_um + meta.outer_thickness_um;
  return meta;
}

[[nodiscard]] H5Handle open_or_create_snapshot_file(const std::string& h5_path,
                                                    bool append) {
  const bool open_existing = append && std::filesystem::exists(h5_path);
  hid_t raw_fid = -1;
  if (open_existing) {
    raw_fid = H5Fopen(h5_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  } else {
    raw_fid = H5Fcreate(h5_path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  }
  H5Handle fid{raw_fid, H5HandleKind::File};
  if (!fid.valid()) {
    throw HDF5Error("cannot open lean microscopy snapshot file: " + h5_path);
  }
  return fid;
}

[[nodiscard]] H5Handle require_step_group(hid_t fid, const std::string& step_key) {
  H5Handle snaps{
      (H5Lexists(fid, "/snapshots", H5P_DEFAULT) > 0)
          ? H5Gopen2(fid, "/snapshots", H5P_DEFAULT)
          : H5Gcreate2(fid, "/snapshots", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
      H5HandleKind::Group};
  if (!snaps.valid()) {
    throw HDF5Error("cannot open or create /snapshots group");
  }
  if (H5Lexists(snaps.id, step_key.c_str(), H5P_DEFAULT) > 0 &&
      H5Ldelete(snaps.id, step_key.c_str(), H5P_DEFAULT) < 0) {
    throw HDF5Error("cannot replace existing snapshot group: " + step_key);
  }
  H5Handle step_grp{
      H5Gcreate2(snaps.id, step_key.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
      H5HandleKind::Group};
  if (!step_grp.valid()) {
    throw HDF5Error("cannot create snapshot step group: " + step_key);
  }
  return step_grp;
}

[[nodiscard]] bool parse_snapshot_step_index(std::string_view name,
                                             uint64_t& out_step) {
  constexpr std::string_view kPrefix = "step_";
  if (!name.starts_with(kPrefix) || name.size() <= kPrefix.size()) {
    return false;
  }
  const std::string_view digits = name.substr(kPrefix.size());
  uint64_t parsed = 0;
  const char* begin = digits.data();
  const char* end = begin + digits.size();
  const auto [ptr, ec] = std::from_chars(begin, end, parsed);
  if (ec != std::errc{} || ptr != end) {
    return false;
  }
  out_step = parsed;
  return true;
}

[[nodiscard]] std::vector<std::string> collect_superseded_step_groups(
    hid_t snaps_id, uint64_t max_step_idx) {
  H5G_info_t ginfo{};
  if (H5Gget_info(snaps_id, &ginfo) < 0) {
    throw HDF5Error("cannot inspect /snapshots group metadata");
  }
  std::vector<std::string> to_delete;
  for (hsize_t i = 0; i < ginfo.nlinks; ++i) {
    const ssize_t len = H5Lget_name_by_idx(
        snaps_id, ".", H5_INDEX_NAME, H5_ITER_NATIVE, i, nullptr, 0,
        H5P_DEFAULT);
    if (len <= 0) {
      continue;
    }
    std::vector buf(static_cast<size_t>(len) + 1, '\0');
    if (H5Lget_name_by_idx(snaps_id, ".", H5_INDEX_NAME, H5_ITER_NATIVE, i,
                           buf.data(), buf.size(), H5P_DEFAULT) < 0) {
      throw HDF5Error("cannot read link name in /snapshots group");
    }
    const std::string name(buf.data(), static_cast<size_t>(len));
    uint64_t step_idx = 0;
    if (parse_snapshot_step_index(name, step_idx) && step_idx > max_step_idx) {
      to_delete.push_back(name);
    }
  }
  return to_delete;
}

void write_step_attributes(hid_t step_grp,
                           uint64_t step_idx,
                           Real time_s,
                           size_t n_live,
                           const SnapshotGeometryMeta& meta,
                           const LeanSnapshotOptions& options) {
  write_str_attr(step_grp, "schema_version", kLeanSnapshotSchemaVersion);
  write_scalar_attr<uint64_t>(step_grp, "step_idx", H5T_STD_U64LE,
                              H5T_NATIVE_UINT64, step_idx);
  write_scalar_attr<double>(step_grp, "time_s", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE, time_s);
  write_scalar_attr<int64_t>(step_grp, "n_live_patches", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, static_cast<int64_t>(n_live));
  write_scalar_attr<int64_t>(step_grp, "n_z_bins", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, static_cast<int64_t>(options.n_z_bins));
  write_scalar_attr<int64_t>(step_grp, "lattice_nx", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, meta.lattice_nx);
  write_scalar_attr<int64_t>(step_grp, "lattice_ny", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, meta.lattice_ny);
  write_scalar_attr<int64_t>(step_grp, "grid_nx", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, meta.lattice_nx);
  write_scalar_attr<int64_t>(step_grp, "grid_ny", H5T_STD_I64LE,
                             H5T_NATIVE_INT64, meta.lattice_ny);
  write_scalar_attr<double>(step_grp, "patch_spacing_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE,
                            options.patch_spacing_um);
  write_scalar_attr<double>(step_grp, "z_barrier_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE,
                            options.z_barrier_um);
  write_scalar_attr<double>(step_grp, "patch_width_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE, meta.patch_width_um);
  write_scalar_attr<double>(step_grp, "patch_height_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE, meta.patch_height_um);
  write_scalar_attr<double>(step_grp, "inner_thickness_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE, meta.inner_thickness_um);
  write_scalar_attr<double>(step_grp, "outer_thickness_um", H5T_IEEE_F64LE,
                            H5T_NATIVE_DOUBLE, meta.outer_thickness_um);
}

#endif  // GUTIBM_HDF5

}  // namespace

std::vector<LeanAgentRecord> collect_lean_agent_records(const MucusSegment& seg,
                                                        Real z_barrier_um) {
  std::vector<LeanAgentRecord> out;
  const size_t n_live = seg.live_slot_count();
  for (size_t slot_idx = 0; slot_idx < n_live; ++slot_idx) {
    const Simulation* sim = seg.live_slot_simulation(slot_idx);
    if (sim == nullptr) {
      continue;
    }
    const Int raw_patch_id = seg.live_slot_patch_id(slot_idx);
    const auto clamped_id = static_cast<uint16_t>(
        std::clamp<Int>(raw_patch_id, 0,
                        static_cast<Int>(std::numeric_limits<uint16_t>::max())));
    const uint8_t patch_type = resolve_patch_type_code(seg, raw_patch_id);
    const AgentPool& agents = sim->agents();
    out.reserve(out.size() + static_cast<size_t>(agents.size()));
    for (const Agent& agent : agents) {
      if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) {
        continue;
      }
      out.push_back(make_agent_record(agent, clamped_id, patch_type, z_barrier_um));
    }
  }
  return out;
}

std::vector<float> collect_radial_z_profiles(const MucusSegment& seg,
                                             int n_z_bins) {
  if (n_z_bins <= 0) {
    throw ConfigError("collect_radial_z_profiles requires n_z_bins > 0");
  }
  const size_t n_live = seg.live_slot_count();
  const size_t stride =
      static_cast<size_t>(n_z_bins) * static_cast<size_t>(kRadialZProfileChannels);
  std::vector out(n_live * stride, 0.0F);
  for (size_t slot_idx = 0; slot_idx < n_live; ++slot_idx) {
    const Simulation* sim = seg.live_slot_simulation(slot_idx);
    if (sim == nullptr) {
      continue;
    }
    fill_slot_z_profile(*sim, n_z_bins, out.data() + slot_idx * stride);
  }
  return out;
}

std::vector<LeanLatticePatchRecord> collect_lean_lattice_records(
    const MucusSegment& seg) {
  const std::vector<LatticePatchSnapshot> snaps = seg.lattice_patch_snapshots();
  std::vector<LeanLatticePatchRecord> out;
  out.reserve(snaps.size());
  for (const LatticePatchSnapshot& s : snaps) {
    LeanLatticePatchRecord rec;
    rec.patch_id = s.patch_id;
    rec.ix = s.ix;
    rec.iy = s.iy;
    rec.patch_type = s.patch_type;
    rec.pad = 0;
    rec.n_inner_c = s.n_inner_c;
    rec.n_inner_s = s.n_inner_s;
    rec.n_inner_r = s.n_inner_r;
    rec.n_outer_c = s.n_outer_c;
    rec.n_outer_s = s.n_outer_s;
    rec.n_outer_r = s.n_outer_r;
    out.push_back(rec);
  }
  return out;
}

void write_lean_microscopy_snapshot(const std::string& h5_path,
                                    const MucusSegment& seg,
                                    uint64_t step_idx,
                                    Real time_s,
                                    bool append) {
  LeanSnapshotOptions defaults;
  write_lean_microscopy_snapshot(h5_path, seg, step_idx, time_s, append, defaults);
}

void write_lean_microscopy_snapshot([[maybe_unused]] const std::string& h5_path,
                                    [[maybe_unused]] const MucusSegment& seg,
                                    [[maybe_unused]] uint64_t step_idx,
                                    [[maybe_unused]] Real time_s,
                                    [[maybe_unused]] bool append,
                                    [[maybe_unused]] const LeanSnapshotOptions& options) {
#ifndef GUTIBM_HDF5
  throw ConfigError("Lean microscopy HDF5 snapshots require GUTIBM_HDF5=ON");
#else
  if (options.n_z_bins <= 0) {
    throw ConfigError("LeanSnapshotOptions.n_z_bins must be > 0");
  }
  validate_output_file_path(h5_path);

  const std::vector<LeanAgentRecord> agents =
      collect_lean_agent_records(seg, options.z_barrier_um);
  const std::vector<float> z_profiles =
      collect_radial_z_profiles(seg, options.n_z_bins);
  const std::vector<LeanLatticePatchRecord> lattice =
      collect_lean_lattice_records(seg);
  const SnapshotGeometryMeta meta = infer_geometry_meta(seg, lattice);

  std::vector z_bins_um(static_cast<size_t>(options.n_z_bins), 0.0F);
  const double dz_um = meta.total_depth_um / static_cast<double>(options.n_z_bins);
  for (int b = 0; b < options.n_z_bins; ++b) {
    z_bins_um[static_cast<size_t>(b)] =
        static_cast<float>((static_cast<double>(b) + 0.5) * dz_um);
  }

  H5Handle fid = open_or_create_snapshot_file(h5_path, append);
  write_str_attr(fid.id, "schema_version", kLeanSnapshotSchemaVersion);

  const std::string step_key = std::format("step_{:06}", step_idx);
  H5Handle step_grp = require_step_group(fid.id, step_key);
  write_step_attributes(step_grp.id, step_idx, time_s, seg.live_slot_count(),
                        meta, options);

  const H5Handle agent_file_tid = make_agent_compound_type(false);
  const H5Handle agent_mem_tid = make_agent_compound_type(true);
  const auto n_agents = static_cast<hsize_t>(agents.size());
  write_nd_dataset(
      step_grp.id,
      DatasetWriteDesc{"agents", agent_file_tid.id, agent_mem_tid.id,
                       agents.data(), options.compression_level},
      {n_agents},
      {std::min<hsize_t>(std::max<hsize_t>(1, n_agents), 4096)});

  const auto n_live = static_cast<hsize_t>(seg.live_slot_count());
  const auto n_bins = static_cast<hsize_t>(options.n_z_bins);
  const auto n_ch = static_cast<hsize_t>(kRadialZProfileChannels);
  write_nd_dataset(
      step_grp.id,
      DatasetWriteDesc{"z_profiles", H5T_IEEE_F32LE, H5T_NATIVE_FLOAT,
                       z_profiles.data(), options.compression_level},
      {n_live, n_bins, n_ch},
      {std::max<hsize_t>(1, n_live), n_bins, n_ch});

  write_nd_dataset(
      step_grp.id,
      DatasetWriteDesc{"z_bins_um", H5T_IEEE_F32LE, H5T_NATIVE_FLOAT,
                       z_bins_um.data(), options.compression_level},
      {n_bins},
      {n_bins});

  const H5Handle lattice_file_tid = make_lattice_compound_type(false);
  const H5Handle lattice_mem_tid = make_lattice_compound_type(true);
  const auto n_lattice = static_cast<hsize_t>(lattice.size());
  write_nd_dataset(
      step_grp.id,
      DatasetWriteDesc{"lattice_summary", lattice_file_tid.id, lattice_mem_tid.id,
                       lattice.data(), options.compression_level},
      {n_lattice},
      {std::min<hsize_t>(std::max<hsize_t>(1, n_lattice), 1024)});
#endif  // GUTIBM_HDF5
}

void prune_lean_microscopy_snapshots_after(
    [[maybe_unused]] const std::string& h5_path,
    [[maybe_unused]] uint64_t max_step_idx) {
#ifndef GUTIBM_HDF5
  throw ConfigError("Lean microscopy HDF5 snapshots require GUTIBM_HDF5=ON");
#else
  validate_output_file_path(h5_path);
  if (!std::filesystem::exists(h5_path)) {
    return;
  }
  H5Handle fid{H5Fopen(h5_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT),
               H5HandleKind::File};
  if (!fid.valid()) {
    throw HDF5Error("cannot open lean microscopy snapshot file for pruning: " +
                    h5_path);
  }
  if (H5Lexists(fid.id, "/snapshots", H5P_DEFAULT) <= 0) {
    return;
  }
  H5Handle snaps{H5Gopen2(fid.id, "/snapshots", H5P_DEFAULT),
                 H5HandleKind::Group};
  if (!snaps.valid()) {
    throw HDF5Error("cannot open /snapshots group for pruning");
  }
  const std::vector<std::string> to_delete =
      collect_superseded_step_groups(snaps.id, max_step_idx);
  for (const std::string& name : to_delete) {
    if (H5Ldelete(snaps.id, name.c_str(), H5P_DEFAULT) < 0) {
      throw HDF5Error("cannot prune superseded snapshot group: " + name);
    }
  }
#endif  // GUTIBM_HDF5
}

}  // namespace gutibm
