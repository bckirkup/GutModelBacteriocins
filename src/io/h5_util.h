/* -----------------------------------------------------------------------
   GutIBM – shared scalar/vector HDF5 checkpoint helpers

   Small read/write utilities shared by the Layer-2 segment checkpoint
   (src/layer2/segment_io.cpp) and the Layer-3 chain checkpoint
   (src/layer3/chain_io.cpp). Header-only so both layers persist the
   same layouts without duplicated boilerplate. Only compiled under
   GUTIBM_HDF5.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_H5_UTIL_H
#define GUTIBM_H5_UTIL_H

#include "error.h"
#include "random.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}

#include <algorithm>
#include <array>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm::h5 {

constexpr hsize_t kRngStrLen = 16384;

inline std::string rng_to_string(const RNG& rng) {
  std::ostringstream oss;
  oss << rng.engine();
  return oss.str();
}

inline void rng_from_string(const char* buf, RNG& rng) {
  std::istringstream iss{std::string(buf)};
  iss >> rng.engine();
}

struct GroupGuard {
  hid_t g;
  explicit GroupGuard(hid_t handle) : g(handle) {}
  GroupGuard(const GroupGuard&) = delete;
  GroupGuard& operator=(const GroupGuard&) = delete;
  GroupGuard(GroupGuard&& other) noexcept : g(other.g) { other.g = -1; }
  GroupGuard& operator=(GroupGuard&& other) noexcept {
    if (this != &other) {
      if (g >= 0) H5Gclose(g);
      g = other.g;
      other.g = -1;
    }
    return *this;
  }
  ~GroupGuard() {
    if (g >= 0) H5Gclose(g);
  }
};

struct FileGuard {
  hid_t f;
  explicit FileGuard(hid_t handle) : f(handle) {}
  FileGuard(const FileGuard&) = delete;
  FileGuard& operator=(const FileGuard&) = delete;
  FileGuard(FileGuard&& other) noexcept : f(other.f) { other.f = -1; }
  FileGuard& operator=(FileGuard&& other) noexcept {
    if (this != &other) {
      if (f >= 0) H5Fclose(f);
      f = other.f;
      other.f = -1;
    }
    return *this;
  }
  ~FileGuard() {
    if (f >= 0) H5Fclose(f);
  }
};

// Creates `name` plus any missing parent groups so a driver can nest
// state under paths like /regions/<i>/segment without pre-building
// the tree.
inline void make_group(hid_t fid, const std::string& name) {
  std::string cur;
  std::istringstream parts(name);
  std::string part;
  while (std::getline(parts, part, '/')) {
    if (part.empty()) continue;
    cur += "/" + part;
    if (H5Lexists(fid, cur.c_str(), H5P_DEFAULT) > 0) continue;
    GroupGuard g{H5Gcreate2(fid, cur.c_str(), H5P_DEFAULT, H5P_DEFAULT,
                            H5P_DEFAULT)};
    if (g.g < 0) {
      throw HDF5Error("checkpoint cannot create group: " + cur);
    }
  }
}

inline void write_scalar_i64(hid_t fid, const char* name, int64_t v) {
  hid_t space = H5Screate(H5S_SCALAR);
  hid_t ds = H5Dcreate2(fid, name, H5T_NATIVE_INT64, space, H5P_DEFAULT,
                        H5P_DEFAULT, H5P_DEFAULT);
  if (ds < 0 || H5Dwrite(ds, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL,
                         H5P_DEFAULT, &v) < 0) {
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  H5Dclose(ds);
  H5Sclose(space);
}

inline void write_scalar_f64(hid_t fid, const char* name, double v) {
  hid_t space = H5Screate(H5S_SCALAR);
  hid_t ds = H5Dcreate2(fid, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT,
                        H5P_DEFAULT, H5P_DEFAULT);
  if (ds < 0 || H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                         H5P_DEFAULT, &v) < 0) {
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  H5Dclose(ds);
  H5Sclose(space);
}

inline void write_scalar_str(hid_t fid, const char* name, std::string_view v) {
  hid_t type = H5Tcopy(H5T_C_S1);
  const size_t sz = std::max<size_t>(1, v.size());
  H5Tset_size(type, sz);
  H5Tset_strpad(type, H5T_STR_NULLPAD);
  hid_t space = H5Screate(H5S_SCALAR);
  hid_t ds = H5Dcreate2(fid, name, type, space, H5P_DEFAULT, H5P_DEFAULT,
                        H5P_DEFAULT);
  if (ds < 0) {
    H5Sclose(space);
    H5Tclose(type);
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  std::string buf(sz, '\0');
  if (!v.empty()) {
    std::copy_n(v.data(), v.size(), buf.data());
  }
  if (H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) < 0) {
    H5Dclose(ds);
    H5Sclose(space);
    H5Tclose(type);
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  H5Dclose(ds);
  H5Sclose(space);
  H5Tclose(type);
}

template <typename T>
void write_vec(hid_t fid, const char* name, hid_t type,
               const std::vector<T>& v) {
  std::array<hsize_t, 1> dims{v.empty() ? 0 : v.size()};
  hid_t space = H5Screate_simple(1, dims.data(), nullptr);
  hid_t ds = H5Dcreate2(fid, name, type, space, H5P_DEFAULT, H5P_DEFAULT,
                        H5P_DEFAULT);
  if (ds < 0) {
    H5Sclose(space);
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  if (!v.empty() &&
      H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data()) < 0) {
    H5Dclose(ds);
    H5Sclose(space);
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  H5Dclose(ds);
  H5Sclose(space);
}

inline void write_str_vec(hid_t fid, const char* name,
                          const std::vector<std::string>& v) {
  std::array<hsize_t, 1> dims{v.empty() ? 0 : v.size()};
  hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, kRngStrLen);
  hid_t space = H5Screate_simple(1, dims.data(), nullptr);
  hid_t ds = H5Dcreate2(fid, name, type, space, H5P_DEFAULT, H5P_DEFAULT,
                        H5P_DEFAULT);
  if (ds < 0) {
    H5Sclose(space);
    H5Tclose(type);
    throw HDF5Error(std::string("checkpoint write failed: ") + name);
  }
  if (!v.empty()) {
    std::vector flat(v.size() * kRngStrLen, '\0');
    for (size_t i = 0; i < v.size(); ++i) {
      std::copy_n(v[i].data(),
                  std::min(v[i].size(), static_cast<size_t>(kRngStrLen)),
                  flat.data() + i * kRngStrLen);
    }
    H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, flat.data());
  }
  H5Dclose(ds);
  H5Sclose(space);
  H5Tclose(type);
}

inline int64_t read_scalar_i64(hid_t fid, const char* name) {
  hid_t ds = H5Dopen2(fid, name, H5P_DEFAULT);
  if (ds < 0) {
    throw HDF5Error(std::string("checkpoint missing dataset: ") + name);
  }
  int64_t v = 0;
  H5Dread(ds, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v);
  H5Dclose(ds);
  return v;
}

// Optional dataset: absent in checkpoints written before the field
// existed (the field then takes `fallback`).
inline int64_t read_scalar_i64_opt(hid_t fid, const std::string& name,
                                 int64_t fallback) {
  if (H5Lexists(fid, name.c_str(), H5P_DEFAULT) <= 0) {
    return fallback;
  }
  return read_scalar_i64(fid, name.c_str());
}

inline double read_scalar_f64(hid_t fid, const char* name) {
  hid_t ds = H5Dopen2(fid, name, H5P_DEFAULT);
  if (ds < 0) {
    throw HDF5Error(std::string("checkpoint missing dataset: ") + name);
  }
  double v = 0;
  H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v);
  H5Dclose(ds);
  return v;
}

inline double read_scalar_f64_opt(hid_t fid, const std::string& name,
                                  double fallback) {
  if (H5Lexists(fid, name.c_str(), H5P_DEFAULT) <= 0) {
    return fallback;
  }
  return read_scalar_f64(fid, name.c_str());
}

inline std::string read_scalar_str(hid_t fid, const char* name) {
  hid_t ds = H5Dopen2(fid, name, H5P_DEFAULT);
  if (ds < 0) {
    throw HDF5Error(std::string("checkpoint missing dataset: ") + name);
  }
  hid_t ftype = H5Dget_type(ds);
  if (ftype < 0) {
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint cannot inspect string type: ") +
                    name);
  }
  std::string out;
  if (H5Tis_variable_str(ftype) > 0) {
    char* raw = nullptr;
    hid_t mtype = H5Tcopy(H5T_C_S1);
    H5Tset_size(mtype, H5T_VARIABLE);
    if (H5Dread(ds, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, &raw) < 0) {
      H5Tclose(mtype);
      H5Tclose(ftype);
      H5Dclose(ds);
      throw HDF5Error(std::string("checkpoint failed reading string: ") + name);
    }
    if (raw != nullptr) {
      out = raw;
      H5free_memory(raw);
    }
    H5Tclose(mtype);
  } else {
    const size_t sz = H5Tget_size(ftype);
    std::string buf(sz, '\0');
    hid_t mtype = H5Tcopy(H5T_C_S1);
    H5Tset_size(mtype, sz);
    if (sz > 0 &&
        H5Dread(ds, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) < 0) {
      H5Tclose(mtype);
      H5Tclose(ftype);
      H5Dclose(ds);
      throw HDF5Error(std::string("checkpoint failed reading string: ") + name);
    }
    const auto nul = buf.find('\0');
    out = (nul == std::string::npos) ? buf : buf.substr(0, nul);
    H5Tclose(mtype);
  }
  H5Tclose(ftype);
  H5Dclose(ds);
  return out;
}

inline std::string read_scalar_str_opt(hid_t fid, const std::string& name,
                                       const std::string& fallback) {
  if (H5Lexists(fid, name.c_str(), H5P_DEFAULT) <= 0) {
    return fallback;
  }
  return read_scalar_str(fid, name.c_str());
}

template <typename T>
std::vector<T> read_vec_1d_checked(hid_t fid, const char* name, hid_t type,
                                   size_t max_elems) {
  hid_t ds = H5Dopen2(fid, name, H5P_DEFAULT);
  if (ds < 0) {
    throw HDF5Error(std::string("checkpoint missing dataset: ") + name);
  }
  hid_t space = H5Dget_space(ds);
  if (space < 0) {
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint cannot read dataspace: ") + name);
  }
  if (const int ndims = H5Sget_simple_extent_ndims(space); ndims != 1) {
    H5Sclose(space);
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint expected 1D dataset: ") + name);
  }
  std::array<hsize_t, 1> dims{0};
  if (H5Sget_simple_extent_dims(space, dims.data(), nullptr) != 1) {
    H5Sclose(space);
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint cannot read 1D extent: ") + name);
  }
  if (dims[0] > static_cast<hsize_t>(max_elems)) {
    H5Sclose(space);
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint dataset exceeds max elements: ") +
                    name);
  }
  std::vector v(static_cast<size_t>(dims[0]), T{});
  if (dims[0] > 0 &&
      H5Dread(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data()) < 0) {
    H5Sclose(space);
    H5Dclose(ds);
    throw HDF5Error(std::string("checkpoint failed reading dataset: ") + name);
  }
  H5Sclose(space);
  H5Dclose(ds);
  return v;
}

template <typename T>
std::vector<T> read_vec(hid_t fid, const char* name, hid_t type) {
  return read_vec_1d_checked<T>(fid, name, type,
                                static_cast<size_t>(1ULL << 29));
}

inline std::vector<std::string> read_str_vec(hid_t fid,
                                             const char* name) {
  hid_t ds = H5Dopen2(fid, name, H5P_DEFAULT);
  if (ds < 0) {
    throw HDF5Error(std::string("checkpoint missing dataset: ") + name);
  }
  hid_t space = H5Dget_space(ds);
  if (H5Sget_simple_extent_ndims(space) != 1) {
    H5Sclose(space);
    H5Dclose(ds);
    throw HDF5Error(std::string("expected 1D string dataset: ") + name);
  }
  std::array<hsize_t, 1> dims{0};
  H5Sget_simple_extent_dims(space, dims.data(), nullptr);
  hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, kRngStrLen);
  std::vector<std::string> out(dims[0]);
  if (dims[0] > 0) {
    std::vector flat(dims[0] * kRngStrLen, '\0');
    if (H5Dread(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, flat.data()) < 0) {
      H5Tclose(type);
      H5Sclose(space);
      H5Dclose(ds);
      throw HDF5Error(std::string("failed to read string dataset: ") + name);
    }
    for (size_t i = 0; i < dims[0]; ++i) {
      const std::string_view sv(flat.data() + i * kRngStrLen, kRngStrLen);
      const auto nul = sv.find('\0');
      out[i] = std::string(sv.substr(0, nul));
    }
  }
  H5Tclose(type);
  H5Sclose(space);
  H5Dclose(ds);
  return out;
}

}  // namespace gutibm::h5
#endif  // GUTIBM_HDF5

#endif  // GUTIBM_H5_UTIL_H
