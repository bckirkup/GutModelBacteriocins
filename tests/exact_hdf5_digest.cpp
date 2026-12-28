// Test-only canonical HDF5 digest utility for exact-state regression.
// It hashes raw serialized bytes after deterministic per-agent ordering.

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "error.h"
#include "path_utils.h"

namespace {

constexpr std::string_view kNegativeOxygenDataset =
    "negative_o2_excursions_cumulative";

struct Options {
  bool exclude_summary_groups = false;
  std::vector<std::string> excluded_basenames;
  std::string input_path;
};

void append_u64(std::vector<uint8_t>& out, uint64_t value) {
  for (int shift = 0; shift < 64; shift += 8) {
    out.push_back(static_cast<uint8_t>(value >> static_cast<uint32_t>(shift)));
  }
}

struct Sha256 {
  std::array<uint32_t, 8> state = {
      0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU,
      0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U};
  std::array<uint8_t, 64> block{};
  size_t block_len = 0;
  uint64_t bit_len = 0;

  static uint32_t rotr(uint32_t value, uint32_t bits) {
    return (value >> bits) | (value << (32U - bits));
  }

  void transform() {
    static constexpr std::array<uint32_t, 64> round_constants = {
        0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
        0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
        0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
        0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
        0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
        0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
        0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
        0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
        0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
        0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
        0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
        0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
        0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
        0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
        0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
        0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U};

    std::array<uint32_t, 64> words{};
    for (size_t i = 0; i < 16; ++i) {
      words[i] = (static_cast<uint32_t>(block[i * 4U]) << 24U)
          | (static_cast<uint32_t>(block[i * 4U + 1U]) << 16U)
          | (static_cast<uint32_t>(block[i * 4U + 2U]) << 8U)
          | static_cast<uint32_t>(block[i * 4U + 3U]);
    }
    for (size_t i = 16; i < 64; ++i) {
      const uint32_t s0 = rotr(words[i - 15U], 7U) ^ rotr(words[i - 15U], 18U)
          ^ (words[i - 15U] >> 3U);
      const uint32_t s1 = rotr(words[i - 2U], 17U) ^ rotr(words[i - 2U], 19U)
          ^ (words[i - 2U] >> 10U);
      words[i] = words[i - 16U] + s0 + words[i - 7U] + s1;
    }

    uint32_t a = state[0];
    uint32_t b = state[1];
    uint32_t c = state[2];
    uint32_t d = state[3];
    uint32_t e = state[4];
    uint32_t f = state[5];
    uint32_t g = state[6];
    uint32_t hh = state[7];

    for (size_t i = 0; i < 64; ++i) {
      const uint32_t s1 = rotr(e, 6U) ^ rotr(e, 11U) ^ rotr(e, 25U);
      const uint32_t choose = (e & f) ^ ((~e) & g);
      const uint32_t temp1 = hh + s1 + choose + round_constants[i] + words[i];
      const uint32_t s0 = rotr(a, 2U) ^ rotr(a, 13U) ^ rotr(a, 22U);
      const uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
      const uint32_t temp2 = s0 + majority;
      hh = g;
      g = f;
      f = e;
      e = d + temp1;
      d = c;
      c = b;
      b = a;
      a = temp1 + temp2;
    }

    state[0] += a;
    state[1] += b;
    state[2] += c;
    state[3] += d;
    state[4] += e;
    state[5] += f;
    state[6] += g;
    state[7] += hh;
  }

  void update(const uint8_t* data, size_t len) {
    for (size_t i = 0; i < len; ++i) {
      block[block_len++] = data[i];
      if (block_len != block.size()) continue;
      transform();
      bit_len += 512U;
      block_len = 0;
    }
  }

  void update(std::string_view text) {
    update(reinterpret_cast<const uint8_t*>(text.data()), text.size());
  }

  void update(const std::vector<uint8_t>& bytes) {
    if (!bytes.empty()) update(bytes.data(), bytes.size());
  }

  [[nodiscard]] std::string finish() {
    bit_len += static_cast<uint64_t>(block_len) * 8U;
    block[block_len++] = 0x80U;
    if (block_len > 56U) {
      while (block_len < 64U) block[block_len++] = 0U;
      transform();
      block_len = 0;
    }
    while (block_len < 56U) block[block_len++] = 0U;
    for (size_t i = 0; i < 8U; ++i) {
      block[63U - i] = static_cast<uint8_t>(bit_len >> (i * 8U));
    }
    transform();

    static constexpr char hex[] = "0123456789abcdef";
    std::string out;
    out.reserve(64U);
    for (uint32_t word : state) {
      for (int shift = 28; shift >= 0; shift -= 4) {
        out.push_back(hex[(word >> static_cast<uint32_t>(shift)) & 0x0fU]);
      }
    }
    return out;
  }
};

struct Handle {
  hid_t id = -1;
  herr_t (*closer)(hid_t) = nullptr;

  Handle(hid_t handle, herr_t (*close_fn)(hid_t))
      : id(handle), closer(close_fn) {
    if (id < 0) throw gutibm::HDF5Error("failed to open HDF5 object");
  }
  Handle(const Handle&) = delete;
  Handle& operator=(const Handle&) = delete;
  ~Handle() {
    if (id >= 0 && closer != nullptr) closer(id);
  }
};

void hash_frame(Sha256& hasher, std::string_view label,
                const std::vector<uint8_t>& bytes) {
  hasher.update(label);
  hasher.update("|");
  hasher.update(std::to_string(bytes.size()));
  hasher.update("|");
  hasher.update(bytes);
}

struct RawArray {
  std::vector<hsize_t> dims;
  H5T_class_t type_class = H5T_NO_CLASS;
  size_t type_size = 0;
  bool variable_string = false;
  std::vector<uint8_t> bytes;
};

[[nodiscard]] hsize_t element_count(const std::vector<hsize_t>& dims) {
  if (dims.empty()) return 1;
  return std::accumulate(dims.begin(), dims.end(), static_cast<hsize_t>(1),
                         [](hsize_t acc, hsize_t dim) { return acc * dim; });
}

void read_shape(hid_t space, RawArray& out) {
  const int ndims = H5Sget_simple_extent_ndims(space);
  if (ndims < 0) throw gutibm::HDF5Error("failed to read HDF5 rank");
  if (ndims == 0) return;
  out.dims.resize(static_cast<size_t>(ndims));
  if (H5Sget_simple_extent_dims(space, out.dims.data(), nullptr) < 0) {
    throw gutibm::HDF5Error("failed to read HDF5 dimensions");
  }
}

void read_variable_strings(hid_t object, hid_t type, hid_t space,
                           hsize_t total, RawArray& out) {
  std::vector<char*> raw(static_cast<size_t>(total), nullptr);
  const herr_t status = object >= 0
      ? H5Dread(object, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, raw.data())
      : static_cast<herr_t>(-1);
  if (status < 0) throw gutibm::HDF5Error("failed to read variable strings");
  for (const char* text : raw) {
    // HDF5 variable-length strings are documented null-terminated by the
    // library; string_view measures them without a raw strlen call.
    const size_t len = text == nullptr ? 0U : std::string_view(text).size();
    append_u64(out.bytes, len);
    if (len == 0) continue;
    const auto* begin = reinterpret_cast<const uint8_t*>(text);
    out.bytes.insert(out.bytes.end(), begin, begin + len);
  }
  if (!raw.empty()) H5Dvlen_reclaim(type, space, H5P_DEFAULT, raw.data());
}

[[nodiscard]] RawArray read_raw_dataset(hid_t dataset) {
  Handle type(H5Dget_type(dataset), H5Tclose);
  Handle space(H5Dget_space(dataset), H5Sclose);
  RawArray out;
  out.type_class = H5Tget_class(type.id);
  out.variable_string = H5Tis_variable_str(type.id) > 0;
  read_shape(space.id, out);
  const hsize_t total = element_count(out.dims);

  if (out.variable_string) {
    read_variable_strings(dataset, type.id, space.id, total, out);
    return out;
  }

  out.type_size = H5Tget_size(type.id);
  if (out.type_size == 0) throw gutibm::HDF5Error("zero-size HDF5 datatype");
  if (total > static_cast<hsize_t>(std::numeric_limits<size_t>::max() / out.type_size)) {
    throw gutibm::HDF5Error("dataset byte count overflows size_t");
  }
  out.bytes.resize(static_cast<size_t>(total) * out.type_size);
  if (!out.bytes.empty()
      && H5Dread(dataset, type.id, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                 out.bytes.data()) < 0) {
    throw gutibm::HDF5Error("failed to read dataset bytes");
  }
  return out;
}

[[nodiscard]] RawArray read_raw_attribute(hid_t attribute) {
  Handle type(H5Aget_type(attribute), H5Tclose);
  Handle space(H5Aget_space(attribute), H5Sclose);
  RawArray out;
  out.type_class = H5Tget_class(type.id);
  out.variable_string = H5Tis_variable_str(type.id) > 0;
  read_shape(space.id, out);
  const hsize_t total = element_count(out.dims);

  if (out.variable_string) {
    std::vector<char*> raw(static_cast<size_t>(total), nullptr);
    if (!raw.empty() && H5Aread(attribute, type.id, raw.data()) < 0) {
      throw gutibm::HDF5Error("failed to read variable string attribute");
    }
    for (const char* text : raw) {
      const size_t len = text == nullptr ? 0U : std::string_view(text).size();
      append_u64(out.bytes, len);
      if (len == 0) continue;
      const auto* begin = reinterpret_cast<const uint8_t*>(text);
      out.bytes.insert(out.bytes.end(), begin, begin + len);
    }
    if (!raw.empty()) H5Dvlen_reclaim(type.id, space.id, H5P_DEFAULT, raw.data());
    return out;
  }

  out.type_size = H5Tget_size(type.id);
  out.bytes.resize(static_cast<size_t>(total) * out.type_size);
  if (!out.bytes.empty() && H5Aread(attribute, type.id, out.bytes.data()) < 0) {
    throw gutibm::HDF5Error("failed to read HDF5 attribute");
  }
  return out;
}

[[nodiscard]] std::vector<std::string> child_names(hid_t group) {
  H5G_info_t info{};
  if (H5Gget_info(group, &info) < 0) {
    throw gutibm::HDF5Error("failed to inspect HDF5 group");
  }
  std::vector<std::string> names;
  names.reserve(info.nlinks);
  for (hsize_t i = 0; i < info.nlinks; ++i) {
    const ssize_t len = H5Lget_name_by_idx(
        group, ".", H5_INDEX_NAME, H5_ITER_INC, i, nullptr, 0, H5P_DEFAULT);
    if (len < 0) throw gutibm::HDF5Error("failed to inspect HDF5 link name");
    std::string name(static_cast<size_t>(len), '\0');
    if (H5Lget_name_by_idx(group, ".", H5_INDEX_NAME, H5_ITER_INC, i,
                           name.data(), name.size() + 1U, H5P_DEFAULT) < 0) {
      throw gutibm::HDF5Error("failed to read HDF5 link name");
    }
    names.push_back(name);
  }
  std::ranges::sort(names);
  return names;
}

struct ObjectInfo {
  hsize_t num_attrs = 0;
  H5O_type_t type = H5O_TYPE_UNKNOWN;
};

// HDF5 1.12+ versions these APIs with an extra fields argument; HDF5 1.10
// exposes only the legacy signatures. Select at compile time so the digest
// tool builds against both generations.
[[nodiscard]] ObjectInfo object_info(hid_t object) {
#if H5_VERSION_GE(1, 12, 0)
  H5O_info2_t info{};
  if (H5Oget_info3(object, &info, H5O_INFO_ALL) < 0) {
    throw gutibm::HDF5Error("failed to inspect HDF5 object");
  }
#else
  H5O_info_t info{};
  if (H5Oget_info(object, &info) < 0) {
    throw gutibm::HDF5Error("failed to inspect HDF5 object");
  }
#endif
  return {info.num_attrs, info.type};
}

[[nodiscard]] ObjectInfo object_info_by_name(hid_t group, const char* name) {
#if H5_VERSION_GE(1, 12, 0)
  H5O_info2_t info{};
  if (H5Oget_info_by_name3(group, name, &info, H5O_INFO_ALL, H5P_DEFAULT) < 0) {
    throw gutibm::HDF5Error("failed to inspect HDF5 child object");
  }
#else
  H5O_info_t info{};
  if (H5Oget_info_by_name(group, name, &info, H5P_DEFAULT) < 0) {
    throw gutibm::HDF5Error("failed to inspect HDF5 child object");
  }
#endif
  return {info.num_attrs, info.type};
}

[[nodiscard]] std::vector<std::string> attribute_names(hid_t object) {
  const ObjectInfo info = object_info(object);
  std::vector<std::string> names;
  names.reserve(info.num_attrs);
  for (hsize_t i = 0; i < info.num_attrs; ++i) {
    const ssize_t len = H5Aget_name_by_idx(
        object, ".", H5_INDEX_NAME, H5_ITER_INC, i, nullptr, 0, H5P_DEFAULT);
    if (len < 0) throw gutibm::HDF5Error("failed to inspect HDF5 attribute name");
    std::string name(static_cast<size_t>(len), '\0');
    if (H5Aget_name_by_idx(object, ".", H5_INDEX_NAME, H5_ITER_INC, i,
                           name.data(), name.size() + 1U, H5P_DEFAULT) < 0) {
      throw gutibm::HDF5Error("failed to read HDF5 attribute name");
    }
    names.push_back(name);
  }
  std::ranges::sort(names);
  return names;
}

void hash_attributes(hid_t object, const std::string& path, Sha256& hasher) {
  for (const std::string& name : attribute_names(object)) {
    if (name == "git_sha" || name == "created_utc" || name == "generated_utc") {
      continue;
    }
    Handle attr(H5Aopen_by_name(object, ".", name.c_str(), H5P_DEFAULT,
                                H5P_DEFAULT), H5Aclose);
    RawArray raw = read_raw_attribute(attr.id);
    std::string label = path + "/@" + name + "|class"
        + std::to_string(static_cast<int>(raw.type_class)) + "|type"
        + std::to_string(raw.type_size) + "|rank"
        + std::to_string(raw.dims.size());
    for (hsize_t dim : raw.dims) label += ":" + std::to_string(dim);
    hash_frame(hasher, label, raw.bytes);
  }
}

[[nodiscard]] bool direct_link_exists(hid_t group, const std::string& name) {
  return H5Lexists(group, name.c_str(), H5P_DEFAULT) > 0;
}

[[nodiscard]] std::vector<int64_t> read_int64_dataset(hid_t group,
                                                      const std::string& name) {
  Handle dataset(H5Dopen2(group, name.c_str(), H5P_DEFAULT), H5Dclose);
  Handle space(H5Dget_space(dataset.id), H5Sclose);
  const int ndims = H5Sget_simple_extent_ndims(space.id);
  if (ndims != 1) return {};
  hsize_t len = 0;
  if (H5Sget_simple_extent_dims(space.id, &len, nullptr) < 0) {
    throw gutibm::HDF5Error("failed to read ordering dataset dimensions");
  }
  std::vector<int64_t> values(static_cast<size_t>(len));
  if (!values.empty()
      && H5Dread(dataset.id, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL,
                 H5P_DEFAULT, values.data()) < 0) {
    throw gutibm::HDF5Error("failed to read ordering dataset");
  }
  return values;
}

struct GroupOrder {
  bool active = false;
  std::vector<size_t> order;
  std::vector<int64_t> counts;
  std::vector<int64_t> offsets;
  int64_t ragged_total = 0;
};

[[nodiscard]] GroupOrder read_group_order(hid_t group) {
  GroupOrder out;
  if (!direct_link_exists(group, "id")) return out;
  const std::vector<int64_t> ids = read_int64_dataset(group, "id");
  if (ids.empty()) return out;
  out.order.resize(ids.size());
  std::iota(out.order.begin(), out.order.end(), size_t{0});
  std::ranges::sort(out.order, [&](size_t lhs, size_t rhs) {
    if (ids[lhs] != ids[rhs]) return ids[lhs] < ids[rhs];
    return lhs < rhs;
  });
  out.active = true;

  if (!direct_link_exists(group, "bi_count")
      || !direct_link_exists(group, "bi_offset")) {
    return out;
  }
  out.counts = read_int64_dataset(group, "bi_count");
  out.offsets = read_int64_dataset(group, "bi_offset");
  if (out.counts.size() != ids.size() || out.offsets.size() != ids.size()) {
    throw gutibm::HDF5Error("ragged genome index length mismatch");
  }
  out.ragged_total = std::accumulate(out.counts.begin(), out.counts.end(), int64_t{0});
  return out;
}

void reorder_fixed_rows(RawArray& raw, const GroupOrder& order) {
  const size_t n = order.order.size();
  if (!order.active || n == 0 || raw.dims.empty() || raw.variable_string) return;
  if (raw.dims[0] % static_cast<hsize_t>(n) != 0) return;
  const hsize_t total = element_count(raw.dims);
  if (total % static_cast<hsize_t>(n) != 0) return;
  const size_t row_count = static_cast<size_t>(total) / n;
  if (row_count > std::numeric_limits<size_t>::max() / raw.type_size) {
    throw gutibm::HDF5Error("fixed row width overflow");
  }
  const size_t row_bytes = row_count * raw.type_size;
  if (row_bytes * n != raw.bytes.size()) return;
  std::vector<uint8_t> reordered;
  reordered.reserve(raw.bytes.size());
  for (const size_t source : order.order) {
    const auto* begin = raw.bytes.data() + source * row_bytes;
    reordered.insert(reordered.end(), begin, begin + row_bytes);
  }
  raw.bytes = std::move(reordered);
}

void reorder_ragged_rows(RawArray& raw, const GroupOrder& order) {
  std::vector<uint8_t> reordered;
  for (const size_t source : order.order) {
    const int64_t begin_elem = order.offsets[source];
    const int64_t count = order.counts[source];
    if (begin_elem < 0 || count < 0) {
      throw gutibm::HDF5Error("negative ragged genome index");
    }
    const uint64_t begin = static_cast<uint64_t>(begin_elem) * raw.type_size;
    const uint64_t len = static_cast<uint64_t>(count) * raw.type_size;
    if (begin > raw.bytes.size() || len > raw.bytes.size() - begin) {
      throw gutibm::HDF5Error("ragged genome index out of range");
    }
    const auto* first = raw.bytes.data() + static_cast<size_t>(begin);
    reordered.insert(reordered.end(), first, first + static_cast<size_t>(len));
  }
  raw.bytes = std::move(reordered);
}

[[nodiscard]] std::vector<uint8_t> canonical_offsets(const GroupOrder& order) {
  std::vector<uint8_t> out;
  int64_t cursor = 0;
  for (const size_t source : order.order) {
    append_u64(out, static_cast<uint64_t>(cursor));
    cursor += order.counts[source];
  }
  return out;
}

[[nodiscard]] bool starts_with(std::string_view text, std::string_view prefix) {
  return text.size() >= prefix.size() && text.substr(0, prefix.size()) == prefix;
}

void canonicalize_dataset(const std::string& name, RawArray& raw,
                          const GroupOrder& order) {
  if (!order.active) return;
  if (name == "bi_offset" && !order.counts.empty()) {
    raw.bytes = canonical_offsets(order);
    return;
  }
  const hsize_t total = element_count(raw.dims);
  if (starts_with(name, "bi_") && name != "bi_count" && name != "bi_offset"
      && raw.dims.size() == 1 && total == static_cast<hsize_t>(order.ragged_total)
      && !raw.variable_string) {
    reorder_ragged_rows(raw, order);
    return;
  }
  reorder_fixed_rows(raw, order);
}

[[nodiscard]] std::string path_basename(const std::string& path) {
  const size_t slash = path.find_last_of('/');
  return slash == std::string::npos ? path : path.substr(slash + 1U);
}

[[nodiscard]] bool path_is_excluded(const std::string& path,
                                    const Options& options) {
  const std::string stripped = path.front() == '/' ? path.substr(1U) : path;
  if (stripped == "run_provenance"
      || starts_with(stripped, "run_provenance/")) {
    return true;
  }
  if (options.exclude_summary_groups
      && (stripped == "summary" || starts_with(stripped, "summary/")
          || stripped.find("/summary/") != std::string::npos)) {
    return true;
  }
  const std::string basename = path_basename(stripped);
  if (basename == kNegativeOxygenDataset) return true;
  return std::ranges::find(options.excluded_basenames, basename)
      != options.excluded_basenames.end();
}

std::string digest_file(const std::string& input_path, const Options& options,
                        int depth);

void hash_group(hid_t group, const std::string& path, const Options& options,
                Sha256& hasher, int depth);

struct TemporaryFile {
  std::string path;

  explicit TemporaryFile(std::string file_path) : path(std::move(file_path)) {}
  TemporaryFile(const TemporaryFile&) = delete;
  TemporaryFile& operator=(const TemporaryFile&) = delete;
  ~TemporaryFile() {
    if (!path.empty()) std::filesystem::remove(path);
  }
};

[[nodiscard]] std::string digest_nested_hdf5(const std::vector<uint8_t>& bytes,
                                             const Options& options,
                                             int depth) {
  if (depth >= 8) throw gutibm::HDF5Error("nested HDF5 depth limit exceeded");
  const TemporaryFile temp(gutibm::secure_temp_file("exact-hdf5-nested"));
  {
    std::ofstream out(temp.path, std::ios::binary | std::ios::trunc);
    out.write(reinterpret_cast<const char*>(bytes.data()),
              static_cast<std::streamsize>(bytes.size()));
    if (!out) throw gutibm::HDF5Error("failed to write nested HDF5 image");
  }
  return digest_file(temp.path, options, depth + 1);
}

void hash_dataset(hid_t group, const std::string& path, const std::string& name,
                  const GroupOrder& order, const Options& options,
                  Sha256& hasher, int depth) {
  Handle dataset(H5Dopen2(group, name.c_str(), H5P_DEFAULT), H5Dclose);
  const std::string dataset_path = path.empty() ? name : path + "/" + name;
  hash_attributes(dataset.id, dataset_path, hasher);

  RawArray raw = read_raw_dataset(dataset.id);
  if (name == "sim_h5_bytes") {
    const std::string nested = digest_nested_hdf5(raw.bytes, options, depth);
    const std::vector<uint8_t> nested_bytes(nested.begin(), nested.end());
    hash_frame(hasher, dataset_path + "|nested-hdf5-sha256", nested_bytes);
    return;
  }

  canonicalize_dataset(name, raw, order);
  std::string label = dataset_path + "|class"
      + std::to_string(static_cast<int>(raw.type_class)) + "|type"
      + std::to_string(raw.type_size) + "|rank"
      + std::to_string(raw.dims.size());
  for (hsize_t dim : raw.dims) label += ":" + std::to_string(dim);
  hash_frame(hasher, label, raw.bytes);
}

void hash_group(hid_t group, const std::string& path, const Options& options,
                Sha256& hasher, int depth) {
  hash_attributes(group, path.empty() ? "/" : path, hasher);
  const GroupOrder order = read_group_order(group);
  const std::vector<std::string> names = child_names(group);

  for (const std::string& name : names) {
    const std::string child_path = path.empty() ? name : path + "/" + name;
    if (path_is_excluded(child_path, options)) continue;
    const ObjectInfo info = object_info_by_name(group, name.c_str());
    if (info.type != H5O_TYPE_DATASET) continue;
    hash_dataset(group, path, name, order, options, hasher, depth);
  }

  for (const std::string& name : names) {
    const std::string child_path = path.empty() ? name : path + "/" + name;
    if (path_is_excluded(child_path, options)) continue;
    const ObjectInfo info = object_info_by_name(group, name.c_str());
    if (info.type == H5O_TYPE_DATASET) continue;
    if (info.type != H5O_TYPE_GROUP) {
      throw gutibm::HDF5Error("unsupported HDF5 object type in exact digest");
    }
    Handle child(H5Gopen2(group, name.c_str(), H5P_DEFAULT), H5Gclose);
    hash_frame(hasher, child_path + "|group", {});
    hash_group(child.id, child_path, options, hasher, depth);
  }
}

std::string digest_file(const std::string& input_path, const Options& options,
                        int depth) {
  const std::string valid_path = gutibm::validate_input_file_path(input_path);
  Handle file(H5Fopen(valid_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
  Sha256 hasher;
  hash_group(file.id, "", options, hasher, depth);
  return hasher.finish();
}

[[nodiscard]] bool sha256_self_test() {
  Sha256 hasher;
  hasher.update("abc");
  return hasher.finish()
      == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
}

[[nodiscard]] Options parse_options(int argc, char** argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--exclude-summary-groups") {
      options.exclude_summary_groups = true;
    } else if (starts_with(arg, "--exclude-basename=")) {
      options.excluded_basenames.push_back(
          arg.substr(std::string("--exclude-basename=").size()));
    } else if (!arg.empty() && arg.front() != '-' && options.input_path.empty()) {
      options.input_path = arg;
    } else {
      throw gutibm::ConfigError("usage: exact_hdf5_digest [--exclude-summary-groups] "
                                "[--exclude-basename=NAME] FILE.h5");
    }
  }
  if (options.input_path.empty()) {
    throw gutibm::ConfigError("usage: exact_hdf5_digest [--exclude-summary-groups] "
                              "[--exclude-basename=NAME] FILE.h5");
  }
  return options;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (!sha256_self_test()) {
      throw gutibm::SimulationError("SHA-256 self-test failed");
    }
    const Options options = parse_options(argc, argv);
    std::cout << digest_file(options.input_path, options, 0) << "\n";
    return 0;
  } catch (const gutibm::Error& error) {
    std::cerr << "exact_hdf5_digest: " << error.what() << "\n";
    return 1;
  } catch (const std::exception& error) {
    std::cerr << "exact_hdf5_digest: " << error.what() << "\n";
    return 1;
  }
}
