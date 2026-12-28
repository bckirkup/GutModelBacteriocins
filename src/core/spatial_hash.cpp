/* -----------------------------------------------------------------------
   GutIBM – Spatial hashing implementation
   ----------------------------------------------------------------------- */

#include "spatial_hash.h"
#include <cmath>
#include <algorithm>
#include <set>
#include <tuple>

namespace gutibm {

void SpatialHash::init(Vec3 domain_lo, Vec3 domain_hi, Real cell_size) {
  lo_        = domain_lo;
  hi_        = domain_hi;
  cell_size_ = cell_size;
  cells_.clear();
}

void SpatialHash::clear() {
  cells_.clear();
}

void SpatialHash::insert(Int agent_idx, const Vec3& pos) {
  CellKey key = pos_to_cell(pos);
  cells_[key].push_back(agent_idx);
}

SpatialHash::CellKey SpatialHash::pos_to_cell(const Vec3& pos) const {
  return {
    static_cast<Int>(std::floor((pos[0] - lo_[0]) / cell_size_)),
    static_cast<Int>(std::floor((pos[1] - lo_[1]) / cell_size_)),
    static_cast<Int>(std::floor((pos[2] - lo_[2]) / cell_size_))
  };
}

void SpatialHash::append_cell_agents(CellKey key, std::vector<Int>& result) const {
  auto it = cells_.find(key);
  if (it == cells_.end()) return;
  result.insert(result.end(), it->second.begin(), it->second.end());
}

std::vector<Int> SpatialHash::query_radius(const Vec3& pos, Real radius) const {
  std::vector<Int> result;

  auto cells_span = static_cast<Int>(std::ceil(radius / cell_size_));
  CellKey center = pos_to_cell(pos);

  for (Int dz = -cells_span; dz <= cells_span; ++dz) {
    for (Int dy = -cells_span; dy <= cells_span; ++dy) {
      for (Int dx = -cells_span; dx <= cells_span; ++dx) {
        append_cell_agents({center.ix + dx, center.iy + dy, center.iz + dz}, result);
      }
    }
  }
  return result;
}

std::vector<Int> SpatialHash::query_radius_periodic_xy(
    const Vec3& pos, Real radius, bool periodic_x, bool periodic_y) const {
  std::vector<Int> result;
  const auto base_span = static_cast<Int>(std::ceil(radius / cell_size_));
  const CellKey center = pos_to_cell(pos);
  const auto axis_cells = [this](Int axis) {
    return std::max(
        Int{1}, static_cast<Int>(std::ceil((hi_[axis] - lo_[axis]) / cell_size_)));
  };
  const Int nx = axis_cells(0);
  const Int ny = axis_cells(1);

  // When a periodic axis ends in a partial hash cell, wrap paths crossing the
  // seam span less physical distance per index step than the uniform-cell
  // bound assumes (by at most one cell width). Widening the scan by one cell
  // on periodic axes restores the coverage guarantee; over-fetching is
  // harmless because callers exact-filter with the minimum-image distance.
  const Int span_x = base_span + (periodic_x ? 1 : 0);
  const Int span_y = base_span + (periodic_y ? 1 : 0);

  std::set<std::tuple<Int, Int, Int>> keys;
  for (Int dz = -base_span; dz <= base_span; ++dz) {
    for (Int dy = -span_y; dy <= span_y; ++dy) {
      for (Int dx = -span_x; dx <= span_x; ++dx) {
        Int ix = center.ix + dx;
        Int iy = center.iy + dy;
        if (periodic_x) {
          ix %= nx;
          if (ix < 0) ix += nx;
        }
        if (periodic_y) {
          iy %= ny;
          if (iy < 0) iy += ny;
        }
        keys.emplace(ix, iy, center.iz + dz);
      }
    }
  }
  for (const auto& [ix, iy, iz] : keys) {
    append_cell_agents({ix, iy, iz}, result);
  }
  return result;
}

std::vector<Int> SpatialHash::query_neighbors(const Vec3& pos) const {
  std::vector<Int> result;
  CellKey center = pos_to_cell(pos);

  for (Int dz = -1; dz <= 1; ++dz) {
    for (Int dy = -1; dy <= 1; ++dy) {
      for (Int dx = -1; dx <= 1; ++dx) {
        append_cell_agents({center.ix + dx, center.iy + dy, center.iz + dz}, result);
      }
    }
  }
  return result;
}

}  // namespace gutibm
