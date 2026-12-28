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
  has_cells_ = false;
  min_iz_    = 0;
  max_iz_    = 0;
  cells_.clear();
}

void SpatialHash::clear() {
  has_cells_ = false;
  min_iz_    = 0;
  max_iz_    = 0;
  cells_.clear();
}

void SpatialHash::insert(Int agent_idx, const Vec3& pos) {
  CellKey key = pos_to_cell(pos);
  if (!has_cells_) {
    has_cells_ = true;
    min_iz_ = key.iz;
    max_iz_ = key.iz;
  } else {
    min_iz_ = std::min(min_iz_, key.iz);
    max_iz_ = std::max(max_iz_, key.iz);
  }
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

std::vector<Int> SpatialHash::query_cylinder_periodic_xy(
    const Vec3& pos, Real radius, Real slab_height_m,
    bool periodic_x, bool periodic_y) const {
  std::vector<Int> result;
  if (!has_cells_ || radius < 0.0) return result;
  const auto base_span = static_cast<Int>(std::ceil(radius / cell_size_));
  const CellKey center = pos_to_cell(pos);
  const auto axis_cells = [this](Int axis) {
    return std::max(
        Int{1}, static_cast<Int>(std::ceil((hi_[axis] - lo_[axis]) / cell_size_)));
  };
  const Int nx = axis_cells(0);
  const Int ny = axis_cells(1);
  const Int span_x = base_span + (periodic_x ? 1 : 0);
  const Int span_y = base_span + (periodic_y ? 1 : 0);

  Int iz_lo = min_iz_;
  Int iz_hi = max_iz_;
  if (slab_height_m > 0.0) {
    const Real half_slab = 0.5 * slab_height_m;
    const Int raw_lo =
        static_cast<Int>(std::floor((pos[2] - half_slab - lo_[2]) / cell_size_));
    const Int raw_hi =
        static_cast<Int>(std::floor((pos[2] + half_slab - lo_[2]) / cell_size_));
    iz_lo = std::max(min_iz_, raw_lo);
    iz_hi = std::min(max_iz_, raw_hi);
    if (iz_lo > iz_hi) return result;
  }

  std::set<std::pair<Int, Int>> xy_keys;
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
      xy_keys.emplace(ix, iy);
    }
  }
  for (Int iz = iz_lo; iz <= iz_hi; ++iz) {
    for (const auto& [ix, iy] : xy_keys) {
      append_cell_agents({ix, iy, iz}, result);
    }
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
