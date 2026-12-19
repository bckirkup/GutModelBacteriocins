#ifndef GUTIBM_IMMIGRATION_H
#define GUTIBM_IMMIGRATION_H

#include "immigration_config.h"
#include "random.h"
#include "agent.h"
#include "domain.h"
#include "error.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

namespace gutibm {

namespace immigration_detail {

constexpr Int kCandidateBatchSize = 512;
constexpr Real kBoundaryEpsilon = 1.0e-15;

inline Vec3 random_unit_direction(RNG& rng) {
  Vec3 direction;
  Real norm_sq = 0.0;
  do {
    for (Real& value : direction) value = rng.gaussian(0.0, 1.0);
    norm_sq = direction[0] * direction[0]
            + direction[1] * direction[1]
            + direction[2] * direction[2];
  } while (norm_sq <= 0.0);
  const Real inverse_norm = 1.0 / std::sqrt(norm_sq);
  for (Real& value : direction) value *= inverse_norm;
  return direction;
}

inline constexpr std::array<Vec3, 6> kAxisDirections = {
    Vec3{1.0, 0.0, 0.0}, Vec3{-1.0, 0.0, 0.0},
    Vec3{0.0, 1.0, 0.0}, Vec3{0.0, -1.0, 0.0},
    Vec3{0.0, 0.0, 1.0}, Vec3{0.0, 0.0, -1.0}};

inline Vec3 random_position(const ImmigrationConfig& cfg, const Vec3& lo,
                            const Vec3& hi, RNG& rng) {
  Vec3 pos = {
      rng.uniform(lo[0], hi[0]),
      rng.uniform(lo[1], hi[1]),
      rng.uniform(lo[2], hi[2]),
  };
  if (cfg.placement == "z_slab") {
    const Real upper = std::max(cfg.z_min, cfg.z_max - kBoundaryEpsilon);
    pos[2] = rng.uniform(cfg.z_min, upper);
  }
  pos[2] = std::clamp(pos[2], lo[2], hi[2] - kBoundaryEpsilon);
  return pos;
}

inline std::vector<Vec3> candidate_batch(const ImmigrationConfig& cfg,
                                         const Vec3& lo, const Vec3& hi,
                                         RNG& rng) {
  std::vector<Vec3> candidates;
  candidates.reserve(kCandidateBatchSize);
  for (Int i = 0; i < kCandidateBatchSize; ++i) {
    candidates.push_back(random_position(cfg, lo, hi, rng));
  }
  return candidates;
}

template <typename Projector>
std::vector<Vec3> shell_candidate_batch(
    const ImmigrationConfig& cfg, const Vec3& lo, const Vec3& hi, RNG& rng,
    const std::vector<Vec3>& anchors, Projector& project_position) {
  std::vector<Vec3> candidates;
  candidates.reserve(kCandidateBatchSize);
  const Int deterministic_count = std::min<Int>(
      static_cast<Int>(anchors.size()), kCandidateBatchSize);
  for (Int i = 0; i < deterministic_count; ++i) {
    Vec3 candidate = anchors[static_cast<size_t>(i)];
    const Vec3& direction =
        kAxisDirections[static_cast<size_t>(i % kAxisDirections.size())];
    for (Int axis = 0; axis < 3; ++axis) {
      candidate[axis] += cfg.distance * direction[axis];
    }
    project_position(candidate);
    candidate[2] = std::clamp(candidate[2], lo[2], hi[2] - kBoundaryEpsilon);
    candidates.push_back(candidate);
  }
  for (Int i = deterministic_count; i < kCandidateBatchSize; ++i) {
    const Int anchor_index =
        rng.randint(0, static_cast<Int>(anchors.size()) - 1);
    Vec3 candidate = anchors[static_cast<size_t>(anchor_index)];
    const Vec3 direction = random_unit_direction(rng);
    for (Int axis = 0; axis < 3; ++axis) {
      candidate[axis] += cfg.distance * direction[axis];
    }
    project_position(candidate);
    candidate[2] = std::clamp(candidate[2], lo[2], hi[2] - kBoundaryEpsilon);
    candidates.push_back(candidate);
  }
  return candidates;
}

inline std::pair<Int, Real> best_distance_candidate(
    const std::vector<Real>& distances_sq, Real target_distance) {
  Int best = 0;
  Real best_error = std::numeric_limits<Real>::max();
  for (Int i = 0; i < kCandidateBatchSize; ++i) {
    const Real error = std::abs(
        std::sqrt(distances_sq[static_cast<size_t>(i)]) - target_distance);
    if (error < best_error) {
      best = i;
      best_error = error;
    }
  }
  return {best, best_error};
}

}  // namespace immigration_detail

class ImmigrationEngine {
 public:
  void seed(uint64_t seed) { rng_.seed(seed); }
  void set_start_step(Int step) { start_step_ = step; }
  Int start_step() const { return start_step_; }
  RNG& rng() { return rng_; }
  const RNG& rng() const { return rng_; }

  void validate(const ImmigrationConfig& cfg, Int initial_strain_count,
                const Vec3& lo, const Vec3& hi) const;

  template <typename Factory>
  void inject(const ImmigrationConfig& immigration, Int current_step, Real dt,
              const AgentPool& agents, const Domain& domain,
              Factory&& create_agent);

 private:
  std::vector<Vec3> anchors(const ImmigrationConfig& cfg,
                            const AgentPool& agents, const Domain& domain,
                            Int global_live_count) const;
  Vec3 centroid_anchor(const AgentPool& agents, const Domain& domain,
                       Int global_live_count) const;
  std::vector<Vec3> support_anchors(const AgentPool& agents,
                                    const Domain& domain) const;
  void reduce_distances(const ImmigrationConfig& cfg,
                        const std::vector<Vec3>& candidates,
                        std::vector<Real>& distances_sq,
                        const AgentPool& agents, const Domain& domain) const;
  RNG rng_;
  Int start_step_ = 0;
};

Int immigration_event_count(const ImmigrationConfig& cfg, Int relative_step,
                            Real dt, RNG& rng);

template <typename Reducer, typename Projector>
std::vector<Vec3> immigration_positions(
    const ImmigrationConfig& cfg, const Vec3& lo, const Vec3& hi, RNG& rng,
    const std::vector<Vec3>& anchors, bool has_live_agents, bool log_warnings,
    Reducer&& reduce_distances, Projector&& project_position);

template <typename Factory>
void ImmigrationEngine::inject(const ImmigrationConfig& immigration,
                               Int current_step, Real dt,
                               const AgentPool& agents, const Domain& domain,
                               Factory&& create_agent) {
  if (!immigration.enabled) return;
  const Int relative_step = current_step - start_step_;
  const Int event_count =
      immigration_event_count(immigration, relative_step, dt, rng_);
  if (event_count == 0) return;

  const bool log_warnings = domain.rank() == 0;
  for (Int event = 0; event < event_count; ++event) {
    Int local_live_count = 0;
    for (const Agent& agent : agents) {
      if (agent.state != PhenoState::DEAD) ++local_live_count;
    }
    Int global_live_count = local_live_count;
#ifdef GUTIBM_MPI
    if (domain.nprocs() > 1) {
      MPI_Allreduce(&local_live_count, &global_live_count, 1, MPI_INT,
                    MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    const bool has_live_agents = global_live_count > 0;
    const std::vector<Vec3> immigration_anchors =
        anchors(immigration, agents, domain, global_live_count);
    auto reducer = [this, &immigration, &agents, &domain](
                       const std::vector<Vec3>& candidates,
                       std::vector<Real>& distances_sq) {
      reduce_distances(immigration, candidates, distances_sq, agents, domain);
    };
    auto projector = [&domain](Vec3& position) { domain.apply_pbc(position); };
    const std::vector<Vec3> positions = immigration_positions(
        immigration, domain.lo(), domain.hi(), rng_, immigration_anchors,
        has_live_agents, log_warnings, reducer, projector);
    if (immigration.placement == "at_distance" &&
        static_cast<Int>(positions.size()) != immigration.count) {
      throw SimulationError(
          "immigration at_distance could not place all requested immigrants");
    }
    for (const Vec3& position : positions) {
      if (domain.is_local(position)) create_agent(position);
    }
  }
}

template <typename Reducer, typename Projector>
std::vector<Vec3> immigration_positions(
    const ImmigrationConfig& cfg, const Vec3& lo, const Vec3& hi, RNG& rng,
    const std::vector<Vec3>& anchors, bool has_live_agents, bool log_warnings,
    Reducer&& reduce_distances, Projector&& project_position) {
  using immigration_detail::best_distance_candidate;
  using immigration_detail::candidate_batch;
  using immigration_detail::kCandidateBatchSize;
  using immigration_detail::shell_candidate_batch;

  std::vector<Vec3> result;
  result.reserve(static_cast<size_t>(std::max<Int>(0, cfg.count)));
  for (Int immigrant = 0; immigrant < cfg.count; ++immigrant) {
    if (cfg.placement != "at_distance") {
      result.push_back(immigration_detail::random_position(cfg, lo, hi, rng));
      continue;
    }
    if (!has_live_agents) {
      if (log_warnings) {
        std::cerr << "Warning: immigration at_distance has no live biomass; "
                     "falling back to uniform placement\n";
      }
      const std::vector<Vec3> candidates = candidate_batch(cfg, lo, hi, rng);
      std::vector unused_distances(kCandidateBatchSize,
                                   std::numeric_limits<Real>::max());
      reduce_distances(candidates, unused_distances);
      result.push_back(immigration_detail::random_position(cfg, lo, hi, rng));
      continue;
    }

    Vec3 selected{};
    bool found = false;
    for (Int attempt = 0; attempt < 2; ++attempt) {
      const std::vector<Vec3> candidates = shell_candidate_batch(
          cfg, lo, hi, rng, anchors, project_position);
      std::vector distances_sq(kCandidateBatchSize,
                               std::numeric_limits<Real>::max());
      reduce_distances(candidates, distances_sq);
      const auto [best, best_error] =
          best_distance_candidate(distances_sq, cfg.distance);
      selected = candidates[static_cast<size_t>(best)];
      if (best_error <= cfg.distance_tolerance) {
        found = true;
        break;
      }
    }
    if (!found) {
      if (log_warnings) {
        std::cerr << "Warning: immigration candidate did not meet distance "
                     "tolerance; skipping cell\n";
      }
      continue;
    }
    result.push_back(selected);
  }
  return result;
}

}  // namespace gutibm

#endif  // GUTIBM_IMMIGRATION_H
