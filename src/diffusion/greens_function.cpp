/* -----------------------------------------------------------------------
   GutIBM – Analytical Green's function implementation
   
   Steady-state solution to:  ∇·(D∇C) - U·∇C + Q*delta(x-x_s) = 0
   
   In 3D with uniform advection U = (Ux, 0, Uz):
     C(r) = (Q / 4π D_eff |r|) * exp( (U · (r - r_s)) / (2 D_eff) )
          * exp( -|U|·|r - r_s| / (2 D_eff) )
   
   This is the infinite-domain fundamental solution.
   Bounded domains use Method of Images to enforce ∂C/∂n=0 at walls.
   ----------------------------------------------------------------------- */

#include "greens_function.h"
#include "domain.h"
#include "advection.h"
#include "greens_function_gpu.h"
#include "dispatch.h"
#include "neumann_image_series.h"
#include <cassert>
#include <cmath>
#include <algorithm>
#include <tuple>
#include "error.h"
#ifdef GUTIBM_OPENMP
#include <omp.h>
#endif

namespace gutibm {

namespace {

bool in_periodic_grid(Int& idx, Int count, bool periodic) {
  if (periodic) {
    idx = ((idx % count) + count) % count;
    return true;
  }
  return idx >= 0 && idx < count;
}

struct SuperposeGridContext {
  Int nx;
  Int ny;
  Int nz;
  Int span_x;
  Int span_y;
  Int span_z;
  Int x_begin;
  Int x_end;
  Int storage_nx;
  Int halo_width;
  bool periodic_x;
  bool periodic_y;
};

Int storage_cell_index(const SuperposeGridContext& grid,
                       Int ix, Int iy, Int iz) {
  const Int local_ix = ix - grid.x_begin + grid.halo_width;
  return iz * grid.storage_nx * grid.ny + iy * grid.storage_nx + local_ix;
}

void accumulate_cutoff_cell(const Domain& domain,
                            const GreensFunction& gf,
                            const Vec3& src,
                            const GreensFunctionParams& p,
                            Int ix, Int iy, Int iz,
                            const SuperposeGridContext& grid,
                            std::vector<Real>& grid_conc) {
  const Vec3 tgt = domain.cell_center(ix, iy, iz);
  const Real c = gf.concentration_bounded(src, tgt, p);
  const auto idx = storage_cell_index(grid, ix, iy, iz);
  grid_conc[idx] += c;
}

void accumulate_cutoff_row(const Domain& domain,
                           const GreensFunction& gf,
                           const Vec3& src,
                           const GreensFunctionParams& p,
                           Int src_ix, Int iy, Int iz,
                           const SuperposeGridContext& grid,
                           std::vector<Real>& grid_conc) {
  for (Int dx = -grid.span_x; dx <= grid.span_x; ++dx) {
    if (!is_first_periodic_offset(dx, grid.nx, grid.span_x, grid.periodic_x)) {
      continue;
    }
    Int ix = src_ix + dx;
    if (!in_periodic_grid(ix, grid.nx, grid.periodic_x)) continue;
    if (ix < grid.x_begin || ix >= grid.x_end) continue;
    accumulate_cutoff_cell(domain, gf, src, p, ix, iy, iz, grid, grid_conc);
  }
}

void accumulate_source_cutoff(const Domain& domain,
                              const GreensFunction& gf,
                              const Vec3& src,
                              GreensFunctionParams p,
                              Real strength,
                              const SuperposeGridContext& grid,
                              std::vector<Real>& grid_conc) {
  p.source_rate *= strength;
  Int src_ix = 0;
  Int src_iy = 0;
  Int src_iz = 0;
  domain.pos_to_grid(src, src_ix, src_iy, src_iz);

  for (Int dz = -grid.span_z; dz <= grid.span_z; ++dz) {
    Int iz = src_iz + dz;
    if (iz < 0 || iz >= grid.nz) continue;

    for (Int dy = -grid.span_y; dy <= grid.span_y; ++dy) {
      if (!is_first_periodic_offset(dy, grid.ny, grid.span_y,
                                    grid.periodic_y)) {
        continue;
      }
      Int iy = src_iy + dy;
      if (!in_periodic_grid(iy, grid.ny, grid.periodic_y)) continue;
      accumulate_cutoff_row(domain, gf, src, p, src_ix, iy, iz, grid, grid_conc);
    }
  }
}

SuperposeGridContext make_superpose_grid(const Domain& domain, Real cutoff_radius) {
  return {
    domain.nx(),
    domain.ny(),
    domain.nz(),
    static_cast<Int>(std::ceil(cutoff_radius / domain.dx_x())),
    static_cast<Int>(std::ceil(cutoff_radius / domain.dx_y())),
    static_cast<Int>(std::ceil(cutoff_radius / domain.dx_z())),
    0,
    domain.nx(),
    domain.nx(),
    0,
    domain.config().periodic[0],
    domain.config().periodic[1],
  };
}

SuperposeGridContext make_superpose_grid(
    const Domain& domain, Real cutoff_radius, Int x_begin, Int x_end,
    Int storage_nx, Int halo_width) {
  auto grid = make_superpose_grid(domain, cutoff_radius);
  grid.x_begin = x_begin;
  grid.x_end = x_end;
  grid.storage_nx = storage_nx;
  grid.halo_width = halo_width;
  return grid;
}

#ifdef GUTIBM_CUDA
bool try_gpu_superpose(const Domain& domain,
                       const AdvectionField& adv,
                       const std::vector<Vec3>& sources,
                       const std::vector<GreensFunctionParams>& params,
                       std::vector<Real>& grid_conc,
                       Real cutoff_radius, uint64_t* cap_hits,
                       uint64_t* kernel_evaluations,
                       uint64_t* low_screening_evaluations,
                       uint64_t* negative_field_count,
                       Real* most_negative_field,
                       uint64_t* drift_envelope_evaluations,
                       uint64_t* drift_modal_evaluations) {
  if (!gpu_runtime_enabled()) return false;
  return gpu_superpose_to_grid(domain, adv, sources, params, {}, grid_conc,
                               cutoff_radius, cap_hits, kernel_evaluations,
                               low_screening_evaluations, negative_field_count,
                               most_negative_field, drift_envelope_evaluations,
                               drift_modal_evaluations);
}
#endif

struct SuperposeSourcesContext {
  const Domain& domain;
  const GreensFunction& gf;
  Real cutoff_radius;
  SuperposeGridContext grid;
  const std::vector<Real>* strength_factors;
};

Real source_strength(const SuperposeSourcesContext& ctx, size_t source) {
  if (ctx.strength_factors == nullptr) return 1.0;
  return (*ctx.strength_factors)[source];
}

#ifndef GUTIBM_OPENMP
void superpose_sources_serial(const std::vector<Vec3>& sources,
                              const std::vector<GreensFunctionParams>& params,
                              const SuperposeSourcesContext& ctx,
                              std::vector<Real>& grid_conc) {
  for (size_t s = 0; s < sources.size(); ++s) {
    accumulate_source_cutoff(ctx.domain, ctx.gf, sources[s], params[s],
                             source_strength(ctx, s),
                             ctx.grid, grid_conc);
  }
}
#endif

#ifdef GUTIBM_OPENMP
struct SuperposeOpenmpContext {
  SuperposeSourcesContext sources;
  Int ncells;
};

void superpose_sources_openmp(const std::vector<Vec3>& sources,
                              const std::vector<GreensFunctionParams>& params,
                              const SuperposeOpenmpContext& ctx,
                              std::vector<Real>& grid_conc) {
  #pragma omp parallel
  {
    std::vector local_conc(ctx.ncells, 0.0);
    #pragma omp for schedule(dynamic)
    for (size_t s = 0; s < sources.size(); ++s) {
      accumulate_source_cutoff(ctx.sources.domain, ctx.sources.gf,
                               sources[s], params[s],
                               source_strength(ctx.sources, s),
                               ctx.sources.grid, local_conc);
    }
    #pragma omp critical
    {
      for (Int c = 0; c < ctx.ncells; ++c) {
        grid_conc[c] += local_conc[c];
      }
    }
  }
}
#endif

void superpose_cpu(const Domain& domain,
                   const GreensFunction& gf,
                   const std::vector<Vec3>& sources,
                   const std::vector<GreensFunctionParams>& params,
                   const std::vector<Real>* strength_factors,
                   std::vector<Real>& grid_conc,
                   Real cutoff_radius) {
  const SuperposeGridContext grid = make_superpose_grid(domain, cutoff_radius);
  const SuperposeSourcesContext ctx{
      domain, gf, cutoff_radius, grid, strength_factors};

#ifdef GUTIBM_OPENMP
  const Int ncells = domain.ncells();
  const SuperposeOpenmpContext omp_ctx{ctx, ncells};
  superpose_sources_openmp(sources, params, omp_ctx, grid_conc);
#else
  superpose_sources_serial(sources, params, ctx, grid_conc);
#endif
}

void superpose_cpu_local(
    const Domain& domain, const GreensFunction& gf,
    const std::vector<Vec3>& sources,
    const std::vector<GreensFunctionParams>& params,
    const std::vector<Real>* strength_factors,
    std::vector<Real>& grid_conc, Real cutoff_radius,
    Int x_begin, Int x_end, Int storage_nx, Int halo_width) {
  const SuperposeGridContext grid = make_superpose_grid(
      domain, cutoff_radius, x_begin, x_end, storage_nx, halo_width);
  const SuperposeSourcesContext ctx{
      domain, gf, cutoff_radius, grid, strength_factors};

#ifdef GUTIBM_OPENMP
  const auto ncells = static_cast<Int>(grid_conc.size());
  const SuperposeOpenmpContext omp_ctx{ctx, ncells};
  superpose_sources_openmp(sources, params, omp_ctx, grid_conc);
#else
  superpose_sources_serial(sources, params, ctx, grid_conc);
#endif
}

}  // namespace

void GreensFunction::init(const Domain& domain, const AdvectionField& adv) {
  domain_ = &domain;
  adv_    = &adv;
  z_lo_   = domain.lo()[2];
  z_hi_   = domain.hi()[2];
  diag_->robin_direct_evaluations.store(0);
  diag_->robin_host_fallback_sources.store(0);
  diag_->drift_modal_evaluations.store(0);
  diag_->peclet_auto_dispatched_sources.store(0);
}

void GreensFunction::require_init() const {
  if (!domain_ || !adv_) {
    throw SimulationError(
        "GreensFunction::init() must be called before concentration queries");
  }
}

bool GreensFunction::should_use_drift_correction(
    const Vec3& source, const GreensFunctionParams& params) const {
  if (params.drift_correction) return true;
  if (!params.drift_auto_dispatch) return false;
  const Real d_eff = params.diff_coeff / params.retardation;
  if (!(d_eff > 0.0)) return false;
  const Vec3 flow = adv_->velocity(source);
  if (std::abs(flow[2]) <= 0.0) return false;
  const Real threshold = params.peclet_z_threshold >= 0.0
      ? params.peclet_z_threshold : neumann::kDriftEnvelopePeZ;
  return neumann::drift_envelope_exceeded(
      flow[2], z_hi_ - z_lo_, d_eff, threshold);
}

std::vector<GreensFunctionParams> GreensFunction::resolve_auto_dispatch_params(
    const std::vector<Vec3>& sources,
    const std::vector<GreensFunctionParams>& params) const {
  std::vector<GreensFunctionParams> resolved = params;
  uint64_t dispatched = 0;
  for (size_t i = 0; i < sources.size(); ++i) {
    if (!resolved[i].drift_correction && resolved[i].drift_auto_dispatch
        && should_use_drift_correction(sources[i], resolved[i])) {
      resolved[i].drift_correction = true;
      ++dispatched;
    }
  }
  if (dispatched != 0) {
    diag_->peclet_auto_dispatched_sources.fetch_add(dispatched);
  }
  return resolved;
}

void GreensFunction::set_kernel_evaluation_counting(bool enabled) {
  kernel_evaluation_counting_enabled_ = enabled;
  if (!enabled) {
    diag_->kernel_evaluations_by_thread.clear();
    return;
  }
  int slot_count = 1;
#ifdef GUTIBM_OPENMP
  slot_count = omp_get_max_threads();
#endif
  diag_->kernel_evaluations_by_thread =
      std::vector<GreensFunctionDiagnostics::KernelEvaluationSlot>(
          static_cast<std::size_t>(slot_count));
}

void GreensFunction::add_negative_field_diagnostics(
    uint64_t count, Real most_negative) const {
  diag_->negative_field_count.fetch_add(count);
  if (count != 0) {
    diag_->record_negative_field(most_negative);
  }
}

Real GreensFunction::single_kernel(const Vec3& src, const Vec3& tgt,
                                    Real D_eff, Real Q, Real decay_rate,
                                    const Vec3& flow_vel) const {
  if (kernel_evaluation_counting_enabled_) {
    int slot = 0;
#ifdef GUTIBM_OPENMP
    slot = omp_get_thread_num();
#endif
    diag_->kernel_evaluations_by_thread[static_cast<std::size_t>(slot)]
        .count.fetch_add(1);
  }
  Vec3 delta = domain_->min_image_delta(src, tgt);
  Real r = std::sqrt(delta[0]*delta[0] + delta[1]*delta[1] + delta[2]*delta[2]);

  if (r < 1.0e-9) return 0.0;  // self-interaction cutoff

  Real U_mag = std::sqrt(flow_vel[0]*flow_vel[0] +
                          flow_vel[1]*flow_vel[1] +
                          flow_vel[2]*flow_vel[2]);

  // Dot product U · delta (downstream projection)
  Real U_dot_r = flow_vel[0]*delta[0] + flow_vel[1]*delta[1] + flow_vel[2]*delta[2];

  // Advection-diffusion Green's function (3D steady-state)
  Real prefactor = Q / (4.0 * PI * D_eff * r);
  const Real screened_speed = decay_rate <= 0.0
      ? U_mag
      : std::sqrt(U_mag * U_mag + 4.0 * D_eff * decay_rate);
  Real exponent  = (U_dot_r - screened_speed * r) / (2.0 * D_eff);

  // Clamp exponent to avoid overflow
  exponent = std::max(exponent, -500.0);

  return prefactor * std::exp(exponent);
}

Real GreensFunction::concentration(const Vec3& source, const Vec3& target,
                                    const GreensFunctionParams& params) const {
  require_init();
  Real D_eff = params.diff_coeff / params.retardation;
  Vec3 flow  = adv_->velocity(source);
  return single_kernel(source, target, D_eff, params.source_rate,
                       params.decay_rate, flow);
}

std::shared_ptr<const robin::Table> GreensFunction::robin_table(
    const GreensFunctionParams& params) const {
  const Real d_eff = params.diff_coeff / params.retardation;
  const robin::TransferBasis basis = params.lumen_transfer_basis_free
      ? robin::TransferBasis::Free : robin::TransferBasis::Effective;
  return robin::global_table_cache().get(
      *adv_, z_lo_, z_hi_, params.diff_coeff, d_eff, params.decay_rate,
      params.lumen_transfer_length, params.robin_cutoff, basis,
      params.image_series_relative_tolerance, params.image_series_max_shells,
      params.image_series_max_shells_explicit,
      params.image_series_legacy_reflections, params.drift_correction);
}

Real GreensFunction::concentration_sealed(
    const Vec3& source, const Vec3& target,
    const GreensFunctionParams& params) const {
  require_init();
  Real D_eff = params.diff_coeff / params.retardation;
  Vec3 flow  = adv_->velocity(source);
  const Real threshold = params.peclet_z_threshold >= 0.0
      ? params.peclet_z_threshold : neumann::kDriftEnvelopePeZ;
  const bool drift_exceeded = neumann::drift_envelope_exceeded(
      flow[2], z_hi_ - z_lo_, D_eff, threshold);
  if (drift_exceeded) {
    diag_->drift_envelope_evaluations.fetch_add(1);
  }
  const Real Q = params.source_rate;
  if (const bool use_drift = params.drift_correction
          || (params.drift_auto_dispatch && std::abs(flow[2]) > 0.0
              && drift_exceeded);
      use_drift) {
    diag_->drift_modal_evaluations.fetch_add(1);
    if (kernel_evaluation_counting_enabled_) {
      int slot = 0;
#ifdef GUTIBM_OPENMP
      slot = omp_get_thread_num();
#endif
      diag_->kernel_evaluations_by_thread[static_cast<std::size_t>(slot)]
          .count.fetch_add(1);
    }
    const Vec3 delta = domain_->min_image_delta(source, target);
    const Real total = robin::evaluate_physical_sealed_concentration(
        delta[0], delta[1], source[2], target[2], z_lo_, z_hi_, D_eff, Q,
        params.decay_rate, flow[0], flow[1], flow[2],
        params.image_series_relative_tolerance);
    if (total < 0.0) {
      diag_->negative_field_count.fetch_add(1);
      diag_->record_negative_field(total);
    }
    return std::max(total, 0.0);
  }
  const auto evaluate_image = [this, &source, &target, D_eff, Q,
                               decay_rate = params.decay_rate, flow](
                                  Real image_z, int reflected) {
    Vec3 image = source;
    image[2] = image_z;
    Vec3 image_flow = flow;
    if (reflected != 0) {
      image_flow[2] = -image_flow[2];
    }
    return single_kernel(image, target, D_eff, Q, decay_rate, image_flow);
  };
  int cap_hit = 0;
  int low_screening_floor = 0;
  // The image construction is exact only for flow uniform in z. The existing
  // radial_velocity(z) profile varies in z, so this retains its pre-existing
  // uniform-flow approximation.
  const Real flow_magnitude = std::sqrt(
      flow[0] * flow[0] + flow[1] * flow[1] + flow[2] * flow[2]);
  const auto budget = neumann::image_series_budget(
      D_eff, params.decay_rate, flow_magnitude, std::abs(flow[2]),
      z_hi_ - z_lo_, params.image_series_relative_tolerance);
  Real total = 0.0;
  if (params.image_series_legacy_reflections) {
    total = evaluate_image(source[2], 0);
    const int max_shells = !params.image_series_max_shells_explicit
        ? kHistoricalLegacyImageSeriesShells
        : params.image_series_max_shells;
    for (int m = 1; m <= max_shells; ++m) {
      const Real offset = 2.0 * static_cast<Real>(m) * (z_hi_ - z_lo_);
      total += evaluate_image(2.0 * z_lo_ - source[2] - offset, 0)
          + evaluate_image(2.0 * z_hi_ - source[2] + offset, 0)
          + evaluate_image(2.0 * z_lo_ - source[2] + offset, 0)
          + evaluate_image(2.0 * z_hi_ - source[2] - offset, 0);
    }
  } else {
    total = neumann::sum_image_series(
        source[2], z_lo_, z_hi_, evaluate_image,
        params.image_series_relative_tolerance, budget.max_shells,
        nullptr, &cap_hit);
    low_screening_floor = budget.low_screening_floor ? 1 : 0;
  }
  if (cap_hit != 0) {
    diag_->image_series_cap_hits.fetch_add(1);
  }
  if (low_screening_floor != 0) {
    diag_->low_screening_evaluations.fetch_add(1);
  }
  if (total < 0.0) {
    diag_->negative_field_count.fetch_add(1);
    diag_->record_negative_field(total);
  }
  return std::max(total, 0.0);
}

Real GreensFunction::concentration_bounded(
    const Vec3& source, const Vec3& target,
    const GreensFunctionParams& params) const {
  require_init();
  if (!robin::transfer_enabled(params.lumen_transfer_length)) {
    return concentration_sealed(source, target, params);
  }

  const bool use_drift = should_use_drift_correction(source, params);
  GreensFunctionParams effective_params = params;
  effective_params.drift_correction = use_drift;

  const Vec3 delta = domain_->min_image_delta(source, target);
  const Real d_eff = effective_params.diff_coeff / effective_params.retardation;
  const Vec3 flow = adv_->velocity(source);
  const Vec3 correction_flow = use_drift
      ? flow : adv_->mean_velocity(source);
  const Real rho = std::sqrt(delta[0] * delta[0] + delta[1] * delta[1]);
  const bool use_direct = robin::requires_direct_evaluation(
      source[2], target[2], rho, z_lo_, z_hi_,
      std::min({domain_->dx_x(), domain_->dx_y(), domain_->dx_z()}));
  const robin::TransferBasis basis = effective_params.lumen_transfer_basis_free
      ? robin::TransferBasis::Free : robin::TransferBasis::Effective;
  const Real gauge_factor = std::exp(
      (flow[0] * delta[0] + flow[1] * delta[1] + flow[2] * delta[2])
      / (2.0 * d_eff));

  Real total = 0.0;
  if (use_drift && use_direct) {
    diag_->robin_direct_evaluations.fetch_add(1);
    if (const Real threshold = effective_params.peclet_z_threshold >= 0.0
            ? effective_params.peclet_z_threshold : neumann::kDriftEnvelopePeZ;
        neumann::drift_envelope_exceeded(
            flow[2], z_hi_ - z_lo_, d_eff, threshold)) {
      diag_->drift_envelope_evaluations.fetch_add(1);
    }
    diag_->drift_modal_evaluations.fetch_add(1);
    const Real robin_radial = robin::normalized_robin_radial(
        source[2], target[2], rho, z_lo_, z_hi_, d_eff,
        effective_params.diff_coeff, effective_params.decay_rate,
        effective_params.lumen_transfer_length, flow[0], flow[1], flow[2],
        robin::kTableModeCount, basis);
    total = effective_params.source_rate / (4.0 * PI * d_eff)
        * robin_radial * gauge_factor;
  } else {
    Real correction_base = 0.0;
    if (use_direct) {
      diag_->robin_direct_evaluations.fetch_add(1);
      correction_base = robin::normalized_correction(
          source[2], target[2], rho, z_lo_, z_hi_, d_eff,
          effective_params.diff_coeff, effective_params.decay_rate,
          effective_params.lumen_transfer_length, correction_flow[0],
          correction_flow[1], correction_flow[2], robin::kTableModeCount,
          basis, robin::SealedReference::ImageConsistent);
    } else {
      const std::shared_ptr<const robin::Table> table =
          robin_table(effective_params);
      correction_base = use_drift
          ? robin::interpolate_physical_correction(
              *table, source[2], target[2], rho)
          : robin::interpolate_legacy(*table, source[2], target[2], rho);
    }
    const Real sealed = concentration_sealed(source, target, effective_params);
    total = sealed + effective_params.source_rate
        / (4.0 * PI * d_eff) * correction_base * gauge_factor;
  }
  if (total < 0.0) {
    diag_->negative_field_count.fetch_add(1);
    diag_->record_negative_field(total);
  }
  return std::max(total, 0.0);
}

void GreensFunction::superpose_to_grid(
    const std::vector<Vec3>& sources,
    const std::vector<GreensFunctionParams>& params,
    std::vector<Real>& grid_conc,
    Real cutoff_radius) const {
  require_init();

  const Int ncells = domain_->ncells();
  grid_conc.assign(ncells, 0.0);
  const std::vector<GreensFunctionParams> effective_params =
      resolve_auto_dispatch_params(sources, params);

#ifdef GUTIBM_CUDA
  uint64_t gpu_kernel_evaluations = 0;
  uint64_t gpu_low_screening = 0;
  uint64_t gpu_negative_count = 0;
  uint64_t gpu_drift_envelope = 0;
  uint64_t gpu_drift_modal = 0;
  Real gpu_most_negative = 0.0;
  uint64_t* kernel_evaluations = kernel_evaluation_counting_enabled_
      ? &gpu_kernel_evaluations
      : nullptr;
  if (const std::vector<size_t> fallback =
          ::gutibm::robin_host_fallback_sources(
              *domain_, sources, effective_params);
      fallback.empty()) {
    uint64_t gpu_cap_hits = 0;
    if (adv_ && domain_ && try_gpu_superpose(
            *domain_, *adv_, sources, effective_params, grid_conc,
            cutoff_radius, &gpu_cap_hits, kernel_evaluations,
            &gpu_low_screening, &gpu_negative_count, &gpu_most_negative,
            &gpu_drift_envelope, &gpu_drift_modal)) {
      add_image_series_cap_hits(gpu_cap_hits);
      add_low_screening_evaluations(gpu_low_screening);
      add_drift_envelope_evaluations(gpu_drift_envelope);
      add_drift_modal_evaluations(gpu_drift_modal);
      add_negative_field_diagnostics(gpu_negative_count, gpu_most_negative);
      if (kernel_evaluations != nullptr) {
        add_kernel_evaluations(gpu_kernel_evaluations);
      }
      return;
    }
  } else if (gpu_runtime_enabled()) {
    std::vector<Vec3> gpu_sources;
    std::vector<GreensFunctionParams> gpu_params;
    std::vector<Vec3> host_sources;
    std::vector<GreensFunctionParams> host_params;
    std::vector<char> is_fallback(sources.size(), 0);
    for (const size_t index : fallback) is_fallback[index] = 1;
    for (size_t index = 0; index < sources.size(); ++index) {
      if (is_fallback[index] != 0) {
        host_sources.push_back(sources[index]);
        host_params.push_back(effective_params[index]);
      } else {
        gpu_sources.push_back(sources[index]);
        gpu_params.push_back(effective_params[index]);
      }
    }
    std::vector<Real> gpu_grid;
    uint64_t gpu_cap_hits = 0;
    const bool gpu_ok = gpu_sources.empty()
        || try_gpu_superpose(*domain_, *adv_, gpu_sources, gpu_params,
                             gpu_grid, cutoff_radius, &gpu_cap_hits,
                             kernel_evaluations, &gpu_low_screening,
                             &gpu_negative_count, &gpu_most_negative,
                             &gpu_drift_envelope, &gpu_drift_modal);
    if (gpu_ok) {
      if (gpu_sources.empty()) {
        gpu_grid.assign(static_cast<size_t>(ncells), 0.0);
      }
      std::vector host_grid(static_cast<size_t>(ncells), 0.0);
      superpose_cpu(*domain_, *this, host_sources, host_params, nullptr,
                    host_grid, cutoff_radius);
      grid_conc = std::move(gpu_grid);
      for (size_t cell = 0; cell < grid_conc.size(); ++cell) {
        grid_conc[cell] += host_grid[cell];
      }
      add_image_series_cap_hits(gpu_cap_hits);
      add_low_screening_evaluations(gpu_low_screening);
      add_drift_envelope_evaluations(gpu_drift_envelope);
      add_drift_modal_evaluations(gpu_drift_modal);
      add_negative_field_diagnostics(gpu_negative_count, gpu_most_negative);
      if (kernel_evaluations != nullptr) {
        add_kernel_evaluations(gpu_kernel_evaluations);
      }
      add_robin_host_fallback_sources(fallback.size());
      return;
    }
  }
#endif

  superpose_cpu(*domain_, *this, sources, effective_params, nullptr, grid_conc,
                cutoff_radius);
}

void GreensFunction::superpose_to_grid(
    const std::vector<Vec3>& sources,
    const std::vector<GreensFunctionParams>& params,
    const std::vector<Real>& strength_factors,
    std::vector<Real>& grid_conc,
    Real cutoff_radius) const {
  require_init();
  assert(strength_factors.size() == sources.size());
  grid_conc.assign(domain_->ncells(), 0.0);
  const std::vector<GreensFunctionParams> effective_params =
      resolve_auto_dispatch_params(sources, params);
  superpose_cpu(*domain_, *this, sources, effective_params, &strength_factors,
                grid_conc, cutoff_radius);
}

void GreensFunction::superpose_to_local_grid(
    const std::vector<Vec3>& sources,
    const std::vector<GreensFunctionParams>& params,
    const std::vector<Real>& strength_factors,
    std::vector<Real>& grid_conc, Real cutoff_radius, Int x_begin, Int x_end,
    Int storage_nx, Int halo_width) const {
  require_init();
  assert(strength_factors.size() == sources.size());
  const std::vector<GreensFunctionParams> effective_params =
      resolve_auto_dispatch_params(sources, params);
  superpose_cpu_local(*domain_, *this, sources, effective_params,
                      &strength_factors, grid_conc, cutoff_radius, x_begin,
                      x_end, storage_nx, halo_width);
}

Real GreensFunction::peclet(const Vec3& pos, Real D_eff, Real length_scale) const {
  require_init();
  Vec3 v = adv_->velocity(pos);
  Real U = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
  return (U * length_scale) / D_eff;
}

}  // namespace gutibm
