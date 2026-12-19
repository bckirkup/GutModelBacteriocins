/* -----------------------------------------------------------------------
   GutIBM – Wall-normal Peclet guard, auto-dispatch, and high-Pe_z
   Sturm-Liouville / FVM verification benchmark (Issue #478)
   ----------------------------------------------------------------------- */

#include "advection.h"
#include "chemical_field.h"
#include "domain.h"
#include "error.h"
#include "greens_function.h"
#include "greens_function_gpu.h"
#include "input_parser.h"
#include "neumann_image_series.h"
#include "path_utils.h"
#include "plasmid.h"
#include "qssa_solver.h"
#include "robin_correction_table.h"
#include "simulation.h"
#include "species_names.h"

#ifdef GUTIBM_HDF5
#include <hdf5.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace gutibm;

namespace {

constexpr Real kHeight = 100.0e-6;
constexpr Real kSourceRate = 1.0e-18;
constexpr Real kDecayRate = 5.0e-5;
constexpr Real kRadialTurnover = 5400.0;

void require(bool condition, const std::string& message) {
  if (condition) return;
  std::cerr << "FAIL: " << message << "\n";
  std::exit(1);
}

struct SlabSystem {
  Domain domain;
  AdvectionField adv;
  GreensFunction gf;
};

SlabSystem make_uniform_flow_system(Real flow_z, Real flow_x = 0.0,
                                    Real grid_dx = 5.0e-6) {
  SlabSystem sys;
  DomainConfig dcfg;
  dcfg.lo = {0.0, 0.0, 0.0};
  dcfg.hi = {1.0e-3, 1.0e-3, kHeight};
  dcfg.grid_dx = grid_dx;
  sys.domain.init(dcfg);

  AdvectionConfig acfg;
  acfg.crypts_enabled = false;
  acfg.peristaltic_enabled = false;
  acfg.mucus_thickness = kHeight;
  acfg.profile_alpha = 0.0;
  acfg.distal_length = flow_x == 0.0 ? 0.0 : 1.0e-3;
  acfg.distal_transit_time = flow_x == 0.0 ? 1.0 : acfg.distal_length / flow_x;
  acfg.radial_turnover = flow_z == 0.0
      ? std::numeric_limits<Real>::infinity()
      : kHeight / flow_z;
  sys.adv.init(acfg, sys.domain);
  sys.gf.init(sys.domain, sys.adv);
  return sys;
}

SlabSystem make_profile_flow_system(Real grid_dx = 5.0e-6) {
  SlabSystem sys;
  DomainConfig dcfg;
  dcfg.lo = {0.0, 0.0, 0.0};
  dcfg.hi = {1.0e-3, 1.0e-3, kHeight};
  dcfg.grid_dx = grid_dx;
  sys.domain.init(dcfg);

  AdvectionConfig acfg;
  acfg.crypts_enabled = false;
  acfg.peristaltic_enabled = false;
  acfg.mucus_thickness = kHeight;
  acfg.profile_alpha = 1.5;
  acfg.distal_length = 0.05;
  acfg.distal_transit_time = 43200.0;
  acfg.radial_turnover = kRadialTurnover;
  sys.adv.init(acfg, sys.domain);
  sys.gf.init(sys.domain, sys.adv);
  return sys;
}

GreensFunctionParams make_toxin_params(Real d_free, Real retardation,
                                       bool drift_correction) {
  GreensFunctionParams p;
  p.diff_coeff = d_free;
  p.retardation = retardation;
  p.source_rate = kSourceRate;
  p.decay_rate = kDecayRate;
  p.lumen_transfer_length = robin::kZeroTransferLength;
  p.image_series_relative_tolerance = 1.0e-12;
  p.drift_correction = drift_correction;
  return p;
}

// Converged N-mode Sturm-Liouville eigenfunction expansion for the physical
// sealed slab (-D dC/dz + U_z C = 0 at z = 0 and z = H).
struct SturmLiouvilleQuery {
  Real dx = 0.0;
  Real dy = 0.0;
  Real z_s = 0.0;
  Real z_t = 0.0;
  Real d_eff = 0.0;
  Real decay = 0.0;
  Real ux = 0.0;
  Real uz = 0.0;
  int mode_count = 500;
};

Real sturm_liouville_500_reference(const SturmLiouvilleQuery& q) {
  const Real dx = q.dx;
  const Real dy = q.dy;
  const Real z_s = q.z_s;
  const Real z_t = q.z_t;
  const Real d_eff = q.d_eff;
  const Real decay = q.decay;
  const Real ux = q.ux;
  const Real uz = q.uz;
  const int mode_count = q.mode_count;
  const Real rho = std::hypot(dx, dy);
  const Real a = uz / (2.0 * d_eff);
  const Real kappa0_sq = decay / d_eff + (ux * ux) / (4.0 * d_eff * d_eff);
  const Real kappa_sq = kappa0_sq + a * a;
  const Real kappa0 = std::sqrt(std::max(kappa0_sq, 0.0));
  const Real lateral_rho = std::max(rho, 1.0e-12);
  const Real lat_expo = (ux * dx) / (2.0 * d_eff);
  const Real uz_expo = a * (z_t - z_s);

  Real sum = 0.0;
  if (kappa0 > 0.0) {
    const Real aH = a * kHeight;
    Real z_factor = 0.0;
    if (std::abs(aH) < 1.0e-12) {
      z_factor = std::exp(2.0 * a * z_t) / kHeight;
    } else if (a > 0.0) {
      z_factor = (2.0 * a / (-std::expm1(-2.0 * aH)))
          * std::exp(2.0 * a * (z_t - kHeight));
    } else {
      z_factor = (-2.0 * a / (-std::expm1(2.0 * aH)))
          * std::exp(2.0 * a * z_t);
    }
    const Real arg0 = kappa0 * lateral_rho;
    if (lat_expo - arg0 > -700.0) {
      sum += z_factor * robin::drift_detail::bessel_k0e(arg0)
          * std::exp(lat_expo - arg0);
    }
  }
  for (int n = 1; n <= mode_count; ++n) {
    const Real beta = static_cast<Real>(n) * std::numbers::pi / kHeight;
    const Real kn = std::sqrt(kappa_sq + beta * beta);
    const Real arg = kn * lateral_rho;
    const Real ex = lat_expo + uz_expo - arg;
    if (ex < -700.0) break;
    const Real phi_s = std::cos(beta * z_s) + (a / beta) * std::sin(beta * z_s);
    const Real phi_t = std::cos(beta * z_t) + (a / beta) * std::sin(beta * z_t);
    const Real norm_n = 0.5 * kHeight * (1.0 + (a * a) / (beta * beta));
    sum += phi_s * phi_t * robin::drift_detail::bessel_k0e(arg)
        * std::exp(ex) / norm_n;
  }
  return kSourceRate / (4.0 * std::numbers::pi * d_eff) * (2.0 * sum);
}

// Bernoulli function B(x) = x / (exp(x) - 1) for Scharfetter-Gummel FVM.
Real bernoulli(Real x) {
  if (std::abs(x) < 1.0e-7) {
    return 1.0 - 0.5 * x + x * x / 12.0;
  }
  return x / std::expm1(x);
}

struct CylindricalFvmSolution {
  int nr = 0;
  int nz = 0;
  std::vector<Real> r_center;
  std::vector<Real> z_center;
  std::vector<Real> conc;  // [ir * nz + iz]
  Real max_residual = 0.0;
};

constexpr int kFvmNr = 96;
constexpr int kFvmNz = 64;
constexpr Real kFvmDr0 = 1.0e-6;
constexpr Real kFvmRMax = 2500.0e-6;

struct FvmMesh {
  int nr = 0;
  int nz = 0;
  Real dz = 0.0;
  std::vector<Real> r_face;
  std::vector<Real> r_center;
  std::vector<Real> z_center;
};

struct FvmGeometry {
  std::vector<Real> area_z;
  std::vector<Real> vol;
  std::vector<Real> g_r_lo;
  std::vector<Real> g_r_hi;
};

struct FvmSourceWeights {
  int j_lo = 0;
  int j_hi = 0;
  Real w_lo = 0.0;
  Real w_hi = 0.0;
};

struct BandedSystem {
  int n_unknowns = 0;
  int bw = 0;
  int band_stride = 0;
  std::vector<Real> band;
  std::vector<Real> rhs;
};

Real& band_at(std::vector<Real>& band, int row, int col, int bw, int band_stride) {
  return band[static_cast<size_t>(row) * band_stride
              + static_cast<size_t>(col - row + bw)];
}

Real band_at(const std::vector<Real>& band, int row, int col, int bw,
             int band_stride) {
  return band[static_cast<size_t>(row) * band_stride
              + static_cast<size_t>(col - row + bw)];
}

FvmMesh build_fvm_mesh() {
  FvmMesh mesh;
  mesh.nr = kFvmNr;
  mesh.nz = kFvmNz;
  mesh.dz = kHeight / static_cast<Real>(kFvmNz);
  const Real growth =
      std::pow(kFvmRMax / kFvmDr0, 1.0 / static_cast<Real>(kFvmNr - 1));
  std::vector r_face(static_cast<size_t>(kFvmNr + 1), 0.0);
  for (int i = 1; i <= kFvmNr; ++i) {
    r_face[static_cast<size_t>(i)] =
        kFvmDr0 * (std::pow(growth, static_cast<Real>(i)) - 1.0) / (growth - 1.0);
  }
  const Real scale_r = kFvmRMax / r_face.back();
  for (Real& rf : r_face) rf *= scale_r;
  mesh.r_face = std::move(r_face);
  mesh.r_center.resize(static_cast<size_t>(kFvmNr));
  mesh.z_center.resize(static_cast<size_t>(kFvmNz));
  for (int i = 0; i < kFvmNr; ++i) {
    mesh.r_center[static_cast<size_t>(i)] =
        0.5 * (mesh.r_face[static_cast<size_t>(i)]
               + mesh.r_face[static_cast<size_t>(i + 1)]);
  }
  for (int j = 0; j < kFvmNz; ++j) {
    mesh.z_center[static_cast<size_t>(j)] =
        (static_cast<Real>(j) + 0.5) * mesh.dz;
  }
  return mesh;
}

FvmGeometry compute_fvm_geometry(const FvmMesh& mesh, Real d_eff) {
  FvmGeometry geom;
  geom.area_z.assign(static_cast<size_t>(mesh.nr), 0.0);
  geom.vol.assign(static_cast<size_t>(mesh.nr), 0.0);
  std::vector g_r_lo(static_cast<size_t>(mesh.nr), 0.0);
  std::vector g_r_hi(static_cast<size_t>(mesh.nr), 0.0);
  for (int i = 0; i < mesh.nr; ++i) {
    const Real r_lo = mesh.r_face[static_cast<size_t>(i)];
    const Real r_hi = mesh.r_face[static_cast<size_t>(i + 1)];
    geom.area_z[static_cast<size_t>(i)] =
        std::numbers::pi * (r_hi * r_hi - r_lo * r_lo);
    geom.vol[static_cast<size_t>(i)] =
        geom.area_z[static_cast<size_t>(i)] * mesh.dz;
    if (i > 0) {
      const Real dr_lo = mesh.r_center[static_cast<size_t>(i)]
          - mesh.r_center[static_cast<size_t>(i - 1)];
      g_r_lo[static_cast<size_t>(i)] =
          2.0 * std::numbers::pi * r_lo * mesh.dz * d_eff / dr_lo;
    }
    const Real dr_hi = (i + 1 < mesh.nr)
        ? (mesh.r_center[static_cast<size_t>(i + 1)]
           - mesh.r_center[static_cast<size_t>(i)])
        : (r_hi - mesh.r_center[static_cast<size_t>(i)]);
    g_r_hi[static_cast<size_t>(i)] =
        2.0 * std::numbers::pi * r_hi * mesh.dz * d_eff / dr_hi;
  }
  geom.g_r_lo = std::move(g_r_lo);
  geom.g_r_hi = std::move(g_r_hi);
  return geom;
}

FvmSourceWeights fvm_source_weights(Real z_source, Real dz, int nz) {
  const Real z_idx_f = z_source / dz - 0.5;
  FvmSourceWeights w;
  w.j_lo = std::clamp(static_cast<int>(std::floor(z_idx_f)), 0, nz - 1);
  w.j_hi = std::min(w.j_lo + 1, nz - 1);
  w.w_hi = std::clamp(z_idx_f - static_cast<Real>(w.j_lo), 0.0, 1.0);
  w.w_lo = 1.0 - w.w_hi;
  return w;
}

void inject_fvm_source(std::vector<Real>& rhs, int row, int i, int j,
                       const FvmSourceWeights& w) {
  if (i != 0) return;
  if (j == w.j_lo) rhs[static_cast<size_t>(row)] += kSourceRate * w.w_lo;
  if (j == w.j_hi && w.j_hi != w.j_lo) {
    rhs[static_cast<size_t>(row)] += kSourceRate * w.w_hi;
  }
}

BandedSystem assemble_fvm_band(const FvmMesh& mesh, const FvmGeometry& geom,
                               Real decay, Real flow_z, Real d_eff,
                               Real z_source) {
  const Real cell_pe = flow_z * mesh.dz / d_eff;
  const Real sg_up = (d_eff / mesh.dz) * bernoulli(-cell_pe);
  const Real sg_dn = (d_eff / mesh.dz) * bernoulli(cell_pe);
  const FvmSourceWeights src_w = fvm_source_weights(z_source, mesh.dz, mesh.nz);

  BandedSystem sys;
  sys.n_unknowns = mesh.nr * mesh.nz;
  sys.bw = mesh.nz;
  sys.band_stride = 2 * sys.bw + 1;
  std::vector band(static_cast<size_t>(sys.n_unknowns) * sys.band_stride, 0.0);
  std::vector rhs(static_cast<size_t>(sys.n_unknowns), 0.0);

  for (int i = 0; i < mesh.nr; ++i) {
    const Real az = geom.area_z[static_cast<size_t>(i)];
    const Real v = geom.vol[static_cast<size_t>(i)];
    const Real glo = geom.g_r_lo[static_cast<size_t>(i)];
    const Real ghi = geom.g_r_hi[static_cast<size_t>(i)];
    for (int j = 0; j < mesh.nz; ++j) {
      const int row = i * mesh.nz + j;
      Real diag = decay * v + glo + ghi;
      if (i > 0) {
        band_at(band, row, (i - 1) * mesh.nz + j, sys.bw, sys.band_stride) = -glo;
      }
      if (i + 1 < mesh.nr) {
        band_at(band, row, (i + 1) * mesh.nz + j, sys.bw, sys.band_stride) = -ghi;
      }
      if (j > 0) {
        diag += az * sg_dn;
        band_at(band, row, i * mesh.nz + (j - 1), sys.bw, sys.band_stride) =
            -az * sg_up;
      }
      if (j + 1 < mesh.nz) {
        diag += az * sg_up;
        band_at(band, row, i * mesh.nz + (j + 1), sys.bw, sys.band_stride) =
            -az * sg_dn;
      }
      band_at(band, row, row, sys.bw, sys.band_stride) = diag;
      inject_fvm_source(rhs, row, i, j, src_w);
    }
  }
  sys.band = std::move(band);
  sys.rhs = std::move(rhs);
  return sys;
}

std::vector<Real> solve_banded_lu(BandedSystem sys) {
  std::vector<Real> factor = sys.band;
  for (int k = 0; k < sys.n_unknowns; ++k) {
    const Real pivot = band_at(factor, k, k, sys.bw, sys.band_stride);
    const int i_end = std::min(sys.n_unknowns, k + sys.bw + 1);
    const int j_end = std::min(sys.n_unknowns, k + sys.bw + 1);
    for (int r = k + 1; r < i_end; ++r) {
      const Real mult = band_at(factor, r, k, sys.bw, sys.band_stride) / pivot;
      if (mult == 0.0) continue;
      band_at(factor, r, k, sys.bw, sys.band_stride) = 0.0;
      for (int c = k + 1; c < j_end; ++c) {
        band_at(factor, r, c, sys.bw, sys.band_stride) -=
            mult * band_at(factor, k, c, sys.bw, sys.band_stride);
      }
      sys.rhs[static_cast<size_t>(r)] -=
          mult * sys.rhs[static_cast<size_t>(k)];
    }
  }

  std::vector conc(static_cast<size_t>(sys.n_unknowns), 0.0);
  for (int r = sys.n_unknowns - 1; r >= 0; --r) {
    Real sum = sys.rhs[static_cast<size_t>(r)];
    const int c_end = std::min(sys.n_unknowns, r + sys.bw + 1);
    for (int c = r + 1; c < c_end; ++c) {
      sum -= band_at(factor, r, c, sys.bw, sys.band_stride)
          * conc[static_cast<size_t>(c)];
    }
    conc[static_cast<size_t>(r)] =
        sum / band_at(factor, r, r, sys.bw, sys.band_stride);
  }
  return conc;
}

Real fvm_max_residual(const BandedSystem& sys, const std::vector<Real>& conc) {
  Real max_res = 0.0;
  for (int r = 0; r < sys.n_unknowns; ++r) {
    Real lhs = 0.0;
    const int c_begin = std::max(0, r - sys.bw);
    const int c_end = std::min(sys.n_unknowns, r + sys.bw + 1);
    for (int c = c_begin; c < c_end; ++c) {
      lhs += band_at(sys.band, r, c, sys.bw, sys.band_stride)
          * conc[static_cast<size_t>(c)];
    }
    max_res = std::max(max_res, std::abs(lhs - sys.rhs[static_cast<size_t>(r)]));
  }
  return max_res / kSourceRate;
}

// Independent fine-grid steady-state axisymmetric cylindrical (r, z) FVM PDE
// solver for:
//   -D * (1/r) d/dr(r dC/dr) + d/dz(-D dC/dz + U_z C) + lambda C = Q delta
// with exact Scharfetter-Gummel zero-total-flux walls J_z(0) = J_z(H) = 0.
CylindricalFvmSolution solve_axisymmetric_fvm(Real z_source, Real d_eff,
                                              Real decay, Real flow_z) {
  const FvmMesh mesh = build_fvm_mesh();
  const FvmGeometry geom = compute_fvm_geometry(mesh, d_eff);
  const BandedSystem sys =
      assemble_fvm_band(mesh, geom, decay, flow_z, d_eff, z_source);

  CylindricalFvmSolution sol;
  sol.nr = mesh.nr;
  sol.nz = mesh.nz;
  sol.r_center = mesh.r_center;
  sol.z_center = mesh.z_center;
  sol.conc = solve_banded_lu(sys);
  sol.max_residual = fvm_max_residual(sys, sol.conc);
  return sol;
}

Real relative_l2_error(const std::vector<Real>& actual,
                       const std::vector<Real>& reference) {
  Real num_sq = 0.0;
  Real den_sq = 0.0;
  for (size_t i = 0; i < actual.size(); ++i) {
    const Real diff = actual[i] - reference[i];
    num_sq += diff * diff;
    den_sq += reference[i] * reference[i];
  }
  return std::sqrt(num_sq / std::max(den_sq, 1.0e-300));
}

struct ToxinCase {
  const char* name;
  Real d_free;
  Real retardation;
  Real flow_z;
};

struct SlSamples {
  std::vector<Real> gf_int;
  std::vector<Real> sl_int;
  std::vector<Real> gf_wall;
  std::vector<Real> sl_wall;
  std::vector<Real> leg_wall;
};

struct FvmSamples {
  std::vector<Real> gf_int;
  std::vector<Real> ref_int;
  std::vector<Real> gf_wall;
  std::vector<Real> ref_wall;
};

struct CaseL2Totals {
  Real sl_int = 0.0;
  Real sl_wall = 0.0;
  Real leg_wall = 0.0;
  Real fvm_int = 0.0;
  Real fvm_wall = 0.0;
  Real flux = 0.0;
};

struct SourceEvalContext {
  const SlabSystem& sys;
  const ToxinCase& tc;
  Real d_eff = 0.0;
  Real pe_z = 0.0;
  const GreensFunctionParams& params;
  const GreensFunctionParams& legacy_params;
};

void collect_sl_sample(const SourceEvalContext& ctx, const Vec3& src, Real rho,
                       Real zf, Real z_s, SlSamples& samples) {
  const Real z_t = zf * kHeight;
  const Vec3 tgt = {src[0] + rho, src[1], z_t};
  const Real actual = ctx.sys.gf.concentration_bounded(src, tgt, ctx.params);
  const Real ref = sturm_liouville_500_reference(
      {rho, 0.0, z_s, z_t, ctx.d_eff, kDecayRate, 0.0, ctx.tc.flow_z, 500});
  require(std::isfinite(actual) && actual >= 0.0,
          std::format("non-finite or negative drift concentration for {}",
                      ctx.tc.name));
  if (zf == 0.0 || zf == 1.0) {
    samples.gf_wall.push_back(actual);
    samples.sl_wall.push_back(ref);
    samples.leg_wall.push_back(
        ctx.sys.gf.concentration_bounded(src, tgt, ctx.legacy_params));
    return;
  }
  samples.gf_int.push_back(actual);
  samples.sl_int.push_back(ref);
}

SlSamples collect_sl_samples(const SourceEvalContext& ctx, const Vec3& src,
                             Real z_s) {
  const std::array<Real, 5> sl_radii = {5.0e-6, 12.0e-6, 25.0e-6, 60.0e-6, 120.0e-6};
  const std::array<Real, 5> sl_z_fracs = {0.0, 0.25, 0.50, 0.75, 1.0};
  SlSamples samples;
  for (const Real rho : sl_radii) {
    for (const Real zf : sl_z_fracs) {
      collect_sl_sample(ctx, src, rho, zf, z_s, samples);
    }
  }
  return samples;
}

void collect_fvm_row(const SlabSystem& sys, const Vec3& src,
                     const CylindricalFvmSolution& fvm, int i,
                     const GreensFunctionParams& params, FvmSamples& samples) {
  const Real rho = fvm.r_center[static_cast<size_t>(i)];
  // Exclude r < 12 um (point-source discretization zone) and far outer BC.
  if (rho < 12.0e-6 || rho > 200.0e-6) return;
  for (int j = 0; j < fvm.nz; ++j) {
    const Real z_t = fvm.z_center[static_cast<size_t>(j)];
    const Real ref = fvm.conc[static_cast<size_t>(i * fvm.nz + j)];
    const Real actual = sys.gf.concentration_bounded(
        src, {src[0] + rho, src[1], z_t}, params);
    if (j == 0 || j == fvm.nz - 1) {
      samples.gf_wall.push_back(actual);
      samples.ref_wall.push_back(ref);
    } else {
      samples.gf_int.push_back(actual);
      samples.ref_int.push_back(ref);
    }
  }
}

FvmSamples collect_fvm_samples(const SlabSystem& sys, const Vec3& src,
                              const CylindricalFvmSolution& fvm,
                              const GreensFunctionParams& params) {
  FvmSamples samples;
  for (int i = 0; i < fvm.nr; ++i) {
    collect_fvm_row(sys, src, fvm, i, params, samples);
  }
  return samples;
}

Real wall_one_sided_dcdz(const std::array<Real, 5>& vals, int wall, Real h_fd) {
  if (wall == 0) {
    return (-25.0 * vals[0] + 48.0 * vals[1] - 36.0 * vals[2]
            + 16.0 * vals[3] - 3.0 * vals[4]) / (12.0 * h_fd);
  }
  return (25.0 * vals[0] - 48.0 * vals[1] + 36.0 * vals[2]
          - 16.0 * vals[3] + 3.0 * vals[4]) / (12.0 * h_fd);
}

Real check_wall_flux_at(const SourceEvalContext& ctx, const Vec3& src, Real rho,
                        int wall, Real h_fd, Real z_s) {
  const Real zw = wall == 0 ? 0.0 : kHeight;
  std::array<Real, 5> vals{};
  for (int k = 0; k < 5; ++k) {
    const Real z = wall == 0 ? zw + k * h_fd : zw - k * h_fd;
    vals[static_cast<size_t>(k)] = ctx.sys.gf.concentration_bounded(
        src, {src[0] + rho, src[1], z}, ctx.params);
  }
  const Real dcdz = wall_one_sided_dcdz(vals, wall, h_fd);
  const Real jz = -ctx.d_eff * dcdz + ctx.tc.flow_z * vals[0];
  const Real flux_ref = kSourceRate / (kHeight * kHeight);
  const Real norm_jz = std::abs(jz) / flux_ref;
  if (!(norm_jz <= 1.0e-8)) {
    std::cerr << "FAIL: wall flux conservation violated for "
              << ctx.tc.name << " (z_s=" << z_s << ", rho=" << rho
              << ", wall=" << wall << ", |J_z|/(Q/A)=" << norm_jz
              << ")\n";
    std::exit(1);
  }
  return norm_jz;
}

Real max_wall_flux_norm(const SourceEvalContext& ctx, const Vec3& src,
                        Real z_s) {
  const Real h_fd = 5.0e-9;
  Real case_flux = 0.0;
  for (const Real rho : {0.0, 10.0e-6, 40.0e-6}) {
    for (const int wall : {0, 1}) {
      case_flux = std::max(
          case_flux, check_wall_flux_at(ctx, src, rho, wall, h_fd, z_s));
    }
  }
  return case_flux;
}

void evaluate_source_height(const SourceEvalContext& ctx, Real z_s,
                            CaseL2Totals& totals) {
  const Vec3 src = {500.0e-6, 500.0e-6, z_s};
  const SlSamples sl = collect_sl_samples(ctx, src, z_s);
  const Real sl_int_l2 = relative_l2_error(sl.gf_int, sl.sl_int);
  const Real sl_wall_l2 = relative_l2_error(sl.gf_wall, sl.sl_wall);
  const Real leg_wall_l2 = relative_l2_error(sl.leg_wall, sl.sl_wall);
  totals.sl_int = std::max(totals.sl_int, sl_int_l2);
  totals.sl_wall = std::max(totals.sl_wall, sl_wall_l2);
  totals.leg_wall = std::max(totals.leg_wall, leg_wall_l2);
  require(sl_int_l2 <= 1.0e-2 && sl_wall_l2 <= 1.0e-2,
          std::format("Sturm-Liouville L2 exceeded 1% for {} (int={}, wall={})",
                      ctx.tc.name, sl_int_l2, sl_wall_l2));
  if (ctx.pe_z > 0.5) {
    require(leg_wall_l2 > 0.10,
            std::format("legacy ColE1 wall L2 unexpectedly small: {}",
                        leg_wall_l2));
  }

  const CylindricalFvmSolution fvm =
      solve_axisymmetric_fvm(z_s, ctx.d_eff, kDecayRate, ctx.tc.flow_z);
  require(fvm.max_residual < 1.0e-9,
          std::format("FVM solver failed to converge for {} (res={})",
                      ctx.tc.name, fvm.max_residual));
  const FvmSamples fvm_samples =
      collect_fvm_samples(ctx.sys, src, fvm, ctx.params);
  const Real fvm_int_l2 =
      relative_l2_error(fvm_samples.gf_int, fvm_samples.ref_int);
  const Real fvm_wall_l2 =
      relative_l2_error(fvm_samples.gf_wall, fvm_samples.ref_wall);
  totals.fvm_int = std::max(totals.fvm_int, fvm_int_l2);
  totals.fvm_wall = std::max(totals.fvm_wall, fvm_wall_l2);
  require(fvm_int_l2 <= 1.0e-2 && fvm_wall_l2 <= 1.0e-2,
          std::format("FVM L2 exceeded 1% for {} (int={}, wall={})",
                      ctx.tc.name, fvm_int_l2, fvm_wall_l2));
  totals.flux = std::max(totals.flux, max_wall_flux_norm(ctx, src, z_s));
}

// 1. Benchmark ColE1 (R=50.2) and ColE2 (R=1.2, 2.04) across near-epithelium,
// mid-depth, and near-lumen point sources against BOTH a 500-mode Sturm-Liouville
// expansion AND an independent fine-grid axisymmetric FVM PDE solver.
void test_cole1_and_cole2_against_sl_and_fvm() {
  const Real uz_mid = (kHeight / kRadialTurnover) * std::pow(0.5, 1.5);
  const Real uz_lumen = kHeight / kRadialTurnover;
  const std::array<ToxinCase, 4> cases = {{
      {"ColE1_mid_Pe0.822", 4.0e-11, 50.2, uz_mid},
      {"ColE1_lumen_Pe2.325", 4.0e-11, 50.2, uz_lumen},
      {"ColE2_R2.04_lumen", 3.5e-11, 2.04, uz_lumen},
      {"ColE2_R1.2_lumen", 3.5e-11, 1.2, uz_lumen},
  }};
  const std::array<Real, 3> source_heights = {0.1 * kHeight, 0.5 * kHeight, 0.9 * kHeight};

  for (const auto& tc : cases) {
    const Real d_eff = tc.d_free / tc.retardation;
    const Real pe_z = neumann::wall_normal_peclet(tc.flow_z, kHeight, d_eff);
    auto sys = make_uniform_flow_system(tc.flow_z, 0.0);
    const auto params = make_toxin_params(tc.d_free, tc.retardation, true);
    const auto legacy_params = make_toxin_params(tc.d_free, tc.retardation, false);
    const SourceEvalContext ctx{sys, tc, d_eff, pe_z, params, legacy_params};
    CaseL2Totals totals;
    for (const Real z_s : source_heights) {
      evaluate_source_height(ctx, z_s, totals);
    }
    require(sys.gf.negative_field_count() == 0,
            std::format("negative drift concentration detected for {}", tc.name));
    std::cout << "  " << tc.name << " (Pe_z=" << pe_z
              << "): legacy_wall_L2=" << totals.leg_wall
              << ", SL int/wall L2=" << totals.sl_int << "/" << totals.sl_wall
              << ", FVM int/wall L2=" << totals.fvm_int << "/" << totals.fvm_wall
              << ", max |J_z|/(Q/A)=" << totals.flux << "\n";
  }
  std::cout << "  test_cole1_and_cole2_against_sl_and_fvm: PASSED\n";
}

// 2. Verify 3D lateral flow (distal U_x != 0 + wall-normal U_z != 0) upstream,
// transverse, and downstream against 500-mode Sturm-Liouville and wall flux.
void test_3d_anisotropic_distal_and_wall_normal_flow() {
  const Real uz_mid = (kHeight / kRadialTurnover) * std::pow(0.5, 1.5);
  const Real ux_mid = (0.05 / 43200.0) * std::pow(0.5, 1.5);
  auto sys = make_uniform_flow_system(uz_mid, ux_mid);
  const auto params = make_toxin_params(4.0e-11, 50.2, true);
  const Real d_eff = 4.0e-11 / 50.2;
  const Vec3 src = {500.0e-6, 500.0e-6, 0.5 * kHeight};

  const std::array<std::pair<Real, Real>, 5> offsets = {{
      {15.0e-6, 0.0}, {-15.0e-6, 0.0}, {0.0, 15.0e-6},
      {40.0e-6, 10.0e-6}, {-5.0e-6, 20.0e-6},
  }};
  const Real h_fd = 1.0e-8;
  Real worst_bc_res = 0.0;
  for (const auto& [dx, dy] : offsets) {
    const Real c_down = sys.gf.concentration_bounded(
        src, {src[0] + std::abs(dx) + 10.0e-6, src[1] + dy, 0.5 * kHeight},
        params);
    const Real c_up = sys.gf.concentration_bounded(
        src, {src[0] - std::abs(dx) - 10.0e-6, src[1] + dy, 0.5 * kHeight},
        params);
    require(c_down > c_up && c_up >= 0.0,
            "downstream concentration must exceed upstream under U_x > 0");

    for (const int wall : {0, 1}) {
      const Real zw = wall == 0 ? 0.0 : kHeight;
      std::array<Real, 4> vals{};
      for (int k = 0; k < 4; ++k) {
        const Real z = wall == 0 ? zw + k * h_fd : zw - k * h_fd;
        vals[static_cast<size_t>(k)] = sys.gf.concentration_bounded(
            src, {src[0] + dx, src[1] + dy, z}, params);
      }
      if (vals[0] < 1.0e-250) continue;
      const Real dcdz = wall == 0
          ? (-11.0 * vals[0] + 18.0 * vals[1] - 9.0 * vals[2] + 2.0 * vals[3])
              / (6.0 * h_fd)
          : (11.0 * vals[0] - 18.0 * vals[1] + 9.0 * vals[2] - 2.0 * vals[3])
              / (6.0 * h_fd);
      const Real jz = -d_eff * dcdz + uz_mid * vals[0];
      const Real scale = std::abs(d_eff * dcdz) + std::abs(uz_mid * vals[0])
          + d_eff * vals[0] / kHeight;
      worst_bc_res = std::max(worst_bc_res, std::abs(jz) / scale);
    }
  }
  require(worst_bc_res <= 1.0e-6,
          std::format("3D anisotropic wall-flux residual exceeded 1e-6: {}",
                      worst_bc_res));
  std::cout << "  test_3d_anisotropic_distal_and_wall_normal_flow: PASSED "
               "(max relative wall residual=" << worst_bc_res << ")\n";
}

// 3. Verify runtime Peclet guard behavior: Pe_z <= 0.05 vs Pe_z > 0.05 under
// "auto", "warn", "error", "allow", graded thresholds, and zero-flow control.
void test_runtime_peclet_guard_and_auto_dispatch() {
  auto sys = make_profile_flow_system();

  // Mid-depth ColE1: Pe_z = 0.822 > 0.05; mid-depth ColE2 (R=1.2): Pe_z = 0.022 <= 0.05.
  const Vec3 mid_pos = {500.0e-6, 500.0e-6, 0.5 * kHeight};
  const Vec3 lumen_pos = {500.0e-6, 500.0e-6, 0.9 * kHeight};
  const Vec3 mid_flow = sys.adv.velocity(mid_pos);
  const Real pe_cole1_mid = neumann::wall_normal_peclet(
      mid_flow[2], kHeight, 4.0e-11 / 50.2);
  const Real pe_cole2_mid = neumann::wall_normal_peclet(
      mid_flow[2], kHeight, 3.5e-11 / 1.2);
  require(pe_cole1_mid > 0.8 && pe_cole1_mid < 0.85,
          "unexpected ColE1 mid-depth Pe_z");
  require(pe_cole2_mid > 0.01 && pe_cole2_mid < 0.03,
          "unexpected ColE2 (R=1.2) mid-depth Pe_z");

  // (a) QSSASolver::init policy matrix for ColE1 (Pe_z = 0.822) vs threshold.
  ChemicalSpec spec;
  spec.name = species::BACTERIOCIN_BTUB;
  spec.diff_coeff = 4.0e-11;
  spec.retardation = 50.2;
  spec.decay_rate = kDecayRate;
  const std::vector<ChemicalSpec> cole1_chem = {spec};
  const RuntimeDriftEnvelopeBasis cole1_basis{"ColE1", 4.0e-11 / 50.2};

  // "error" fails closed when Pe_z > threshold, and passes when threshold > Pe_z.
  {
    QSSAConfig cfg;
    cfg.low_screening_policy = "allow";
    cfg.drift_envelope_policy = "error";
    cfg.peclet_z_threshold = 0.05;
    bool threw = false;
    try {
      QSSASolver qssa;
      qssa.init(cfg, sys.domain, sys.adv, false, &cole1_chem, &cole1_basis);
    } catch (const Error& err) {
      const std::string_view msg(err.what());
      threw = msg.find("ColE1") != std::string_view::npos
          && msg.find("Pe_z=") != std::string_view::npos;
    }
    require(threw, "drift_envelope_policy=error did not fail closed naming ColE1 and Pe_z");

    cfg.peclet_z_threshold = 2.0;
    QSSASolver qssa_high_thresh;
    qssa_high_thresh.init(cfg, sys.domain, sys.adv, false, &cole1_chem,
                          &cole1_basis);
  }

  // "auto" and "warn" and "allow" all initialize without throwing.
  for (const char* policy : {"auto", "warn", "allow"}) {
    QSSAConfig cfg;
    cfg.low_screening_policy = "allow";
    cfg.drift_envelope_policy = policy;
    cfg.peclet_z_threshold = 0.05;
    QSSASolver qssa;
    qssa.init(cfg, sys.domain, sys.adv, false, &cole1_chem, &cole1_basis);
  }

  // (b) Per-source auto-dispatch: graded sweep over threshold [0.01, 0.05, 1.0]
  // with mixed sources: ColE1@0.5H (Pe=0.822), ColE2_R1.2@0.5H (Pe=0.022),
  // ColE2_R2.04@0.9H (Pe=0.092).
  const std::vector<Vec3> mixed_sources = {mid_pos, mid_pos, lumen_pos};
  std::vector mixed_params = {
      make_toxin_params(4.0e-11, 50.2, false),
      make_toxin_params(3.5e-11, 1.2, false),
      make_toxin_params(3.5e-11, 2.04, false),
  };
  for (auto& p : mixed_params) {
    p.drift_auto_dispatch = true;
  }

  const std::array<std::pair<Real, uint64_t>, 3> threshold_expected = {{
      {0.01, 3ULL},   // all 3 exceed 0.01
      {0.05, 2ULL},   // ColE1@0.5H (0.822) and ColE2@0.9H (0.092) exceed 0.05
      {1.00, 0ULL},   // none exceed 1.0
  }};
  for (const auto& [thresh, expected_dispatched] : threshold_expected) {
    sys.gf.reset_low_screening_diagnostics();
    for (auto& p : mixed_params) p.peclet_z_threshold = thresh;
    std::vector<Real> grid;
    sys.gf.superpose_to_grid(mixed_sources, mixed_params, grid, 30.0e-6);
    require(sys.gf.peclet_auto_dispatched_sources() == expected_dispatched,
            std::format("threshold={} expected {} auto-dispatched sources, got {}",
                        thresh, expected_dispatched,
                        sys.gf.peclet_auto_dispatched_sources()));
    if (expected_dispatched > 0) {
      require(sys.gf.drift_modal_evaluations() > 0,
              "auto-dispatched sources did not record drift_modal_evaluations");
    } else {
      require(sys.gf.drift_modal_evaluations() == 0,
              "zero auto-dispatched sources should have zero drift_modal_evaluations");
    }
  }

  // (c) Negative control: U_z = 0 never auto-dispatches even with threshold = 0.0.
  auto zero_uz_sys = make_uniform_flow_system(0.0, 1.0e-6);
  for (auto& p : mixed_params) {
    p.peclet_z_threshold = 0.0;
    p.drift_auto_dispatch = true;
  }
  std::vector<Real> zero_grid;
  zero_uz_sys.gf.superpose_to_grid(mixed_sources, mixed_params, zero_grid, 30.0e-6);
  require(zero_uz_sys.gf.peclet_auto_dispatched_sources() == 0,
          "U_z=0 negative control unexpectedly auto-dispatched");
  require(zero_uz_sys.gf.drift_modal_evaluations() == 0,
          "U_z=0 negative control unexpectedly ran modal drift evaluations");

  // (d) Verify robin_host_fallback_sources returns empty for sealed drift-corrected
  // sources (native GPU eligibility, zero forced host fallback).
  std::vector sealed_drift_params = {
      make_toxin_params(4.0e-11, 50.2, true),
      make_toxin_params(3.5e-11, 2.04, true),
  };
  const std::vector<Vec3> sealed_sources = {
      {500.0e-6, 500.0e-6, 2.0e-6},
      {500.0e-6, 500.0e-6, 98.0e-6},
  };
  const auto fallback = robin_host_fallback_sources(
      sys.domain, sealed_sources, sealed_drift_params);
  require(fallback.empty(),
          "sealed drift-corrected sources must not fall back to host on GPU");

  std::cout << "  test_runtime_peclet_guard_and_auto_dispatch: PASSED\n";
}

// 4. End-to-end Simulation + HDF5 /run_provenance/ verification under
// qssa.drift_envelope_policy=auto and finite lumen_transfer_length Robin BC.
void test_end_to_end_auto_dispatch_and_provenance() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.time.total_time = 600.0;
  cfg.time.bio_dt = 60.0;
  cfg.time.output_interval = 600.0;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {80.0e-6, 80.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 10.0e-6;
  cfg.advection.mucus_thickness = 100.0e-6;
  cfg.advection.radial_turnover = kRadialTurnover;
  cfg.advection.distal_length = 0.05;
  cfg.advection.distal_transit_time = 43200.0;
  cfg.qssa.toxin_cutoff = 40.0e-6;
  cfg.qssa.drift_envelope_policy = "auto";
  cfg.qssa.peclet_z_threshold = 0.05;
  cfg.qssa.drift_correction = false;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.0;
  cfg.fixes.bacteriocin.sos_basal_rate = 1.0;  // force rapid ColE1 SOS induction
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain producer;
  producer.type = 1;
  producer.count = 6;
  producer.mu_max = 5.0e-4;
  producer.plasmids = {"ColE1"};
  cfg.initial_strains.push_back(producer);
  SimulationConfig::InitialStrain bystander;
  bystander.type = 2;
  bystander.count = 6;
  bystander.mu_max = 5.0e-4;
  bystander.receptor_expression["BtuB"] = 0.0;  // resistant bystander keeps run alive
  cfg.initial_strains.push_back(bystander);
  cfg.initial_population.placement = "z_slab";
  cfg.initial_population.z_min = 45.0e-6;
  cfg.initial_population.z_max = 55.0e-6;
  cfg.seed = 123;

#ifdef GUTIBM_HDF5
  const std::string h5_path = resolve_test_h5_path(
      "GUTIBM_TEST_WALL_NORMAL_PECLET_H5", "wall_normal_peclet_provenance");
  cfg.hdf5.enabled = true;
  cfg.hdf5.filename = h5_path;
#else
  cfg.hdf5.enabled = false;
#endif

  Simulation sim;
  sim.init(cfg);
  sim.run();

  require(sim.neumann_peclet_auto_dispatched_sources() > 0,
          "ColE1 auto-dispatch simulation recorded 0 peclet_auto_dispatched_sources");
  require(sim.neumann_drift_modal_evaluations() > 0,
          "ColE1 auto-dispatch simulation recorded 0 drift_modal_evaluations");
  require(sim.neumann_negative_field_count() == 0,
          "ColE1 auto-dispatch simulation recorded negative toxin concentration");

#ifdef GUTIBM_HDF5
  hid_t file = H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  require(file >= 0, "failed to open provenance HDF5 file");
  auto read_u64 = [file](const char* path) {
    unsigned long long value = 0;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    require(dset >= 0, std::string("missing HDF5 dataset ") + path);
    const herr_t st = H5Dread(dset, H5T_NATIVE_ULLONG, H5S_ALL, H5S_ALL,
                              H5P_DEFAULT, &value);
    H5Dclose(dset);
    require(st >= 0, std::string("failed reading HDF5 dataset ") + path);
    return static_cast<uint64_t>(value);
  };
  const uint64_t h5_modal = read_u64("run_provenance/drift_modal_evaluations");
  const uint64_t h5_dispatched =
      read_u64("run_provenance/peclet_auto_dispatched_sources");
  H5Fclose(file);
  std::remove(h5_path.c_str());
  require(h5_modal == sim.neumann_drift_modal_evaluations() && h5_modal > 0,
          "HDF5 drift_modal_evaluations mismatch");
  require(h5_dispatched == sim.neumann_peclet_auto_dispatched_sources()
              && h5_dispatched > 0,
          "HDF5 peclet_auto_dispatched_sources mismatch");
#endif

  // Also check finite lumen_transfer_length compatibility under auto-dispatch.
  auto robin_sys = make_uniform_flow_system(
      (kHeight / kRadialTurnover) * std::pow(0.5, 1.5), 0.0);
  auto robin_params = make_toxin_params(4.0e-11, 50.2, false);
  robin_params.drift_auto_dispatch = true;
  robin_params.lumen_transfer_length = 100.0e-6;
  const Vec3 src = {500.0e-6, 500.0e-6, 0.5 * kHeight};
  const Real c_robin = robin_sys.gf.concentration_bounded(
      src, {520.0e-6, 500.0e-6, 0.9 * kHeight}, robin_params);
  auto sealed_params = robin_params;
  sealed_params.lumen_transfer_length = robin::kZeroTransferLength;
  const Real c_sealed = robin_sys.gf.concentration_bounded(
      src, {520.0e-6, 500.0e-6, 0.9 * kHeight}, sealed_params);
  require(std::isfinite(c_robin) && c_robin > 0.0 && c_robin < c_sealed,
          "finite lumen_transfer_length under drift auto-dispatch did not reduce near-lumen field");

  std::cout << "  test_end_to_end_auto_dispatch_and_provenance: PASSED "
               "(dispatched=" << sim.neumann_peclet_auto_dispatched_sources()
            << ", modal_evals=" << sim.neumann_drift_modal_evaluations()
            << ")\n";
}

// 5. Config parser validation for qssa.drift_envelope_policy=auto and
// qssa.peclet_z_threshold.
void test_config_parser_peclet_keys() {
  SimulationConfig cfg = InputParser::default_config();
  require(InputParser::apply_flat_key(cfg, "qssa.drift_envelope_policy", "auto"),
          "failed to parse qssa.drift_envelope_policy=auto");
  require(cfg.qssa.drift_envelope_policy == "auto",
          "qssa.drift_envelope_policy did not store 'auto'");
  require(InputParser::apply_flat_key(cfg, "qssa.peclet_z_threshold", "0.025"),
          "failed to parse qssa.peclet_z_threshold");
  require(std::abs(cfg.qssa.peclet_z_threshold - 0.025) < 1.0e-15,
          "qssa.peclet_z_threshold value mismatch");

  bool rejected_neg = false;
  try {
    InputParser::apply_flat_key(cfg, "qssa.peclet_z_threshold", "-0.1");
  } catch (const ConfigError&) {
    rejected_neg = true;
  }
  require(rejected_neg, "negative qssa.peclet_z_threshold was not rejected");

  bool rejected_policy = false;
  try {
    InputParser::apply_flat_key(cfg, "qssa.drift_envelope_policy", "invalid");
  } catch (const ConfigError&) {
    rejected_policy = true;
  }
  require(rejected_policy, "invalid qssa.drift_envelope_policy was not rejected");

  std::cout << "  test_config_parser_peclet_keys: PASSED\n";
}

}  // namespace

int main() {
  std::cout << "=== Wall-Normal Peclet Guard & High-Pe_z Kernel Tests (#478) ===\n";
  test_config_parser_peclet_keys();
  test_cole1_and_cole2_against_sl_and_fvm();
  test_3d_anisotropic_distal_and_wall_normal_flow();
  test_runtime_peclet_guard_and_auto_dispatch();
  test_end_to_end_auto_dispatch_and_provenance();
  std::cout << "All wall-normal Peclet tests passed.\n";
  return 0;
}
