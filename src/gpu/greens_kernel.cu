#include "gpu_kernels.h"
#include "gpu_common.cuh"
#include <cuda_runtime.h>

namespace gutibm {
namespace gpu {

__global__ void superpose_kernel(
    const double* __restrict__ src_x,
    const double* __restrict__ src_y,
    const double* __restrict__ src_z,
    const GfSourceParams* __restrict__ params,
    double* __restrict__ grid_conc,
    const double* __restrict__ robin_tables,
    DomainParams dom,
    AdvectionParams adv,
    int num_sources,
    int span_x, int span_y, int span_z,
    int robin_table_count,
    unsigned int* robin_index_error,
    unsigned long long* cap_hits,
    unsigned long long* low_screening_evaluations,
    unsigned long long* negative_field_count,
    double* most_negative_field,
    unsigned long long* kernel_evaluations,
    unsigned long long* drift_envelope_evaluations,
    unsigned long long* drift_modal_evaluations) {

  int sid = blockIdx.x;
  if (sid >= num_sources) return;

  int local = threadIdx.x + blockIdx.y * blockDim.x;
  int stencil_vol = (2 * span_x + 1) * (2 * span_y + 1) * (2 * span_z + 1);
  if (local >= stencil_vol) return;

  int dz = local / ((2 * span_x + 1) * (2 * span_y + 1)) - span_z;
  int rem = local % ((2 * span_x + 1) * (2 * span_y + 1));
  int dy = rem / (2 * span_x + 1) - span_y;
  int dx = rem % (2 * span_x + 1) - span_x;

  double src[3] = {src_x[sid], src_y[sid], src_z[sid]};

  if (dom.periodic[0] && dx - dom.nx >= -span_x) return;
  if (dom.periodic[1] && dy - dom.ny >= -span_y) return;

  int src_ix = static_cast<int>((src[0] - dom.lo[0]) / dom.dx_x);
  int src_iy = static_cast<int>((src[1] - dom.lo[1]) / dom.dx_y);
  int src_iz = static_cast<int>((src[2] - dom.lo[2]) / dom.dx_z);

  int iz = src_iz + dz;
  if (iz < 0 || iz >= dom.nz) return;

  int iy = src_iy + dy;
  if (dom.periodic[1]) {
    iy = ((iy % dom.ny) + dom.ny) % dom.ny;
  } else if (iy < 0 || iy >= dom.ny) {
    return;
  }

  int ix = src_ix + dx;
  if (dom.periodic[0]) {
    ix = ((ix % dom.nx) + dom.nx) % dom.nx;
  } else if (ix < 0 || ix >= dom.nx) {
    return;
  }

  double tgt[3];
  cell_center(dom, ix, iy, iz, tgt);
  double c = concentration_bounded(
      src, tgt, params[sid], dom, adv, robin_tables, robin_table_count,
      robin_index_error, cap_hits, low_screening_evaluations,
      negative_field_count, most_negative_field,
      kernel_evaluations, drift_envelope_evaluations, drift_modal_evaluations);
  int idx = cell_index(dom, ix, iy, iz);
  atomicAdd(&grid_conc[idx], c);
}

__global__ void sample_points_kernel(
    const double* __restrict__ src_x,
    const double* __restrict__ src_y,
    const double* __restrict__ src_z,
    const GfSourceParams* __restrict__ params,
    const double* __restrict__ target_x,
    const double* __restrict__ target_y,
    const double* __restrict__ target_z,
    double* __restrict__ samples,
    DomainParams dom,
    AdvectionParams adv,
    int num_sources,
    int num_targets,
    unsigned long long* kernel_evaluations) {
  const int target_idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (target_idx >= num_targets) return;

  const double target[3] = {
      target_x[target_idx], target_y[target_idx], target_z[target_idx]};
  double total = 0.0;
  for (int sid = 0; sid < num_sources; ++sid) {
    const double source[3] = {src_x[sid], src_y[sid], src_z[sid]};
    total += concentration_bounded(
        source, target, params[sid], dom, adv, nullptr, 0, nullptr,
        nullptr, nullptr, nullptr, nullptr, kernel_evaluations,
        nullptr, nullptr);
  }
  samples[target_idx] = total > 0.0 ? total : 0.0;
}

void launch_superpose_kernel(
    const double* src_x, const double* src_y, const double* src_z,
    const GfSourceParams* params, double* grid_conc,
    const double* robin_tables,
    const DomainParams& dom, const AdvectionParams& adv,
    int num_sources, int span_x, int span_y, int span_z,
    int robin_table_count, unsigned int* robin_index_error,
    cudaStream_t stream, unsigned long long* cap_hits,
    unsigned long long* low_screening_evaluations,
    unsigned long long* negative_field_count,
    double* most_negative_field,
    unsigned long long* kernel_evaluations,
    unsigned long long* drift_envelope_evaluations,
    unsigned long long* drift_modal_evaluations) {

  if (num_sources == 0) return;
  int stencil_vol = (2 * span_x + 1) * (2 * span_y + 1) * (2 * span_z + 1);
  dim3 block(256);
  dim3 grid(num_sources, (stencil_vol + block.x - 1) / block.x);
  superpose_kernel<<<grid, block, 0, stream>>>(
      src_x, src_y, src_z, params, grid_conc, robin_tables, dom, adv,
      num_sources, span_x, span_y, span_z, robin_table_count,
      robin_index_error, cap_hits, low_screening_evaluations,
      negative_field_count, most_negative_field, kernel_evaluations,
      drift_envelope_evaluations, drift_modal_evaluations);
}

void launch_sample_points_kernel(
    const double* src_x, const double* src_y, const double* src_z,
    const GfSourceParams* params,
    const double* target_x, const double* target_y, const double* target_z,
    double* samples,
    const DomainParams& dom, const AdvectionParams& adv,
    int num_sources, int num_targets, cudaStream_t stream,
    unsigned long long* kernel_evaluations) {
  if (num_sources == 0 || num_targets == 0) return;
  const int block = 256;
  const int grid = (num_targets + block - 1) / block;
  sample_points_kernel<<<grid, block, 0, stream>>>(
      src_x, src_y, src_z, params, target_x, target_y, target_z, samples,
      dom, adv, num_sources, num_targets, kernel_evaluations);
}

}  // namespace gpu
}  // namespace gutibm
