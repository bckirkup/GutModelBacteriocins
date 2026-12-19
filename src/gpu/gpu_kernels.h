#ifndef GUTIBM_GPU_KERNELS_H
#define GUTIBM_GPU_KERNELS_H

#include "gpu_types.h"

#ifdef GUTIBM_CUDA
#include <cuda_runtime.h>
#else
using cudaStream_t = void*;
#endif

namespace gutibm::gpu {

inline constexpr int kMaxDeliveryLineLength = 512;

#ifdef GUTIBM_CUDA
#ifdef __CUDACC__
#define GUTIBM_GPU_DEVICE __device__
#else
#define GUTIBM_GPU_DEVICE
#endif
GUTIBM_GPU_DEVICE inline int map_global_cell_to_storage(
    int global_cell, int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin) {
  if (global_cell < 0) return -1;
  const int global_plane = global_nx * global_ny;
  const int iz = global_cell / global_plane;
  const int rem = global_cell % global_plane;
  const int iy = rem / global_nx;
  const int ix = rem % global_nx;
  int local_x = owned_storage_x_begin + ix - owned_global_x_begin;
  if (local_x < 0 && owned_global_x_end == global_nx) {
    local_x += global_nx;
  } else if (local_x >= storage_nx && owned_global_x_begin == 0) {
    local_x -= global_nx;
  }
  if (local_x < 0 || local_x >= storage_nx) return -1;
  return iz * (storage_nx * global_ny) + iy * storage_nx + local_x;
}
#undef GUTIBM_GPU_DEVICE
#endif

void launch_superpose_kernel(
    const double* src_x, const double* src_y, const double* src_z,
    const GfSourceParams* params, double* grid_conc,
    const double* robin_tables,
    const DomainParams& dom, const AdvectionParams& adv,
    int num_sources, int span_x, int span_y, int span_z,
    int robin_table_count, unsigned int* robin_index_error,
    cudaStream_t stream, unsigned long long* cap_hits = nullptr,
    unsigned long long* low_screening_evaluations = nullptr,
    unsigned long long* negative_field_count = nullptr,
    double* most_negative_field = nullptr,
    unsigned long long* kernel_evaluations = nullptr,
    unsigned long long* drift_envelope_evaluations = nullptr,
    unsigned long long* drift_modal_evaluations = nullptr);

void launch_sample_points_kernel(
    const double* src_x, const double* src_y, const double* src_z,
    const GfSourceParams* params,
    const double* target_x, const double* target_y, const double* target_z,
    double* samples,
    const DomainParams& dom, const AdvectionParams& adv,
    int num_sources, int num_targets, cudaStream_t stream,
    unsigned long long* kernel_evaluations = nullptr);

void launch_field_update_kernel(
    double* conc, const double* reac, int ncells, int num_species,
    double dt, double* reaction_clip, double cell_volume,
    int storage_nx, int global_ny, int global_nz,
    int owned_x_begin, int owned_x_end,
    cudaStream_t stream);

void launch_add_into_kernel(double* dst, const double* src, int n,
                            cudaStream_t stream);

void launch_apply_boundaries_kernel(
    double* conc, int nx, int ny, int nz, int num_species,
    const double* boundary_conc, cudaStream_t stream);

void launch_grid_coupling_kernel(
    const double* x, const double* y, const double* z, int* grid_cell,
    const int* state, double lo0, double lo1, double lo2,
    double dx_x, double dx_y, double dx_z,
    int nx, int ny, int nz, int num_agents, cudaStream_t stream);

void launch_metabolism_kernel(
    const double* conc_carbon, const double* conc_iron, const double* conc_b12,
    const double* conc_acetate, const double* conc_eut,
    const double* conc_oxygen,
    double* reac_carbon, double* reac_iron, double* reac_b12,
    double* reac_acetate,
    double* mu_realized, double* biomass, double* radius, double* mass, double* age,
    double* fermentation_fraction,
    const int* grid_cell, const int* state,
    const double* mu_max, const double* km_b12, const double* km_carbon,
    double* receptor_expr, const double* receptor_expr_base,
    const double* ligand_affinity, const int* iron_receptor,
    const int* bi_loci_count, const double* plasmid_amelioration,
    int num_agents, int local_agent_count, int agent_stride,
    int receptor_count, double dt, double cell_volume,
    double cell_density,
    double km_iron_primary, double km_iron_iroN, double km_iron_iutA, double km_iron_fiu,
    double maintenance_rate, double metE_penalty, double metE_acetate_max_factor,
    double carbon_maintenance_rate,
    double metE_acetate_km, double eut_max_penalty, double eut_km,
    double yield_carbon, double yield_iron, double yield_b12,
    int iron_uptake_enabled, int b12_uptake_enabled, int eut_enabled,
    int fur_enabled, double fur_Km, double fur_upregulation_max,
    double fur_receptor_max,
    double plasmid_cost_per_locus, double plasmid_cost_cap,
    int acetate_enabled, double acetate_overflow_threshold,
    double acetate_overflow_rate, double acetate_scavenge_rate,
    double acetate_scavenge_Km,
    int o2_enabled, double o2_boost_max, double o2_Km,
    int metabolic_switch_enabled, int respiration_driver_mode, double mu_crit,
    double aerobic_mu_factor, double anaerobic_mu_factor,
    double aerobic_carbon_cost_factor, double anaerobic_carbon_cost_factor,
    double tau_metabolic_switch, double ferm_acid_yield,
    double anaerobic_maintenance_factor,
    int acid_inhibition_enabled, double acid_inhibition_max,
    double acid_inhibition_Ki, double acetate_pKa, double environment_pH,
    double* agent_uptake_totals,
    double* maintenance_available,
    int uptake_limit_mode, double effective_diffusivity_carbon,
    double effective_diffusivity_iron, double* uptake_limit_totals,
    int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin,
    cudaStream_t stream);

struct DeliveryPrepareDeviceBuffers {
  const double* conc_carbon = nullptr;
  const double* conc_iron = nullptr;
  const double* conc_b12 = nullptr;
  const double* conc_acetate = nullptr;
  const double* conc_eut = nullptr;
  const double* conc_oxygen = nullptr;
  double* reac_iron = nullptr;
  double* reac_acetate = nullptr;
  double* prescribed_carbon = nullptr;
  double* prescribed_oxygen = nullptr;
  double* mu_realized = nullptr;
  const double* biomass = nullptr;
  const double* radius = nullptr;
  double* fermentation_fraction = nullptr;
  double* pending_growth_carbon = nullptr;
  double* pending_maintenance_carbon = nullptr;
  double* pending_carbon_ceiling = nullptr;
  double* pending_carbon_funding = nullptr;
  double* pending_biomass = nullptr;
  double* pending_growth_chemistry_biomass = nullptr;
  double* pending_oxygen_growth = nullptr;
  double* pending_oxygen_maintenance = nullptr;
  double* pending_oxygen_ceiling = nullptr;
  double* pending_oxygen_funding = nullptr;
  const int* grid_cell = nullptr;
  const int* state = nullptr;
  const double* mu_max = nullptr;
  const double* km_b12 = nullptr;
  const double* km_carbon = nullptr;
  double* receptor_expr = nullptr;
  const double* receptor_expr_base = nullptr;
  const double* ligand_affinity = nullptr;
  const int* iron_receptor = nullptr;
  const int* bi_loci_count = nullptr;
  const double* plasmid_amelioration = nullptr;
  const int* support_offsets = nullptr;
  const int* support_cells = nullptr;
  double* iron_uptake_total = nullptr;
  double* carbon_demand_total = nullptr;
  double* oxygen_demand_total = nullptr;
};

struct DeliveryCommitDeviceBuffers {
  const double* prescribed_carbon = nullptr;
  const double* demand_carbon_by_cell = nullptr;
  const double* prescribed_oxygen = nullptr;
  const double* demand_oxygen_by_cell = nullptr;
  double* mu_realized = nullptr;
  double* biomass = nullptr;
  double* radius = nullptr;
  double* mass = nullptr;
  double* age = nullptr;
  double* fermentation_fraction = nullptr;
  double* respired_oxygen_rate = nullptr;
  const double* pending_growth_carbon = nullptr;
  const double* pending_maintenance_carbon = nullptr;
  double* pending_carbon_funding = nullptr;
  const double* pending_biomass = nullptr;
  double* pending_growth_chemistry_biomass = nullptr;
  const double* pending_oxygen_growth = nullptr;
  const double* pending_oxygen_maintenance = nullptr;
  double* pending_oxygen_funding = nullptr;
  const int* grid_cell = nullptr;
  const int* state = nullptr;
  const int* is_ghost = nullptr;
  const int* support_offsets = nullptr;
  const int* support_cells = nullptr;
  // [0]=maint_paid, [1]=maint_shortfall, [2]=maint_limited,
  // [3]=growth_funded (uptake_realized), [4]=uptake_shortfall, [5]=uptake_limited
  double* carbon_ledger = nullptr;
  double* oxygen_ledger = nullptr;
};

void launch_delivery_prepare_kernel(
    const DeliveryPrepareParams& params,
    const DeliveryPrepareDeviceBuffers& buffers,
    cudaStream_t stream);

void launch_delivery_demand_by_cell_kernel(
    const double* pending_funding,
    const int* grid_cell,
    const int* state,
    const int* is_ghost,
    const int* support_offsets,
    const int* support_cells,
    double* demand_by_cell,
    int num_agents,
    int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin,
    cudaStream_t stream);

void launch_delivery_commit_kernel(
    const DeliveryCommitParams& params,
    const DeliveryCommitDeviceBuffers& buffers,
    cudaStream_t stream);

void launch_spatial_hash_build_kernel(
    const double* x, const double* y, const double* z, const int* state,
    const double* death_time,
    int* cell_keys, int* sorted_indices, int num_agents,
    double lo0, double lo1, double lo2, double cell_size,
    int nx_cells, int ny_cells, int nz_cells, double sim_time,
    int cdi_enabled, double corpse_persistence, cudaStream_t stream);

void launch_diffuse_x_periodic(double* conc, int nx, int ny, int nz,
                               double alpha, double gamma, double corner,
                               double denominator, const double* correction,
                               cudaStream_t stream);
void launch_diffuse_y_periodic(double* conc, int storage_nx, int ny, int nz,
                               int owned_x_begin, int owned_x_end,
                               double alpha, double gamma, double corner,
                               double denominator, const double* correction,
                               cudaStream_t stream);
void launch_diffuse_z_bounded(double* conc, int storage_nx, int ny, int nz,
                              int owned_x_begin, int owned_x_end,
                              double alpha, double boundary_conc, int boundary_mode,
                              double beta, double flux_source,
                              double cell_volume, double* face_exchange,
                              cudaStream_t stream);
bool launch_diffuse_x_periodic_delivery(
    double* conc, const double* sink, const double* prescribed,
    double* realized, int nx, int ny, int nz, double alpha, double sink_dt,
    double cell_volume, double dx_z, double initial_conc, double lambda,
    double boundary_conc, int has_gradient, cudaStream_t stream);
bool launch_diffuse_y_periodic_delivery(
    double* conc, const double* sink, const double* prescribed,
    double* realized, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, double alpha, double sink_dt, double cell_volume,
    double dx_z, double initial_conc, double lambda, double boundary_conc,
    int has_gradient, cudaStream_t stream);
bool launch_diffuse_z_bounded_delivery(
    double* conc, const double* sink, const double* prescribed,
    double* realized, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, double alpha, int boundary_mode,
    double diffusion_boundary, double boundary_conc, double beta,
    double flux_source, double sink_dt, double cell_volume, double dx_z,
    double initial_conc, double lambda, int has_gradient, double* face_exchange,
    cudaStream_t stream);
void launch_count_negative_kernel(
    const double* conc, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, unsigned long long* count, cudaStream_t stream);
void launch_set_epithelial_boundary(double* conc, int storage_nx, int ny,
                                    int owned_x_begin, int owned_x_end,
                                    double boundary_conc, double cell_volume,
                                    double* injected_amount,
                                    cudaStream_t stream);
void launch_set_luminal_neumann(double* conc, int storage_nx, int ny, int nz,
                                int owned_x_begin, int owned_x_end,
                                cudaStream_t stream);
void launch_set_luminal_neumann_accounted(
    double* conc, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, double cell_volume, double* content_delta,
    cudaStream_t stream);
void launch_shift_z_gradient(double* conc, int storage_nx, int ny, int nz,
                             int owned_x_begin, int owned_x_end, double dx_z,
                             double initial_conc, double lambda,
                             double boundary_conc, double scale,
                             cudaStream_t stream);
void launch_shift_z_gradient_accounted(
    double* conc, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, double dx_z, double initial_conc, double lambda,
    double boundary_conc, double scale, double cell_volume,
    double* content_delta, cudaStream_t stream);
void launch_clamp_nonneg(double* conc, int storage_nx, int ny, int nz,
                         int owned_x_begin, int owned_x_end,
                         cudaStream_t stream);
void launch_clamp_nonneg_accounted(
    double* conc, int storage_nx, int ny, int nz, int owned_x_begin,
    int owned_x_end, double cell_volume, double* clipped,
    cudaStream_t stream);

void launch_o2_depletion_kernel(double* reac_oxygen,
                                const double* mu_realized,
                                const double* fermentation_fraction,
                                const int* grid_cell,
                                const int* state,
                                int num_agents,
                                double q_consumption,
                                double q_maintenance,
                                int metabolic_switch_enabled,
                                double inv_cell_vol,
                                int global_nx, int global_ny, int storage_nx,
                                int owned_global_x_begin,
                                int owned_global_x_end,
                                int owned_storage_x_begin,
                                cudaStream_t stream);

void launch_vbf_coupling_kernel(int ncells,
                                const VbfLaunchParams& params,
                                double* reac_carbon,
                                const double* conc_carbon,
                                double* reac_iron,
                                const double* conc_iron,
                                double* reac_oxygen,
                                const double* conc_oxygen,
                                double* oxygen_sink_rate,
                                double* reac_acetate,
                                double* reac_mucin,
                                const double* conc_mucin,
                                double* vbf_totals,
                                double dt,
                                cudaStream_t stream);
void launch_count_agents_per_cell_kernel(
    const int* grid_cell, const int* state, const int* is_ghost,
    int num_agents, int* counts,
    int global_nx, int global_ny, int global_nz, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin, cudaStream_t stream);

void launch_fmm_far_local_kernel(
    const double* leaf_local,
    const double* leaf_center,
    const int* cell_leaf,
    const double* near_conc,
    double* out_conc,
    int ncells,
    int num_leaves,
    int coeffs_per_leaf,
    int expansion_order,
    double lo0, double lo1, double lo2, double dx_x, double dx_y, double dx_z,
    int nx, int ny,
    cudaStream_t stream);

struct FmmDeviceTreeView {
  const double* center = nullptr;
  const double* half_size = nullptr;
  const double* center_of_source = nullptr;
  const double* total_source_strength = nullptr;
  const int* children = nullptr;
  const int* is_leaf = nullptr;
  const double* multipole = nullptr;
  const double* local = nullptr;
  const int* near_offsets = nullptr;
  const int* near_nodes = nullptr;
  const int* leaf_src_offsets = nullptr;
  const double* leaf_src_pos = nullptr;
  const double* leaf_src_strength = nullptr;
  int num_nodes = 0;
  int coeffs_per_node = 0;
  int expansion_order = 1;
};

struct FmmGridLayout {
  int global_nx = 0;
  int global_ny = 0;
  int global_nz = 0;
  int storage_nx = 0;
  int owned_storage_x_begin = 0;
  int owned_storage_x_end = 0;
  int local_global_x_begin = 0;
};

struct FmmFarLaunchParams {
  DomainParams dom{};
  AdvectionParams adv{};
  GfSourceParams avg_params{};
  FmmGridLayout grid{};
  double theta = 0.5;
  double near_cutoff = 0.0;
  int cutoff_shape = 0;  // 0 = Sphere, 1 = VoxelBox
  int span_x = 0;
  int span_y = 0;
  int span_z = 0;
  double fd_rel_1 = 0.0;
  double fd_rel_2 = 0.0;
  double fd_rel_3 = 0.0;
  const double* robin_tables = nullptr;
  int robin_table_count = 0;
  int robin_table_index_legacy = -1;
  int robin_table_index_physical = -1;
};

void launch_fmm_far_local_device_kernel(
    const FmmDeviceTreeView& tree,
    const FmmFarLaunchParams& params,
    double* d_conc,
    cudaStream_t stream);

void launch_fmm_far_tree_device_kernel(
    const FmmDeviceTreeView& tree,
    const FmmFarLaunchParams& params,
    double* d_conc,
    cudaStream_t stream);

void launch_mechanics_clear_kernel(double* dx, double* dy, double* dz,
                                   int* clamp_count, int num_agents,
                                   cudaStream_t stream);
void launch_mechanics_forces_kernel(
    const double* x, const double* y, const double* z,
    const double* radius, const int* state, const double* death_time,
    const int* cell_offsets, const int* sorted_indices,
    double* dx, double* dy, double* dz,
    int num_agents, const MechanicsLaunchParams& params,
    cudaStream_t stream);
void launch_mechanics_apply_kernel(
    double* x, double* y, double* z,
    const double* radius,
    const double* dx, const double* dy, const double* dz,
    int* clamp_count, int num_agents,
    const MechanicsLaunchParams& params, cudaStream_t stream);

void launch_receptor_kill_prob_kernel(
    const int* grid_cell,
    const int* state,
    const double* receptor_expr,
    const double* ligand_affinity,
    const double* toxin_affinity,
    const double* immunity_eff,
    const double* conc_btuB,
    const double* conc_fepA,
    const double* conc_cirA,
    const double* conc_fhuA,
    const double* conc_b12,
    const double* conc_ferric_enterobactin,
    const double* conc_ferrichrome,
    double* kill_probs,
    int num_agents,
    double dt,
    double kd_b12_btuB,
    double kd_colicinE_btuB,
    double kd_enterobactin,
    double kd_colicinB_fepA,
    double kd_lin_enterobactin,
    double kd_colicinIa_cirA,
    double kd_colicinM_fhuA,
    double kd_ferrichrome,
    double cirA_linearized_fraction,
    double kill_rate_colicin,
    double kill_rate_microcin,
    int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin,
    cudaStream_t stream,
    double btuB_competitor_conc = -1.0,
    double b12_free_fraction = 1.0,
    double corrinoid_analog_kd_ratio = 1.0);

void launch_prophage_induction_prob_kernel(
    const int* state,
    const int* is_ghost,
    const int* has_inducible_prophage,
    const int* prophage_induced,
    const double* theta_nuc,
    const double* h_ros,
    const double* h_exo,
    double* induction_probs,
    int num_agents,
    double k_spont,
    double k_max_damage,
    double K_occ_nuclease,
    double hill_n,
    double dt,
    cudaStream_t stream);

void launch_prophage_adsorption_accum_kernel(
    const int* grid_cell,
    const int* state,
    const int* is_ghost,
    const double* receptor_expr,
    double* cell_adsorption_rate,
    int num_agents,
    int receptor_index,
    double k_adsorb,
    double cell_volume,
    int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin,
    cudaStream_t stream);

void launch_prophage_cell_removal_kernel(
    const double* conc_virion,
    const double* cell_adsorption_rate,
    const double* washout_by_z,
    double* reac_delta,
    double* cell_adsorb_factor,
    double* totals_out,
    int storage_nx, int global_ny, int global_nz,
    int owned_storage_x_begin, int owned_storage_x_end,
    double k_virion_decay,
    double cell_volume,
    double dt,
    cudaStream_t stream);

void launch_prophage_infect_prob_kernel(
    const int* grid_cell,
    const int* state,
    const int* is_ghost,
    const int* has_prophage_immunity,
    const double* receptor_expr,
    const double* cell_adsorb_factor,
    double* infect_probs,
    int num_agents,
    int receptor_index,
    double k_adsorb,
    double cell_volume,
    int global_nx, int global_ny, int storage_nx,
    int owned_global_x_begin, int owned_global_x_end,
    int owned_storage_x_begin,
    cudaStream_t stream);

int diffusion_max_line_length();

}  // namespace gutibm::gpu

#endif  // GUTIBM_GPU_KERNELS_H
