#ifndef GUTIBM_CHEMICAL_FIELD_GPU_H
#define GUTIBM_CHEMICAL_FIELD_GPU_H

#include "types.h"
#include "device_memory.h"
#include <memory>
#include <vector>

namespace gutibm {

class ChemicalField;
class Domain;
struct ChemicalSpec;

struct ChemicalFieldGpuLink;

class ChemicalFieldGpu {
 public:
  ChemicalFieldGpu();
  ~ChemicalFieldGpu();
  ChemicalFieldGpu(const ChemicalFieldGpu&) = delete;
  ChemicalFieldGpu& operator=(const ChemicalFieldGpu&) = delete;
  ChemicalFieldGpu(ChemicalFieldGpu&& other) noexcept;
  ChemicalFieldGpu& operator=(ChemicalFieldGpu&& other) noexcept;

  static bool device_conc_residency_enabled();

  void init(ChemicalField& field);
  void sync_to_device(ChemicalField& field);
  void sync_to_host(ChemicalField& field);
  void sync_concentrations_to_device(ChemicalField& field);
  void sync_reactions_to_device(ChemicalField& field);
  void sync_concentrations_to_host(ChemicalField& field);
  void sync_reactions_to_host(ChemicalField& field);
  void accumulate_reactions_to_host(ChemicalField& field);
  void materialize_reactions_on_host(ChemicalField& field);
  void mark_reactions_pending() { reactions_pending_ = true; }
  bool reactions_pending() const { return reactions_pending_; }
  void audit_reactions(const ChemicalField& field) const;
  void sync_species_concentrations_to_host(ChemicalField& field, Int spec);
  void sync_species_concentrations_to_device(ChemicalField& field, Int spec);
  void download_species_for_host_read(const ChemicalField& field,
                                      Int spec) const;
  void zero_species_concentration_on_device(Int spec);
  void zero_reactions_on_device();

  bool apply_reactions(double dt, const Domain& domain);
  void reset_reaction_clip();
  void download_reaction_clip(ChemicalField& field) const;
  bool apply_diffusion(const Domain& domain, ChemicalField& field, Real dt);
  bool apply_delivery_species(const Domain& domain, const ChemicalSpec& spec,
                              Int species, Real dt, bool prescribed_active);
  void reset_delivery_boundary(Int species);
  Real download_delivery_boundary(Int species) const;
  Real download_delivery_reaction_clip() const;
  bool delivery_has_negative(Int spec);
  Real delivery_negative_fraction(Int spec) const;
  void prepare_delivery_species(
      Int spec, const std::vector<Real>& sink,
      const std::vector<Real>& prescribed,
      bool has_sink_rate = true);
  void snapshot_delivery_species(Int spec);
  void restore_delivery_species(Int spec);
  void restore_delivery_original(Int spec);
  void download_delivery_species(Int spec, std::vector<Real>& concentration,
                                 std::vector<Real>& realized) const;
  void download_delivery_realized(Int spec,
                                  std::vector<Real>& realized) const;
  void upload_delivery_concentration(Int spec,
                                     const std::vector<Real>& concentration);
  void upload_delivery_prescribed(const std::vector<Real>& prescribed);
  double* prepare_prescribed_sink_device(Int spec);
  void download_prescribed_sink_device(Int spec, std::vector<Real>& host) const;
  void mark_prescribed_pre_diffusion_device_valid(Int spec, bool valid);
  void invalidate_prescribed_device(Int spec);
  void invalidate_all_prescribed_device();
  void cache_post_diffusion_prescribed_device(Int spec);
  const double* post_diffusion_prescribed_device(Int spec) const;
  Real download_delivery_gradient_source() const;
  bool apply_boundaries(const Domain& domain, ChemicalField& field);
  void reset_agent_uptake();
  void download_agent_uptake(ChemicalField& field) const;
  void prepare_maintenance(const ChemicalField& field, Int carbon,
                           Real cell_volume);
  void reset_uptake_limit_totals();
  void download_uptake_limit_totals(ChemicalField& field) const;
  double* uptake_limit_totals_device() {
    return active_ ? d_uptake_limit_totals_.data() : nullptr;
  }
  void reset_vbf_totals();
  double* vbf_totals_device();
  void download_vbf_totals(std::vector<double>& values) const;
  void download_vbf_sink_rates(Int spec, std::vector<double>& values) const;
  double* vbf_sink_rate_device(Int spec);
  void reset_agent_counts();
  int* agent_counts_device();
  double* agent_uptake_device() {
    return active_ ? d_agent_uptake_.data() : nullptr;
  }
  double* maintenance_available_device() {
    return active_ ? d_maintenance_available_.data() : nullptr;
  }

  bool try_sum_reactions_on_device(ChemicalField& field);

  double* conc_device(Int spec);
  const double* conc_device(Int spec) const;
  double* reac_device(Int spec);
  const double* reac_device(Int spec) const;

  bool active() const { return active_; }
  Int storage_nx() const { return storage_nx_; }
  Int ncells() const { return ncells_; }
  Int global_nx() const { return global_nx_; }
  Int global_ny() const { return global_ny_; }
  Int global_nz() const { return global_nz_; }
  Int owned_x_begin() const { return owned_x_begin_; }
  Int owned_x_end() const { return owned_x_end_; }
  Int halo_width() const { return halo_width_; }
  Int owned_storage_x_begin() const { return slab_mode_ ? halo_width_ : 0; }
  Int owned_storage_x_end() const {
    return slab_mode_ ? halo_width_ + (owned_x_end_ - owned_x_begin_)
                      : global_nx_;
  }
  bool slab_mode() const { return slab_mode_; }

 private:
  void detach_link() noexcept;
  void ensure_delivery_buffers();
  void stage_h2d(DeviceBuffer<double>& dst, const double* src,
                 size_t count) const;
  void stage_d2h(double* dst, const DeviceBuffer<double>& src,
                 size_t count) const;

  bool active_ = false;
  Int nspec_ = 0;
  Int ncells_ = 0;
  Int global_nx_ = 0;
  Int global_ny_ = 0;
  Int global_nz_ = 0;
  Int owned_x_begin_ = 0;
  Int owned_x_end_ = 0;
  Int halo_width_ = 0;
  Int storage_nx_ = 0;
  bool slab_mode_ = false;
  bool diffusion_fallback_warning_emitted_ = false;
  bool delivery_buffers_allocated_ = false;
  std::shared_ptr<ChemicalFieldGpuLink> link_;
  struct PinnedStagingStore {
    PinnedHostBuffer<double> buffer;
    bool unavailable = false;
  };
  std::unique_ptr<PinnedStagingStore> pinned_staging_;
  std::vector<DeviceBuffer<double>> d_conc_;
  std::vector<DeviceBuffer<double>> d_reac_;
  DeviceBuffer<double> d_reaction_scratch_;
  DeviceBuffer<double> d_boundary_conc_;
  DeviceBuffer<double> d_boundary_injected_;
  DeviceBuffer<double> d_agent_uptake_;
  DeviceBuffer<double> d_maintenance_available_;
  DeviceBuffer<double> d_uptake_limit_totals_;
  DeviceBuffer<double> d_vbf_totals_;
  std::vector<DeviceBuffer<double>> d_vbf_sink_rates_;
  DeviceBuffer<double> d_reaction_clip_;
  DeviceBuffer<int> d_agent_counts_;
  std::vector<DeviceBuffer<double>> d_prescribed_sink_;
  std::vector<uint8_t> prescribed_pre_diffusion_device_valid_;
  std::vector<uint8_t> prescribed_post_diffusion_device_valid_;
  DeviceBuffer<double> d_delivery_sink_;
  DeviceBuffer<double> d_delivery_prescribed_;
  DeviceBuffer<double> d_delivery_realized_;
  DeviceBuffer<double> d_delivery_concentration_backup_;
  DeviceBuffer<double> d_delivery_realized_backup_;
  DeviceBuffer<double> d_delivery_gradient_source_;
  DeviceBuffer<double> d_delivery_reaction_clip_;
  DeviceBuffer<unsigned long long> d_delivery_negative_count_;
  unsigned long long delivery_negative_count_host_ = 0;
  Int delivery_negative_count_spec_ = -1;
  bool reactions_pending_ = false;

  void validate_reaction_device_state(const ChemicalField& field) const;
};

}  // namespace gutibm

#endif  // GUTIBM_CHEMICAL_FIELD_GPU_H
