#include "chemical_field_gpu.h"
#include "chemical_field.h"
#include "cuda_aware_mpi.h"
#include "diffusion_gpu.h"
#include "domain.h"
#include "dispatch.h"
#include "gpu_kernels.h"
#include "device_memory.h"
#include "error.h"
#include "species_names.h"
#include "carbon_maintenance.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <format>
#include <iostream>
#include <sstream>
#include <string>
#include <cassert>

#ifdef GUTIBM_CUDA
#include <cuda_runtime.h>
#endif

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

namespace gutibm {

namespace {

bool gpu_residency_audit_enabled() {
  static const bool enabled = [] {
    const char* value = std::getenv("GUTIBM_GPU_RESIDENCY_AUDIT");
    return value != nullptr && value[0] != '\0' && value[0] != '0';
  }();
  return enabled;
}

}  // namespace

namespace {

bool reaction_residency_enabled() {
  static const bool enabled = [] {
    const char* value = std::getenv("GUTIBM_GPU_REACTION_RESIDENCY");
    return value == nullptr || value[0] != '0';
  }();
  return enabled;
}

}  // namespace

#ifdef GUTIBM_CUDA
namespace {

const char* diffusion_boundary_mode_name(EpithelialBoundaryMode mode) {
  using enum EpithelialBoundaryMode;
  switch (mode) {
    case Dirichlet:
      return "Dirichlet";
    case Robin:
      return "Robin";
    case Flux:
      return "Flux";
  }
  return "unknown";
}

void warn_diffusion_line_length_fallback(
    const Domain& domain, const ChemicalField& field, int max_line) {
  if (domain.rank() != 0) return;
  for (Int s = 0; s < field.num_species(); ++s) {
    const ChemicalSpec& spec = field.spec(s);
    if (!spec.diffuses() || diffusion_line_lengths_within(
                              domain, spec.epithelial_boundary_mode, max_line)) {
      continue;
    }
    std::cerr << "Warning: GPU diffusion fallback for species '"
              << spec.name << "': line length exceeds cap"
              << " (nx=" << domain.nx()
              << ", ny=" << domain.ny()
              << ", z_line=" << diffusion_z_line_length(
                                  domain, spec.epithelial_boundary_mode)
              << ", nz=" << domain.nz()
              << ", cap=" << max_line
              << ", boundary_mode="
              << diffusion_boundary_mode_name(spec.epithelial_boundary_mode)
              << ")\n";
    break;
  }
}

}  // namespace
#endif

bool ChemicalFieldGpu::device_conc_residency_enabled() {
  static const bool enabled = [] {
    const char* value = std::getenv("GUTIBM_GPU_CONC_RESIDENCY");
    return value == nullptr || value[0] != '0';
  }();
  return enabled;
}

ChemicalFieldGpu::ChemicalFieldGpu()
    : pinned_staging_(std::make_unique<PinnedStagingStore>()) {}

ChemicalFieldGpu::~ChemicalFieldGpu() {
  detach_link();
}

ChemicalFieldGpu::ChemicalFieldGpu(ChemicalFieldGpu&& other) noexcept
    : active_(other.active_),
      nspec_(other.nspec_),
      ncells_(other.ncells_),
      global_nx_(other.global_nx_),
      global_ny_(other.global_ny_),
      global_nz_(other.global_nz_),
      owned_x_begin_(other.owned_x_begin_),
      owned_x_end_(other.owned_x_end_),
      halo_width_(other.halo_width_),
      storage_nx_(other.storage_nx_),
      slab_mode_(other.slab_mode_),
      diffusion_fallback_warning_emitted_(
          other.diffusion_fallback_warning_emitted_),
      delivery_buffers_allocated_(other.delivery_buffers_allocated_),
      link_(std::move(other.link_)),
      pinned_staging_(std::move(other.pinned_staging_)),
      d_conc_(std::move(other.d_conc_)),
      d_reac_(std::move(other.d_reac_)),
      d_reaction_scratch_(std::move(other.d_reaction_scratch_)),
      d_boundary_conc_(std::move(other.d_boundary_conc_)),
      d_boundary_injected_(std::move(other.d_boundary_injected_)),
      d_agent_uptake_(std::move(other.d_agent_uptake_)),
      d_maintenance_available_(std::move(other.d_maintenance_available_)),
      d_uptake_limit_totals_(std::move(other.d_uptake_limit_totals_)),
      d_vbf_totals_(std::move(other.d_vbf_totals_)),
      d_vbf_sink_rates_(std::move(other.d_vbf_sink_rates_)),
      d_reaction_clip_(std::move(other.d_reaction_clip_)),
      d_agent_counts_(std::move(other.d_agent_counts_)),
      d_prescribed_sink_(std::move(other.d_prescribed_sink_)),
      prescribed_pre_diffusion_device_valid_(
          std::move(other.prescribed_pre_diffusion_device_valid_)),
      prescribed_post_diffusion_device_valid_(
          std::move(other.prescribed_post_diffusion_device_valid_)),
      d_delivery_sink_(std::move(other.d_delivery_sink_)),
      d_delivery_prescribed_(std::move(other.d_delivery_prescribed_)),
      d_delivery_realized_(std::move(other.d_delivery_realized_)),
      d_delivery_concentration_backup_(
          std::move(other.d_delivery_concentration_backup_)),
      d_delivery_realized_backup_(
          std::move(other.d_delivery_realized_backup_)),
      d_delivery_gradient_source_(std::move(other.d_delivery_gradient_source_)),
      d_delivery_reaction_clip_(std::move(other.d_delivery_reaction_clip_)),
      d_delivery_negative_count_(std::move(other.d_delivery_negative_count_)),
      delivery_negative_count_host_(other.delivery_negative_count_host_),
      delivery_negative_count_spec_(other.delivery_negative_count_spec_),
      reactions_pending_(other.reactions_pending_) {
  other.active_ = false;
  other.pinned_staging_ = std::make_unique<PinnedStagingStore>();
  if (link_ != nullptr) {
    std::scoped_lock lock(link_->mutex);
    link_->gpu = this;
  }
}

ChemicalFieldGpu& ChemicalFieldGpu::operator=(
    ChemicalFieldGpu&& other) noexcept {
  if (this == &other) return *this;
  detach_link();
  active_ = other.active_;
  nspec_ = other.nspec_;
  ncells_ = other.ncells_;
  global_nx_ = other.global_nx_;
  global_ny_ = other.global_ny_;
  global_nz_ = other.global_nz_;
  owned_x_begin_ = other.owned_x_begin_;
  owned_x_end_ = other.owned_x_end_;
  halo_width_ = other.halo_width_;
  storage_nx_ = other.storage_nx_;
  slab_mode_ = other.slab_mode_;
  diffusion_fallback_warning_emitted_ =
      other.diffusion_fallback_warning_emitted_;
  delivery_buffers_allocated_ = other.delivery_buffers_allocated_;
  link_ = std::move(other.link_);
  pinned_staging_ = std::move(other.pinned_staging_);
  other.pinned_staging_ = std::make_unique<PinnedStagingStore>();
  d_conc_ = std::move(other.d_conc_);
  d_reac_ = std::move(other.d_reac_);
  d_reaction_scratch_ = std::move(other.d_reaction_scratch_);
  d_boundary_conc_ = std::move(other.d_boundary_conc_);
  d_boundary_injected_ = std::move(other.d_boundary_injected_);
  d_agent_uptake_ = std::move(other.d_agent_uptake_);
  d_maintenance_available_ = std::move(other.d_maintenance_available_);
  d_uptake_limit_totals_ = std::move(other.d_uptake_limit_totals_);
  d_vbf_totals_ = std::move(other.d_vbf_totals_);
  d_vbf_sink_rates_ = std::move(other.d_vbf_sink_rates_);
  d_reaction_clip_ = std::move(other.d_reaction_clip_);
  d_agent_counts_ = std::move(other.d_agent_counts_);
  d_prescribed_sink_ = std::move(other.d_prescribed_sink_);
  prescribed_pre_diffusion_device_valid_ =
      std::move(other.prescribed_pre_diffusion_device_valid_);
  prescribed_post_diffusion_device_valid_ =
      std::move(other.prescribed_post_diffusion_device_valid_);
  d_delivery_sink_ = std::move(other.d_delivery_sink_);
  d_delivery_prescribed_ = std::move(other.d_delivery_prescribed_);
  d_delivery_realized_ = std::move(other.d_delivery_realized_);
  d_delivery_concentration_backup_ =
      std::move(other.d_delivery_concentration_backup_);
  d_delivery_realized_backup_ = std::move(other.d_delivery_realized_backup_);
  d_delivery_gradient_source_ = std::move(other.d_delivery_gradient_source_);
  d_delivery_reaction_clip_ = std::move(other.d_delivery_reaction_clip_);
  d_delivery_negative_count_ = std::move(other.d_delivery_negative_count_);
  delivery_negative_count_host_ = other.delivery_negative_count_host_;
  delivery_negative_count_spec_ = other.delivery_negative_count_spec_;
  reactions_pending_ = other.reactions_pending_;
  other.active_ = false;
  if (link_ != nullptr) {
    std::scoped_lock lock(link_->mutex);
    link_->gpu = this;
  }
  return *this;
}

void ChemicalFieldGpu::detach_link() noexcept {
  if (link_ != nullptr) {
    std::scoped_lock lock(link_->mutex);
    if (link_->gpu == this) {
      link_->gpu = nullptr;
    }
    link_.reset();
  }
}

void ChemicalFieldGpu::ensure_delivery_buffers() {
  if (!active_ || delivery_buffers_allocated_ || ncells_ <= 0) return;
  d_delivery_sink_.allocate(static_cast<size_t>(ncells_));
  d_delivery_prescribed_.allocate(static_cast<size_t>(ncells_));
  d_delivery_realized_.allocate(static_cast<size_t>(ncells_));
  d_delivery_concentration_backup_.allocate(static_cast<size_t>(ncells_));
  d_delivery_realized_backup_.allocate(static_cast<size_t>(ncells_));
  d_delivery_gradient_source_.allocate(1);
  d_delivery_reaction_clip_.allocate(1);
  d_delivery_negative_count_.allocate(1);
  delivery_buffers_allocated_ = true;
}

void ChemicalFieldGpu::stage_h2d(
    DeviceBuffer<double>& dst, const double* src, size_t count) const {
  if (count == 0) return;
  if (pinned_staging_ != nullptr && !pinned_staging_->unavailable) {
    pinned_staging_->buffer.ensure_capacity(count);
    if (pinned_staging_->buffer.is_pinned()) {
      std::memcpy(pinned_staging_->buffer.data(), src, count * sizeof(double));
      dst.upload(pinned_staging_->buffer, count);
      return;
    }
    pinned_staging_->unavailable = true;
  }
  dst.upload(src, count);
}

void ChemicalFieldGpu::stage_d2h(
    double* dst, const DeviceBuffer<double>& src, size_t count) const {
  if (count == 0) return;
  if (pinned_staging_ != nullptr && !pinned_staging_->unavailable) {
    pinned_staging_->buffer.ensure_capacity(count);
    if (pinned_staging_->buffer.is_pinned()) {
      src.download(pinned_staging_->buffer, count);
      std::memcpy(dst, pinned_staging_->buffer.data(), count * sizeof(double));
      return;
    }
    pinned_staging_->unavailable = true;
  }
  src.download(dst, count);
}

void ChemicalFieldGpu::init(ChemicalField& field) {
  detach_link();
  active_ = gpu_runtime_enabled();
  nspec_ = field.num_species();
  ncells_ = field.ncells();
  global_nx_ = field.global_nx();
  global_ny_ = field.global_ny();
  global_nz_ = field.global_nz();
  owned_x_begin_ = field.owned_global_x_begin();
  owned_x_end_ = field.owned_global_x_end();
  halo_width_ = field.grid_halo_width();
  storage_nx_ = field.storage_nx();
  slab_mode_ = field.slab_mode();
  diffusion_fallback_warning_emitted_ = false;
  delivery_buffers_allocated_ = false;
  if (pinned_staging_ == nullptr) {
    pinned_staging_ = std::make_unique<PinnedStagingStore>();
  }
  pinned_staging_->unavailable = false;
  if (!active_ || nspec_ <= 0 || ncells_ <= 0) {
    field.bind_gpu_mirror(nullptr);
    return;
  }

  link_ = std::make_shared<ChemicalFieldGpuLink>();
  link_->gpu = this;
  field.bind_gpu_mirror(link_);

  d_conc_.resize(static_cast<size_t>(nspec_));
  d_reac_.resize(static_cast<size_t>(nspec_));
  for (Int s = 0; s < nspec_; ++s) {
    d_conc_[static_cast<size_t>(s)].allocate(static_cast<size_t>(ncells_));
    d_reac_[static_cast<size_t>(s)].allocate(static_cast<size_t>(ncells_));
  }
  d_reaction_scratch_.allocate(static_cast<size_t>(ncells_));

  std::vector<double> bc(static_cast<size_t>(nspec_));
  for (Int s = 0; s < nspec_; ++s) {
    bc[static_cast<size_t>(s)] = field.spec(s).boundary_conc;
  }
  d_boundary_conc_.upload(bc);
  d_boundary_injected_.allocate(static_cast<size_t>(nspec_));
  d_agent_uptake_.allocate(4);
  d_maintenance_available_.allocate(static_cast<size_t>(ncells_));
  d_uptake_limit_totals_.allocate(5);
  d_vbf_totals_.allocate(4);
  d_vbf_sink_rates_.resize(static_cast<size_t>(nspec_));
  d_prescribed_sink_.clear();
  d_prescribed_sink_.resize(static_cast<size_t>(nspec_));
  prescribed_pre_diffusion_device_valid_.assign(
      static_cast<size_t>(nspec_), 0);
  prescribed_post_diffusion_device_valid_.assign(
      static_cast<size_t>(nspec_), 0);
  for (Int s = 0; s < nspec_; ++s) {
    d_vbf_sink_rates_[static_cast<size_t>(s)].allocate(
        static_cast<size_t>(ncells_));
  }
  d_reaction_clip_.allocate(static_cast<size_t>(nspec_));
  d_agent_counts_.allocate(static_cast<size_t>(ncells_));
  if (const bool delivery_any = std::ranges::any_of(
          field.specs(), [](const ChemicalSpec& s) { return s.delivery_enabled; });
      delivery_any) {
    ensure_delivery_buffers();
  }
  zero_reactions_on_device();
  sync_to_device(field);
}

void ChemicalFieldGpu::reset_agent_uptake() {
  if (!active_) return;
  d_agent_uptake_.upload(std::vector(4, 0.0));
}

void ChemicalFieldGpu::download_agent_uptake(ChemicalField& field) const {
  if (!active_) return;
  gpu_sync_compute();
  std::vector values(4, 0.0);
  d_agent_uptake_.download(values);
  const Int carbon = field.find(species::CARBON);
  const Int iron = field.find(species::IRON);
  if (carbon >= 0) field.flux_accounting().add_agent_uptake(carbon, values[0]);
  if (iron >= 0) field.flux_accounting().add_agent_uptake(iron, values[1]);
  if (carbon >= 0) {
    field.flux_accounting().add_maintenance(carbon, values[2]);
    field.flux_accounting().add_maintenance_shortfall(carbon, values[3]);
  }
}

void ChemicalFieldGpu::prepare_maintenance(
    const ChemicalField& field, Int carbon, Real cell_volume) {
  if (!active_ || carbon < 0 || cell_volume <= 0.0) return;
  std::vector available(static_cast<size_t>(ncells_), 0.0);
  for (Int cell = 0; cell < ncells_; ++cell) {
    available[static_cast<size_t>(cell)] = carbon_maintenance::available(
        field.conc(carbon, cell), cell_volume);
  }
  d_maintenance_available_.upload(available);
}

void ChemicalFieldGpu::reset_uptake_limit_totals() {
  if (!active_) return;
  d_uptake_limit_totals_.upload(std::vector(5, 0.0));
}

void ChemicalFieldGpu::download_uptake_limit_totals(ChemicalField& field) const {
  if (!active_) return;
  gpu_sync_compute();
  std::vector values(5, 0.0);
  d_uptake_limit_totals_.download(values);
  const Int carbon = field.find(species::CARBON);
  const Int iron = field.find(species::IRON);
  if (carbon >= 0) {
    field.flux_accounting().add_uptake_demand(carbon, values[0]);
    field.flux_accounting().add_uptake_limited(carbon, values[2]);
    field.flux_accounting().add_maintenance_limited_agents(carbon, values[4]);
  }
  if (iron >= 0) {
    field.flux_accounting().add_uptake_demand(iron, values[1]);
    field.flux_accounting().add_uptake_limited(iron, values[3]);
  }
}

void ChemicalFieldGpu::reset_vbf_totals() {
  if (!active_) return;
  d_vbf_totals_.upload(std::vector(4, 0.0));
#ifdef GUTIBM_CUDA
  for (auto& rates : d_vbf_sink_rates_) {
    cudaMemsetAsync(rates.data(),
                    0,
                    static_cast<size_t>(ncells_) * sizeof(double),
                    gpu_compute_stream());
  }
#endif
}

double* ChemicalFieldGpu::vbf_totals_device() {
  return active_ ? d_vbf_totals_.data() : nullptr;
}

void ChemicalFieldGpu::download_vbf_totals(
    std::vector<double>& values) const {
  if (!active_) return;
  d_vbf_totals_.download(values);
}

void ChemicalFieldGpu::download_vbf_sink_rates(
    Int spec, std::vector<double>& values) const {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  values.resize(static_cast<size_t>(ncells_));
  stage_d2h(values.data(), d_vbf_sink_rates_[static_cast<size_t>(spec)],
            static_cast<size_t>(ncells_));
}

double* ChemicalFieldGpu::vbf_sink_rate_device(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  return d_vbf_sink_rates_[static_cast<size_t>(spec)].data();
}

void ChemicalFieldGpu::reset_agent_counts() {
#ifndef GUTIBM_CUDA
  return;
#else
  if (!active_) return;
  cudaMemsetAsync(d_agent_counts_.data(), 0,
                  static_cast<size_t>(ncells_) * sizeof(int),
                  gpu_compute_stream());
#endif
}

int* ChemicalFieldGpu::agent_counts_device() {
  return active_ ? d_agent_counts_.data() : nullptr;
}

void ChemicalFieldGpu::reset_reaction_clip() {
#ifndef GUTIBM_CUDA
  return;
#else
  if (!active_) return;
  cudaMemset(d_reaction_clip_.data(), 0,
             static_cast<size_t>(nspec_) * sizeof(double));
#endif
}

void ChemicalFieldGpu::download_reaction_clip(ChemicalField& field) const {
#ifndef GUTIBM_CUDA
  (void)field;
  return;
#else
  if (!active_) return;
  gpu_sync_compute();
  std::vector values(static_cast<size_t>(nspec_), 0.0);
  d_reaction_clip_.download(values);
  for (Int s = 0; s < nspec_; ++s) {
    field.flux_accounting().add_reaction_clip(
        s, values[static_cast<size_t>(s)]);
  }
#endif
}

void ChemicalFieldGpu::sync_to_device(ChemicalField& field) {
  sync_concentrations_to_device(field);
  sync_reactions_to_device(field);
}

void ChemicalFieldGpu::sync_to_host(ChemicalField& field) {
  sync_concentrations_to_host(field);
  sync_reactions_to_host(field);
}

void ChemicalFieldGpu::sync_concentrations_to_device(ChemicalField& field) {
  if (!active_) return;
  for (Int s = 0; s < nspec_; ++s) {
    if (!field.host_conc_dirty(s)) {
      if (!gpu_residency_audit_enabled() || field.device_conc_dirty(s)) {
        continue;
      }
      std::vector<double> device_row(static_cast<size_t>(ncells_));
      stage_d2h(device_row.data(), d_conc_[static_cast<size_t>(s)],
                static_cast<size_t>(ncells_));
      const auto& host_row = field.raw_species_concentration(s);
      if (device_row.size() != host_row.size()) {
        std::ostringstream message;
        message << "GPU concentration residency size mismatch for species '"
                << field.spec(s).name << "' (index " << s << "): host row has "
                << host_row.size() << " cells, device row has "
                << device_row.size() << " cells";
        throw SimulationError(message.str());
      }
      for (size_t cell = 0; cell < host_row.size(); ++cell) {
        if (std::memcmp(&host_row[cell], &device_row[cell],
                        sizeof(double)) == 0) {
          continue;
        }
        throw SimulationError(std::format(
            "GPU concentration residency mismatch for species '{}' (index {})"
            " at cell {}: host={:.17g}, device={:.17g}",
            field.spec(s).name, s, cell, host_row[cell], device_row[cell]));
      }
      continue;
    }
    const auto& row = field.raw_species_concentration(s);
    stage_h2d(d_conc_[static_cast<size_t>(s)], row.data(), row.size());
    field.clear_host_conc_dirty(s);
    field.clear_device_conc_dirty(s);
  }
}

void ChemicalFieldGpu::sync_reactions_to_device(ChemicalField& field) {
  if (!active_) return;
#ifndef GUTIBM_CUDA
  (void)field;
  return;
#else
  GpuTransferSite site("chem_reactions");
  if (!reaction_residency_enabled()) {
    for (Int s = 0; s < nspec_; ++s) {
      const auto& row = field.species_reaction(s);
      stage_h2d(d_reac_[static_cast<size_t>(s)], row.data(), row.size());
      field.clear_host_reac_dirty(s);
    }
    reactions_pending_ = true;
    validate_reaction_device_state(field);
    return;
  }
  for (Int s = 0; s < nspec_; ++s) {
    if (!field.host_reac_dirty(s)) continue;
    const auto& row = field.species_reaction(s);
    stage_h2d(d_reaction_scratch_, row.data(), row.size());
    gpu::launch_add_into_kernel(
        d_reac_[static_cast<size_t>(s)].data(),
        d_reaction_scratch_.data(), ncells_, gpu_compute_stream());
    // The scratch buffer is reused for every species. Synchronize before
    // staging the next row so the previous add kernel has finished reading it.
    gpu_sync_compute();
    gpu_check_error("add_into_kernel");
    auto& mutable_row = field.mutable_species_reaction(s);
    std::ranges::fill(mutable_row, 0.0);
    field.clear_host_reac_dirty(s);
    reactions_pending_ = true;
  }
  validate_reaction_device_state(field);
#endif
}

void ChemicalFieldGpu::download_species_for_host_read(
    const ChemicalField& field, Int spec) const {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  auto& row = field.raw_mutable_species_concentration(spec);
  if (static_cast<Int>(row.size()) != ncells_) {
    row.resize(static_cast<size_t>(ncells_));
  }
  stage_d2h(row.data(), d_conc_[static_cast<size_t>(spec)], row.size());
}

void ChemicalFieldGpu::sync_concentrations_to_host(ChemicalField& field) {
  if (!active_) return;
  const bool residency = device_conc_residency_enabled();
  const bool any_dirty = field.any_device_conc_dirty();
  for (Int s = 0; s < nspec_; ++s) {
    if (residency && any_dirty && !field.device_conc_dirty(s)) {
      continue;
    }
    download_species_for_host_read(field, s);
    field.clear_device_conc_dirty(s);
    field.clear_host_conc_dirty(s);
  }
}

void ChemicalFieldGpu::sync_reactions_to_host(ChemicalField& field) {
  if (!active_) return;
  if (reaction_residency_enabled()) {
    materialize_reactions_on_host(field);
    return;
  }
  GpuTransferSite site("chem_reactions");
  for (Int s = 0; s < nspec_; ++s) {
    auto& row = field.mutable_species_reaction(s);
    stage_d2h(row.data(), d_reac_[static_cast<size_t>(s)], row.size());
    field.clear_host_reac_dirty(s);
  }
}

void ChemicalFieldGpu::accumulate_reactions_to_host(ChemicalField& field) {
  if (!active_) return;
  if (reaction_residency_enabled()) {
    (void)field;
    reactions_pending_ = true;
    return;
  }
  GpuTransferSite site("chem_reactions");
  std::vector<double> device_reactions(static_cast<size_t>(ncells_));
  for (Int s = 0; s < nspec_; ++s) {
    stage_d2h(device_reactions.data(), d_reac_[static_cast<size_t>(s)],
              static_cast<size_t>(ncells_));
    for (Int c = 0; c < ncells_; ++c) {
      field.reac(s, c) += device_reactions[static_cast<size_t>(c)];
    }
  }
  zero_reactions_on_device();
}

void ChemicalFieldGpu::materialize_reactions_on_host(ChemicalField& field) {
  if (!active_) return;
  if (!reaction_residency_enabled()) {
    sync_reactions_to_host(field);
    return;
  }
  if (!reactions_pending_) return;
  GpuTransferSite site("chem_reactions");
  std::vector<double> device_reactions(static_cast<size_t>(ncells_));
  for (Int s = 0; s < nspec_; ++s) {
    stage_d2h(device_reactions.data(), d_reac_[static_cast<size_t>(s)],
              static_cast<size_t>(ncells_));
    auto& row = field.mutable_species_reaction(s);
    for (Int c = 0; c < ncells_; ++c) {
      row[static_cast<size_t>(c)] +=
          device_reactions[static_cast<size_t>(c)];
    }
  }
  zero_reactions_on_device();
}

void ChemicalFieldGpu::sync_species_concentrations_to_host(ChemicalField& field,
                                                           Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  if (device_conc_residency_enabled()) {
    // Defer the D2H copy until a host consumer actually reads `spec` via
    // ChemicalField lazy materialization; GPU-only consumers pay zero bytes.
    field.mark_device_conc_dirty(spec);
    return;
  }
  download_species_for_host_read(field, spec);
  field.clear_device_conc_dirty(spec);
  field.clear_host_conc_dirty(spec);
}

void ChemicalFieldGpu::sync_species_concentrations_to_device(
    ChemicalField& field, Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  const auto& row = field.raw_species_concentration(spec);
  stage_h2d(d_conc_[static_cast<size_t>(spec)], row.data(), row.size());
  field.clear_host_conc_dirty(spec);
  field.clear_device_conc_dirty(spec);
}

void ChemicalFieldGpu::zero_species_concentration_on_device(Int spec) {
#ifndef GUTIBM_CUDA
  (void)spec;
  return;
#else
  if (!active_ || spec < 0 || spec >= nspec_) return;
  cudaMemset(d_conc_[static_cast<size_t>(spec)].data(), 0,
             static_cast<size_t>(ncells_) * sizeof(double));
#endif
}

void ChemicalFieldGpu::zero_reactions_on_device() {
  invalidate_all_prescribed_device();
#ifndef GUTIBM_CUDA
  reactions_pending_ = false;
  return;
#else
  if (!active_) {
    reactions_pending_ = false;
    return;
  }
  for (Int s = 0; s < nspec_; ++s) {
    cudaMemset(d_reac_[static_cast<size_t>(s)].data(), 0,
               static_cast<size_t>(ncells_) * sizeof(double));
  }
  reactions_pending_ = false;
#endif
}

void ChemicalFieldGpu::audit_reactions(const ChemicalField& field) const {
  validate_reaction_device_state(field);
}

void ChemicalFieldGpu::validate_reaction_device_state(
    const ChemicalField& field) const {
  if (!gpu_residency_audit_enabled() || !reactions_pending_) return;
  for (Int s = 0; s < nspec_; ++s) {
    if (field.host_reac_dirty(s)) {
      throw SimulationError(std::format(
          "reaction residency audit: host reaction species {} is dirty while"
          " device reactions are authoritative", s));
    }
  }
}

bool ChemicalFieldGpu::apply_reactions(double dt, const Domain& domain) {
  (void)domain;
#ifndef GUTIBM_CUDA
  (void)dt;
  return false;
#else
  if (!active_) return false;
  reset_reaction_clip();
  for (Int s = 0; s < nspec_; ++s) {
    gpu::launch_field_update_kernel(
        d_conc_[static_cast<size_t>(s)].data(),
        d_reac_[static_cast<size_t>(s)].data(),
        ncells_, 1, dt,
        d_reaction_clip_.data() + static_cast<size_t>(s),
        domain.cell_volume(), storage_nx_,
        global_ny_, global_nz_,
        slab_mode_ ? halo_width_ : 0,
        slab_mode_ ? halo_width_ + (owned_x_end_ - owned_x_begin_) : global_nx_,
        gpu_compute_stream());
  }
  gpu_sync_compute();
  gpu_check_error("field_update_kernel");
  return true;
#endif
}

bool ChemicalFieldGpu::apply_diffusion(const Domain& domain,
                                       ChemicalField& field,
                                       Real dt) {
#ifndef GUTIBM_CUDA
  (void)domain;
  (void)field;
  (void)dt;
  return false;
#else
  if (!active_) return false;

  if (const int max_line = gpu::diffusion_max_line_length();
      !diffusion_all_species_within(domain, field, max_line)) {
    if (!diffusion_fallback_warning_emitted_) {
      diffusion_fallback_warning_emitted_ = true;
      warn_diffusion_line_length_fallback(domain, field, max_line);
    }
    return false;
  }

  // Stage 0 verification bridge (PR-S0-2): luminal Robin boundaries (including
  // matched DtN O2 presets) fall back to the CPU Z-tridiagonal solver before
  // launching any species so diffusion cannot split partially between device
  // and host; see ChemicalField::apply_diffusion_gpu for the F0-1 >20% trigger.
  for (Int s = 0; s < nspec_; ++s) {
    const ChemicalSpec& spec = field.spec(s);
    if (spec.diffuses() && spec.luminal_robin_enabled) {
      return false;
    }
  }

  bool applied = false;
  d_boundary_injected_.zero();
  const Int owned_storage_begin = owned_storage_x_begin();
  const Int owned_storage_end = owned_storage_x_end();
  for (Int s = 0; s < nspec_; ++s) {
    if (field.spec(s).delivery_enabled) continue;
    bool species_applied = false;
    if (slab_mode_) {
      GpuSlabDiffusionContext context{
          field, s, storage_nx_, owned_storage_begin, owned_storage_end};
      species_applied = gpu_apply_species_diffusion_slab_device(
          domain, field.spec(s), d_conc_[static_cast<size_t>(s)].data(),
          d_boundary_injected_.data() + s, dt, context);
    } else {
      species_applied = gpu_apply_species_diffusion_device(
          domain, field.spec(s), d_conc_[static_cast<size_t>(s)].data(),
          d_boundary_injected_.data() + s, dt);
    }
    if (species_applied) {
      field.mark_device_conc_dirty(s);
      applied = true;
    }
  }

  if (applied) {
    gpu_sync_compute();
    gpu_check_error("ChemicalFieldGpu::apply_diffusion");
    std::vector injected(static_cast<size_t>(nspec_), 0.0);
    d_boundary_injected_.download(injected);
    for (Int s = 0; s < nspec_; ++s) {
      field.flux_accounting().add_boundary(s, injected[static_cast<size_t>(s)]);
    }
  }
  return applied;
#endif
}

bool ChemicalFieldGpu::apply_delivery_species(
    const Domain& domain, const ChemicalSpec& spec, Int species, Real dt,
    bool prescribed_active) {
#ifndef GUTIBM_CUDA
  (void)domain;
  (void)spec;
  (void)species;
  (void)dt;
  (void)prescribed_active;
  return false;
#else
  if (!active_ || species < 0 || species >= nspec_) return false;
  ensure_delivery_buffers();
  if (const cudaError_t realized_status = cudaMemset(
          d_delivery_realized_.data(), 0,
          static_cast<size_t>(ncells_) * sizeof(double));
      realized_status != cudaSuccess) {
    throw Error(std::string("delivery realized memset: ")
                + cudaGetErrorString(realized_status));
  }
  if (const cudaError_t gradient_status = cudaMemset(
          d_delivery_gradient_source_.data(), 0, sizeof(double));
      gradient_status != cudaSuccess) {
    throw Error(std::string("delivery gradient memset: ")
                + cudaGetErrorString(gradient_status));
  }
  if (const cudaError_t clip_status = cudaMemset(
          d_delivery_reaction_clip_.data(), 0, sizeof(double));
      clip_status != cudaSuccess) {
    throw Error(std::string("delivery reaction-clip memset: ")
                + cudaGetErrorString(clip_status));
  }
  return gpu_apply_species_delivery_device(
      domain, spec, d_conc_[static_cast<size_t>(species)].data(),
      d_delivery_sink_.data(), d_delivery_prescribed_.data(),
      d_delivery_realized_.data(),
      d_boundary_injected_.data() + static_cast<size_t>(species),
      d_delivery_gradient_source_.data(), d_delivery_reaction_clip_.data(),
      dt, prescribed_active);
#endif
}

void ChemicalFieldGpu::prepare_delivery_species(
    Int spec, const std::vector<Real>& sink,
    const std::vector<Real>& prescribed,
    bool has_sink_rate) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  ensure_delivery_buffers();
  GpuTransferSite site("delivery");
#ifdef GUTIBM_CUDA
  if (!has_sink_rate) {
    if (const cudaError_t sink_status = cudaMemset(
            d_delivery_sink_.data(), 0,
            static_cast<size_t>(ncells_) * sizeof(double));
        sink_status != cudaSuccess) {
      throw Error(std::string("delivery sink memset: ")
                  + cudaGetErrorString(sink_status));
    }
  } else {
    stage_h2d(d_delivery_sink_, sink.data(), sink.size());
  }
#else
  (void)has_sink_rate;
  stage_h2d(d_delivery_sink_, sink.data(), sink.size());
#endif
#ifdef GUTIBM_CUDA
  if (const auto spec_index = static_cast<size_t>(spec);
      spec_index < prescribed_pre_diffusion_device_valid_.size()
      && prescribed_pre_diffusion_device_valid_[spec_index] != 0
      && d_prescribed_sink_[spec_index].size()
             == static_cast<size_t>(ncells_)) {
    if (const cudaError_t copy_status = cudaMemcpy(
            d_delivery_prescribed_.data(),
            d_prescribed_sink_[spec_index].data(),
            static_cast<size_t>(ncells_) * sizeof(double),
            cudaMemcpyDeviceToDevice);
        copy_status != cudaSuccess) {
      throw Error(std::string("delivery prescribed D2D copy: ")
                  + cudaGetErrorString(copy_status));
    }
  } else {
    stage_h2d(d_delivery_prescribed_, prescribed.data(), prescribed.size());
  }
#else
  stage_h2d(d_delivery_prescribed_, prescribed.data(), prescribed.size());
#endif
#ifdef GUTIBM_CUDA
  if (const cudaError_t realized_status = cudaMemset(
          d_delivery_realized_.data(), 0,
          static_cast<size_t>(ncells_) * sizeof(double));
      realized_status != cudaSuccess) {
    throw Error(std::string("delivery realized memset: ")
                + cudaGetErrorString(realized_status));
  }
  if (const cudaError_t gradient_status = cudaMemset(
          d_delivery_gradient_source_.data(), 0, sizeof(double));
      gradient_status != cudaSuccess) {
    throw Error(std::string("delivery gradient memset: ")
                + cudaGetErrorString(gradient_status));
  }
#endif
}

void ChemicalFieldGpu::snapshot_delivery_species(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  ensure_delivery_buffers();
#ifdef GUTIBM_CUDA
  const size_t bytes = static_cast<size_t>(ncells_) * sizeof(double);
  if (const cudaError_t concentration_status = cudaMemcpy(
          d_delivery_concentration_backup_.data(),
          d_conc_[static_cast<size_t>(spec)].data(), bytes,
          cudaMemcpyDeviceToDevice);
      concentration_status != cudaSuccess) {
    throw Error(std::string("delivery concentration snapshot: ")
                + cudaGetErrorString(concentration_status));
  }
  if (const cudaError_t realized_status = cudaMemcpy(
          d_delivery_realized_backup_.data(), d_delivery_realized_.data(),
          bytes, cudaMemcpyDeviceToDevice);
      realized_status != cudaSuccess) {
    throw Error(std::string("delivery realized snapshot: ")
                + cudaGetErrorString(realized_status));
  }
#endif
}

void ChemicalFieldGpu::restore_delivery_species(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  ensure_delivery_buffers();
#ifdef GUTIBM_CUDA
  const size_t bytes = static_cast<size_t>(ncells_) * sizeof(double);
  if (const cudaError_t concentration_status = cudaMemcpy(
          d_conc_[static_cast<size_t>(spec)].data(),
          d_delivery_concentration_backup_.data(), bytes,
          cudaMemcpyDeviceToDevice);
      concentration_status != cudaSuccess) {
    throw Error(std::string("delivery concentration restore: ")
                + cudaGetErrorString(concentration_status));
  }
  if (const cudaError_t realized_status = cudaMemcpy(
          d_delivery_realized_.data(), d_delivery_realized_backup_.data(),
          bytes, cudaMemcpyDeviceToDevice);
      realized_status != cudaSuccess) {
    throw Error(std::string("delivery realized restore: ")
                + cudaGetErrorString(realized_status));
  }
#endif
}

void ChemicalFieldGpu::restore_delivery_original(Int spec) {
  restore_delivery_species(spec);
}

void ChemicalFieldGpu::upload_delivery_concentration(
    Int spec, const std::vector<Real>& concentration) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  GpuTransferSite site("delivery");
  stage_h2d(d_conc_[static_cast<size_t>(spec)],
            concentration.data(), concentration.size());
}

void ChemicalFieldGpu::upload_delivery_prescribed(
    const std::vector<Real>& prescribed) {
  if (!active_) return;
  ensure_delivery_buffers();
  GpuTransferSite site("delivery");
  stage_h2d(d_delivery_prescribed_, prescribed.data(), prescribed.size());
}

double* ChemicalFieldGpu::prepare_prescribed_sink_device(Int spec) {
#ifndef GUTIBM_CUDA
  (void)spec;
  return nullptr;
#else
  if (!active_ || spec < 0 || spec >= nspec_ || ncells_ <= 0) return nullptr;
  const auto index = static_cast<size_t>(spec);
  if (d_prescribed_sink_.size() != static_cast<size_t>(nspec_)) {
    d_prescribed_sink_.resize(static_cast<size_t>(nspec_));
    prescribed_pre_diffusion_device_valid_.assign(
        static_cast<size_t>(nspec_), 0);
    prescribed_post_diffusion_device_valid_.assign(
        static_cast<size_t>(nspec_), 0);
  }
  auto& buffer = d_prescribed_sink_[index];
  if (buffer.size() != static_cast<size_t>(ncells_)) {
    buffer.allocate(static_cast<size_t>(ncells_));
  }
  buffer.zero();
  prescribed_pre_diffusion_device_valid_[index] = 0;
  prescribed_post_diffusion_device_valid_[index] = 0;
  return buffer.data();
#endif
}

void ChemicalFieldGpu::download_prescribed_sink_device(
    Int spec, std::vector<Real>& host) const {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  const auto index = static_cast<size_t>(spec);
  if (index >= d_prescribed_sink_.size()
      || d_prescribed_sink_[index].size() != static_cast<size_t>(ncells_)) {
    host.assign(static_cast<size_t>(ncells_), 0.0);
    return;
  }
  GpuTransferSite site("delivery");
  host.resize(static_cast<size_t>(ncells_));
  stage_d2h(host.data(), d_prescribed_sink_[index], host.size());
}

void ChemicalFieldGpu::mark_prescribed_pre_diffusion_device_valid(
    Int spec, bool valid) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  const auto index = static_cast<size_t>(spec);
  if (index >= prescribed_pre_diffusion_device_valid_.size()) return;
  prescribed_pre_diffusion_device_valid_[index] = valid ? 1 : 0;
  if (!valid) {
    prescribed_post_diffusion_device_valid_[index] = 0;
  }
}

void ChemicalFieldGpu::invalidate_prescribed_device(Int spec) {
  if (spec < 0 || spec >= nspec_) return;
  const auto index = static_cast<size_t>(spec);
  if (index < prescribed_pre_diffusion_device_valid_.size()) {
    prescribed_pre_diffusion_device_valid_[index] = 0;
  }
  if (index < prescribed_post_diffusion_device_valid_.size()) {
    prescribed_post_diffusion_device_valid_[index] = 0;
  }
}

void ChemicalFieldGpu::invalidate_all_prescribed_device() {
  std::ranges::fill(prescribed_pre_diffusion_device_valid_,
                    static_cast<uint8_t>(0));
  std::ranges::fill(prescribed_post_diffusion_device_valid_,
                    static_cast<uint8_t>(0));
}

void ChemicalFieldGpu::cache_post_diffusion_prescribed_device(Int spec) {
#ifndef GUTIBM_CUDA
  (void)spec;
#else
  if (!active_ || spec < 0 || spec >= nspec_ || ncells_ <= 0) return;
  ensure_delivery_buffers();
  const auto index = static_cast<size_t>(spec);
  if (d_prescribed_sink_.size() != static_cast<size_t>(nspec_)) {
    d_prescribed_sink_.resize(static_cast<size_t>(nspec_));
    prescribed_pre_diffusion_device_valid_.assign(
        static_cast<size_t>(nspec_), 0);
    prescribed_post_diffusion_device_valid_.assign(
        static_cast<size_t>(nspec_), 0);
  }
  auto& dst = d_prescribed_sink_[index];
  if (dst.size() != static_cast<size_t>(ncells_)) {
    dst.allocate(static_cast<size_t>(ncells_));
  }
  if (const cudaError_t copy_status = cudaMemcpy(
          dst.data(), d_delivery_prescribed_.data(),
          static_cast<size_t>(ncells_) * sizeof(double),
          cudaMemcpyDeviceToDevice);
      copy_status != cudaSuccess) {
    throw Error(std::string("delivery post-diffusion prescribed D2D copy: ")
                + cudaGetErrorString(copy_status));
  }
  prescribed_post_diffusion_device_valid_[index] = 1;
#endif
}

const double* ChemicalFieldGpu::post_diffusion_prescribed_device(
    Int spec) const {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  const auto index = static_cast<size_t>(spec);
  if (index >= prescribed_post_diffusion_device_valid_.size()
      || prescribed_post_diffusion_device_valid_[index] == 0
      || index >= d_prescribed_sink_.size()
      || d_prescribed_sink_[index].size() != static_cast<size_t>(ncells_)) {
    return nullptr;
  }
  return d_prescribed_sink_[index].data();
}

Real ChemicalFieldGpu::download_delivery_gradient_source() const {
  if (!active_) return 0.0;
  GpuTransferSite site("delivery");
  gpu_sync_compute();
  double value = 0.0;
  d_delivery_gradient_source_.download(&value, 1);
  return value;
}

Real ChemicalFieldGpu::download_delivery_reaction_clip() const {
  if (!active_) return 0.0;
  GpuTransferSite site("delivery");
  gpu_sync_compute();
  double clipped = 0.0;
  d_delivery_reaction_clip_.download(&clipped, 1);
  return clipped;
}

void ChemicalFieldGpu::download_delivery_species(
    Int spec, std::vector<Real>& concentration,
    std::vector<Real>& realized) const {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  GpuTransferSite site("delivery");
  gpu_sync_compute();
  concentration.resize(static_cast<size_t>(ncells_));
  realized.resize(static_cast<size_t>(ncells_));
  stage_d2h(concentration.data(), d_conc_[static_cast<size_t>(spec)],
            concentration.size());
  stage_d2h(realized.data(), d_delivery_realized_, realized.size());
}

void ChemicalFieldGpu::download_delivery_realized(
    Int spec, std::vector<Real>& realized) const {
  if (!active_ || spec < 0 || spec >= nspec_) return;
  GpuTransferSite site("delivery");
  gpu_sync_compute();
  realized.resize(static_cast<size_t>(ncells_));
  stage_d2h(realized.data(), d_delivery_realized_, realized.size());
}

bool ChemicalFieldGpu::delivery_has_negative(Int spec) {
#ifndef GUTIBM_CUDA
  (void)spec;
  delivery_negative_count_host_ = 0;
  delivery_negative_count_spec_ = -1;
  return false;
#else
  if (!active_ || spec < 0 || spec >= nspec_) {
    delivery_negative_count_host_ = 0;
    delivery_negative_count_spec_ = -1;
    return false;
  }
  ensure_delivery_buffers();
  GpuTransferSite site("delivery");
  if (const cudaError_t status = cudaMemset(
          d_delivery_negative_count_.data(), 0,
          sizeof(unsigned long long));
      status != cudaSuccess) {
    throw Error(std::string("delivery negative-count memset: ")
                + cudaGetErrorString(status));
  }
  gpu::launch_count_negative_kernel(
      d_conc_[static_cast<size_t>(spec)].data(), storage_nx_, global_ny_,
      global_nz_, owned_storage_x_begin(), owned_storage_x_end(),
      d_delivery_negative_count_.data(), gpu_compute_stream());
  gpu_sync_compute();
  gpu_check_error("delivery negative-count kernel");
  d_delivery_negative_count_.download(&delivery_negative_count_host_, 1);
  delivery_negative_count_spec_ = spec;
  return delivery_negative_count_host_ != 0;
#endif
}

Real ChemicalFieldGpu::delivery_negative_fraction(Int spec) const {
#ifndef GUTIBM_CUDA
  (void)spec;
  return 0.0;
#else
  if (!active_ || spec < 0 || spec >= nspec_) return 0.0;
  assert(delivery_negative_count_spec_ == spec);
  const auto owned_cells = static_cast<unsigned long long>(
      owned_x_end_ - owned_x_begin_) * static_cast<unsigned long long>(
      global_ny_) * static_cast<unsigned long long>(global_nz_);
  assert(owned_cells > 0);
  return static_cast<Real>(delivery_negative_count_host_)
      / static_cast<Real>(owned_cells);
#endif
}

void ChemicalFieldGpu::reset_delivery_boundary(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return;
#ifdef GUTIBM_CUDA
  if (const cudaError_t status = cudaMemset(
          d_boundary_injected_.data() + static_cast<size_t>(spec), 0,
          sizeof(double));
      status != cudaSuccess) {
    throw Error(std::string("delivery boundary reset: ")
                + cudaGetErrorString(status));
  }
#endif
}

Real ChemicalFieldGpu::download_delivery_boundary(Int spec) const {
  if (!active_ || spec < 0 || spec >= nspec_) return 0.0;
  GpuTransferSite site("delivery");
  gpu_sync_compute();
  std::vector values(static_cast<size_t>(nspec_), 0.0);
  d_boundary_injected_.download(values);
  return values[static_cast<size_t>(spec)];
}

bool ChemicalFieldGpu::apply_boundaries(const Domain& domain,
                                        ChemicalField& field) {
#ifndef GUTIBM_CUDA
  (void)domain;
  (void)field;
  return false;
#else
  if (!active_) return false;

  const int nx = storage_nx_;
  const int ny = domain.ny();
  const int nz = domain.nz();
  const Int owned_storage_begin = owned_storage_x_begin();
  const Int owned_storage_end = owned_storage_x_end();

  std::vector zero(static_cast<size_t>(nspec_), 0.0);
  d_boundary_injected_.upload(zero);
  for (Int s = 0; s < nspec_; ++s) {
    const ChemicalSpec& spec = field.spec(s);
    if (spec.bulk_chemostat_mode) continue;
    double* d_conc = d_conc_[static_cast<size_t>(s)].data();
    bool touched = false;
    const bool qssa_toxin = species::is_toxin_species(spec.name);
    if (!qssa_toxin && spec.epithelial_boundary_mode
        == EpithelialBoundaryMode::Dirichlet) {
      gpu::launch_set_epithelial_boundary(
          d_conc, nx, ny, owned_storage_begin, owned_storage_end,
          spec.boundary_conc, domain.cell_volume(),
          d_boundary_injected_.data() + s, gpu_compute_stream());
      touched = true;
    }
    if (!qssa_toxin && !spec.diffusion_enabled
        && spec.name != species::MUCIN && nz >= 2) {
      gpu::launch_set_luminal_neumann(
          d_conc, nx, ny, nz,
          owned_storage_begin, owned_storage_end,
          gpu_compute_stream());
      touched = true;
    }
    if (touched) {
      field.mark_device_conc_dirty(s);
    }
  }

  gpu_sync_compute();
  gpu_check_error("ChemicalFieldGpu::apply_boundaries");
  std::vector injected(static_cast<size_t>(nspec_), 0.0);
  d_boundary_injected_.download(injected);
  for (Int s = 0; s < nspec_; ++s) {
    field.flux_accounting().add_boundary(s, injected[static_cast<size_t>(s)]);
  }
  return true;
#endif
}

double* ChemicalFieldGpu::conc_device(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  return d_conc_[static_cast<size_t>(spec)].data();
}

const double* ChemicalFieldGpu::conc_device(Int spec) const {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  return d_conc_[static_cast<size_t>(spec)].data();
}

double* ChemicalFieldGpu::reac_device(Int spec) {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  return d_reac_[static_cast<size_t>(spec)].data();
}

const double* ChemicalFieldGpu::reac_device(Int spec) const {
  if (!active_ || spec < 0 || spec >= nspec_) return nullptr;
  return d_reac_[static_cast<size_t>(spec)].data();
}

bool ChemicalFieldGpu::try_sum_reactions_on_device(ChemicalField& field) {
#ifndef GUTIBM_CUDA
  (void)field;
  return false;
#else
  (void)field;
  if (!active_) return false;
  if (slab_mode_) return false;

#ifdef GUTIBM_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (!initialized || finalized) return false;

  int ranks = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  if (ranks <= 1) return false;
#endif

  if (const char* env = std::getenv("GUTIBM_CUDA_AWARE_MPI");
      env == nullptr || (env[0] != '1' && env[0] != 't' && env[0] != 'T')) {
    return false;
  }
  if (!cuda_aware_mpi_runtime_available()) {
    return false;
  }

  validate_reaction_device_state(field);
  for (Int s = 0; s < nspec_; ++s) {
    double* d_reac = reac_device(s);
    if (d_reac == nullptr) return false;
#ifdef GUTIBM_MPI
    MPI_Allreduce(MPI_IN_PLACE, d_reac, ncells_, MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
#endif
  }

  return true;
#endif
}

}  // namespace gutibm
