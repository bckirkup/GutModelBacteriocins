/* -----------------------------------------------------------------------
   GutIBM – HDF5 snapshot reader
   Mirrors the dataset layout produced by HDF5Writer.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_HDF5_READER_H
#define GUTIBM_HDF5_READER_H

#include "types.h"
#include "step_events.h"
#include "chemical_field.h"
#include "qssa_solver.h"
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace gutibm {

struct HDF5CheckpointMetadata {
  Int   step         = 0;
  Real  time         = 0.0;
  Int   num_agents   = 0;
  Int   num_lineages = 0;
  Int   event_window_start_step = 0;
  Int   event_window_end_step = 0;
  Real  event_window_start_time = 0.0;
  Real  event_window_end_time = 0.0;
  StepEvents interval_events;
  StepEvents cumulative_events;
  NutrientFluxAccounting flux_accounting;
  Vec3 grid_spacing = {0.0, 0.0, 0.0};
  bool has_grid_spacing = false;
  // Optional RNG / restart state (absent in legacy checkpoints).
  bool has_rng_state = false;
  bool has_rng_seed = false;
  uint64_t rng_seed = 0;
  std::vector<std::string> simulation_rng_states;
  std::string immigration_rng_state;
  Int immigration_start_step = 0;
  bool has_immigration_start_step = false;
  bool has_immigration_enabled = false;
  bool immigration_was_enabled = false;
  std::vector<int64_t> next_tags;
  bool has_toxin_bursts = false;
  std::vector<ToxinBurstSource> toxin_bursts;
};

struct HDF5CheckpointAgents {
  std::vector<int64_t> id;
  std::vector<int32_t> type;
  std::vector<int32_t> state;
  std::vector<double>  x;
  std::vector<double>  y;
  std::vector<double>  z;
  std::vector<double>  radius;
  std::vector<double>  biomass;
  std::vector<double>  mu;
  // Optional (empty when absent in older checkpoints).
  std::vector<double>  mu_max;
  std::vector<double>  can_utilize_carbon2;
  std::vector<double>  realized_fermentation_fraction;
  std::vector<double>  respired_oxygen_rate;
  std::vector<int32_t> in_crypt;
  std::vector<int32_t> microcin_penalty_applied;
  std::vector<int32_t> has_prophage_immunity;
  std::vector<int32_t> has_inducible_prophage;
  std::vector<int32_t> prophage_induced;
  std::vector<int32_t> mucosal_attached;
  std::vector<double>  mass;
  std::vector<double>  outer_radius;
  std::vector<double>  age;
  std::vector<double>  sos_timer;
  std::vector<double>  prophage_lysis_timer;
  std::vector<double>  death_time;
  std::vector<double>  pending_growth_chemistry_biomass;
  std::vector<double>  receptor_expr;       // N * NUM_RECEPTORS
  std::vector<double>  receptor_expr_base;  // N * NUM_RECEPTORS
  std::vector<double>  motility_dir_x;
  std::vector<double>  motility_dir_y;
  std::vector<double>  motility_dir_z;
  std::vector<double>  motility_swim_speed;
  std::vector<double>  motility_run_timer;
  std::vector<int32_t> motility_is_stopped;
  std::vector<double>  motility_stop_timer;
  std::vector<double>  motility_prev_carbon;
  std::vector<double>  motility_prev_oxygen;
  std::vector<double>  motility_prev_ai2;
  std::vector<double>  sampled_nuclease_conc;  // N * 4 (BtuB, FepA, CirA, FhuA)
  std::vector<int64_t> lineage;
};

struct HDF5CheckpointLineage {
  std::vector<double>  btuB_expression;
  std::vector<double>  fepA_expression;
  std::vector<int32_t> num_bi_loci;
  std::vector<int32_t> generation;
};

struct HDF5CheckpointGenome {
  bool present = false;

  std::vector<int64_t> parent_id;
  std::vector<int32_t> mutations;
  std::vector<int32_t> has_conjugative_plasmid;
  std::vector<double>  plasmid_cost_amelioration;
  std::vector<int32_t> cdi_type;
  std::vector<int32_t> cdi_immunity;
  std::vector<double>  receptor_expression;  // N * NUM_RECEPTORS, row-major
  std::vector<double>  toxin_affinity;
  std::vector<double>  ligand_affinity;

  // Flat BI locus arrays (length = sum of num_bi_loci)
  std::vector<int32_t> bi_toxin_id;
  std::vector<int32_t> bi_immunity_id;
  std::vector<int32_t> bi_target;
  std::vector<int32_t> bi_bclass;
  std::vector<int32_t> bi_release_mode;
  std::vector<double>  bi_pI;
  std::vector<double>  bi_diff_coeff;
  std::vector<double>  bi_retardation;
  std::vector<double>  bi_molecular_weight;
  std::vector<double>  bi_immunity_binding_affinity;
  // Optional BI locus fields (empty when absent in older checkpoints).
  std::vector<double>  bi_protease_half_life;
  std::vector<int32_t> bi_is_nuclease;
  std::vector<double>  bi_burst_size;
  std::vector<double>  bi_phage_induction_rate;
  std::vector<double>  bi_phage_burst_size;
  std::vector<double>  bi_phage_lysogeny_rate;
};

struct HDF5CheckpointGrid {
  std::map<std::string, std::vector<double>, std::less<>> species;
};

struct HDF5CheckpointSnapshot {
  std::string              step_name;
  HDF5CheckpointMetadata   metadata;
  HDF5CheckpointAgents     agents;
  HDF5CheckpointLineage    lineage;
  HDF5CheckpointGenome     genome;
  HDF5CheckpointGrid       grid;
};

class HDF5Reader {
 public:
  HDF5Reader() = default;
  ~HDF5Reader();

  HDF5Reader(const HDF5Reader&) = delete;
  HDF5Reader& operator=(const HDF5Reader&) = delete;

  bool open(const std::string& filename);
  void close();

  bool is_open() const { return open_; }

  std::vector<std::string> list_steps() const;
  std::string latest_step() const;

  HDF5CheckpointSnapshot load_step(const std::string& step_name) const;

  // Convenience: open, load latest (or named) step, close.
  static HDF5CheckpointSnapshot load_snapshot(
      const std::string& filename,
      const std::string& step_name = "");

 private:
  bool open_ = false;
  std::string filename_;

#ifdef GUTIBM_HDF5
  int64_t file_id_ = -1;
#endif
};

}  // namespace gutibm

#endif  // GUTIBM_HDF5_READER_H
