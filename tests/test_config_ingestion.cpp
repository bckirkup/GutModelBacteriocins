/* -----------------------------------------------------------------------
   GutIBM – Exhaustive config-ingestion tracking test

   Guarantees that EVERY input variable accepted by the config parser is
   actually plumbed into SimulationConfig (the struct Simulation::init
   consumes). For each key we set a non-default sentinel value and assert:
     1. the value lands in the expected SimulationConfig field, and
     2. the field differs from its default (i.e. the key is not dead-wired
        to a constant / silently ignored).

   Both parser entry points are exercised:
     - InputParser::apply_flat_key (used by the legacy line parser and by
       the JSON scalar path), and
     - the full JSON document path (InputParser::parse), which routes
       scalars through ConfigJson::apply_json_scalar -> apply_flat_key.

   A completeness guard scans the parser sources for every `key == "..."`
   literal and asserts the set of parsed keys is exactly the set covered
   here — so adding a new config key without a probe fails CI, and removing
   a key's wiring (regression) also fails CI.
   ----------------------------------------------------------------------- */

#include "input_parser.h"
#include "config_json.h"
#include "error.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#ifndef GUTIBM_SOURCE_DIR
#define GUTIBM_SOURCE_DIR "."
#endif

using namespace gutibm;

namespace {

struct FailureCounter {
  int value = 0;
};

FailureCounter& failure_counter() {
  static FailureCounter counter;
  return counter;
}

void record_failure(const std::string& msg) {
  std::cerr << "FAIL: " << msg << "\n";
  ++failure_counter().value;
}

void expect(bool cond, const std::string& msg) {
  if (!cond) record_failure(msg);
}

enum class Kind { Real, Int, Bool, Str };

using RealGet = std::function<double(const SimulationConfig&)>;
using IntGet = std::function<long long(const SimulationConfig&)>;
using BoolGet = std::function<bool(const SimulationConfig&)>;
using StrGet = std::function<std::string(const SimulationConfig&)>;

// A single tracked input variable and how to read it back out of the config.
struct Probe {
  std::string key;
  Kind kind = Kind::Real;
  bool primary = true;  // include in the combined full-document JSON test
  RealGet gr;
  IntGet gi;
  BoolGet gb;
  StrGet gs;
  std::string sval;  // sentinel for string keys
  double real_sentinel = std::numeric_limits<double>::quiet_NaN();
  long long int_sentinel = 0;
  bool has_int_sentinel = false;
};

Probe R(std::string key, RealGet g, bool primary = true) {
  Probe p;
  p.key = std::move(key);
  p.kind = Kind::Real;
  p.primary = primary;
  p.gr = std::move(g);
  return p;
}

Probe R(std::string key, RealGet g, double sentinel, bool primary = true) {
  Probe p = R(std::move(key), std::move(g), primary);
  p.real_sentinel = sentinel;
  return p;
}

Probe I(std::string key, IntGet g, bool primary = true) {
  Probe p;
  p.key = std::move(key);
  p.kind = Kind::Int;
  p.primary = primary;
  p.gi = std::move(g);
  return p;
}

Probe I(std::string key, IntGet g, long long sentinel, bool primary = true) {
  Probe p = I(std::move(key), std::move(g), primary);
  p.int_sentinel = sentinel;
  p.has_int_sentinel = true;
  return p;
}

Probe B(std::string key, BoolGet g, bool primary = true) {
  Probe p;
  p.key = std::move(key);
  p.kind = Kind::Bool;
  p.primary = primary;
  p.gb = std::move(g);
  return p;
}

Probe S(std::string key, StrGet g, std::string sentinel, bool primary = true) {
  Probe p;
  p.key = std::move(key);
  p.kind = Kind::Str;
  p.primary = primary;
  p.gs = std::move(g);
  p.sval = std::move(sentinel);
  return p;
}

// Namespaced keys (Spec 1 / Spec 3) accept both a dotted and an underscore
// spelling that map to the same field. Track both; only the dotted form is
// "primary" for the combined-document test to avoid writing a field twice.
void add_ns_real(std::vector<Probe>& v, const char* dotted, const char* under, const RealGet& g) {
  v.push_back(R(dotted, g, true));
  v.push_back(R(under, g, false));
}

void add_ns_bool(std::vector<Probe>& v, const char* dotted, const char* under, const BoolGet& g) {
  v.push_back(B(dotted, g, true));
  v.push_back(B(under, g, false));
}

void add_ns_int(std::vector<Probe>& v, const char* dotted, const char* under, const IntGet& g) {
  v.push_back(I(dotted, g, true));
  v.push_back(I(under, g, false));
}

void add_ns_string(std::vector<Probe>& v, const char* dotted,
                   const char* under, const StrGet& g,
                   const char* sentinel) {
  v.push_back(S(dotted, g, sentinel, false));
  v.push_back(S(under, g, sentinel, false));
}

const ChemicalSpec& carbon_spec(const SimulationConfig& c) {
  for (const auto& s : c.chemicals) {
    if (s.name == "carbon") return s;
  }
  static const ChemicalSpec kMissing{};
  return kMissing;
}

std::vector<Probe> build_probes() {
  std::vector<Probe> v;

  // ── Time control ───────────────────────────────────────────────────────
  v.push_back(R("total_time", [](const SimulationConfig& c) { return c.time.total_time; }));
  v.push_back(R("bio_dt", [](const SimulationConfig& c) { return c.time.bio_dt; }));
  v.push_back(R("output_interval", [](const SimulationConfig& c) { return c.time.output_interval; }));
  v.push_back(I("seed", [](const SimulationConfig& c) { return static_cast<long long>(c.seed); }));

  // ── Layer-1 mucosal retention / space-limited growth ───────────────────
  v.push_back(B("mucosal_retention.enabled",
                [](const SimulationConfig& c) { return c.mucosal_retention.enabled; },
                false));
  v.push_back(R("mucosal_retention.inward_velocity_m_per_s",
                [](const SimulationConfig& c) {
                  return c.mucosal_retention.inward_velocity_m_per_s;
                },
                1.0e-8));
  v.push_back(R("mucosal_retention.depth_m",
                [](const SimulationConfig& c) { return c.mucosal_retention.depth_m; },
                30.0e-6));
  v.push_back(B("space_limited_growth.enabled",
                [](const SimulationConfig& c) { return c.space_limited_growth.enabled; },
                false));
  v.push_back(R("space_limited_growth.probe_radius_m",
                [](const SimulationConfig& c) {
                  return c.space_limited_growth.probe_radius_m;
                },
                3.0e-6));
  v.push_back(R("space_limited_growth.arrest_volume_fraction",
                [](const SimulationConfig& c) {
                  return c.space_limited_growth.arrest_volume_fraction;
                },
                0.25));
  v.push_back(S("space_limited_growth.mode",
                [](const SimulationConfig& c) {
                  return c.space_limited_growth.mode;
                },
                "projected_2d"));
  v.push_back(R("space_limited_growth.arrest_areal_fraction",
                [](const SimulationConfig& c) {
                  return c.space_limited_growth.arrest_areal_fraction;
                },
                0.045));
  v.push_back(R("space_limited_growth.slab_height_m",
                [](const SimulationConfig& c) {
                  return c.space_limited_growth.slab_height_m;
                },
                20.0e-6));
  v.push_back(B("mucosal_adhesion.enabled",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.enabled;
                },
                false));
  v.push_back(R("mucosal_adhesion.site_density_per_m3",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.site_density_per_m3;
                },
                1.35e13));
  v.push_back(R("mucosal_adhesion.k_on_per_s",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.k_on_per_s;
                },
                1.667e-3));
  v.push_back(R("mucosal_adhesion.k_off_per_s",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.k_off_per_s;
                },
                2.778e-5));
  v.push_back(S("mucosal_adhesion.binding_zone_mode",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.binding_zone_mode;
                },
                "explicit_depth"));
  v.push_back(R("mucosal_adhesion.binding_zone_depth_m",
                [](const SimulationConfig& c) {
                  return c.mucosal_adhesion.binding_zone_depth_m;
                },
                40.0e-6));

  // ── Immigration ─────────────────────────────────────────────────────────
  v.push_back(B("immigration.enabled", [](const SimulationConfig& c) { return c.immigration.enabled; }));
  v.push_back(I("immigration.count", [](const SimulationConfig& c) { return static_cast<long long>(c.immigration.count); }));
  v.push_back(I("immigration.strain_index", [](const SimulationConfig& c) { return static_cast<long long>(c.immigration.strain_index); }));
  v.push_back(S("immigration.placement", [](const SimulationConfig& c) { return c.immigration.placement; }, "z_slab"));
  v.push_back(R("immigration.distance", [](const SimulationConfig& c) { return c.immigration.distance; }));
  v.push_back(R("immigration.distance_tolerance", [](const SimulationConfig& c) { return c.immigration.distance_tolerance; }));
  v.push_back(S("immigration.distance_reference", [](const SimulationConfig& c) { return c.immigration.distance_reference; }, "centroid"));
  v.push_back(R("immigration.z_min", [](const SimulationConfig& c) { return c.immigration.z_min; }));
  v.push_back(R("immigration.z_max", [](const SimulationConfig& c) { return c.immigration.z_max; }));
  v.push_back(S("immigration.schedule", [](const SimulationConfig& c) { return c.immigration.schedule; }, "continuous"));
  v.push_back(I("immigration.step", [](const SimulationConfig& c) { return static_cast<long long>(c.immigration.step); }));
  v.push_back(R("immigration.rate", [](const SimulationConfig& c) { return c.immigration.rate; }));

  // ── Initial population ──────────────────────────────────────────────────
  v.push_back(S("initial_population.placement",
                [](const SimulationConfig& c) {
                  return c.initial_population.placement;
                },
                "anatomic"));
  v.push_back(R("initial_population.z_min",
                [](const SimulationConfig& c) {
                  return c.initial_population.z_min;
                },
                20e-6));
  v.push_back(R("initial_population.z_max",
                [](const SimulationConfig& c) {
                  return c.initial_population.z_max;
                },
                40e-6));
  const auto anatomic_exclusion_floor =
      [](const SimulationConfig& c) {
        return c.initial_population.anatomic_exclusion_floor;
      };
  const auto anatomic_exponential_scale =
      [](const SimulationConfig& c) {
        return c.initial_population.anatomic_exponential_scale;
      };
  const auto anatomic_outer_extent =
      [](const SimulationConfig& c) {
        return c.initial_population.anatomic_outer_extent;
      };
  v.push_back(R("initial_population.anatomic_exclusion_floor",
                anatomic_exclusion_floor, 30e-6));
  v.push_back(R("initial_population_anatomic_exclusion_floor",
                anatomic_exclusion_floor, 30e-6, false));
  v.push_back(R("initial_population.anatomic_exponential_scale",
                anatomic_exponential_scale, 60e-6));
  v.push_back(R("initial_population_anatomic_exponential_scale",
                anatomic_exponential_scale, 60e-6, false));
  v.push_back(R("initial_population.anatomic_outer_extent",
                anatomic_outer_extent, 200e-6));
  v.push_back(R("initial_population_anatomic_outer_extent",
                anatomic_outer_extent, 200e-6, false));
  add_ns_bool(v, "initial_population.async_cell_cycle",
              "initial_population_async_cell_cycle",
              [](const SimulationConfig& c) {
                return c.initial_population.async_cell_cycle;
              });

  // ── Domain ───────────────────────────────────────────────────────────────
  v.push_back(R("grid_dx", [](const SimulationConfig& c) { return c.domain.grid_dx; }));
  v.push_back(I("chemistry_stride_x", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[0]);
  }));
  v.push_back(I("domain.chemistry_stride_x", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[0]);
  }));
  v.push_back(I("domain.chemistry_stride.x", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[0]);
  }));
  v.push_back(I("chemistry_stride_y", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[1]);
  }));
  v.push_back(I("domain.chemistry_stride_y", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[1]);
  }));
  v.push_back(I("domain.chemistry_stride.y", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[1]);
  }));
  v.push_back(I("chemistry_stride_z", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[2]);
  }));
  v.push_back(I("domain.chemistry_stride_z", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[2]);
  }));
  v.push_back(I("domain.chemistry_stride.z", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.chemistry_stride[2]);
  }));
  v.push_back(I("grid_halo_width", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.grid_halo_width);
  }));
  v.push_back(I("domain.grid_halo_width", [](const SimulationConfig& c) {
    return static_cast<long long>(c.domain.grid_halo_width);
  }));
  v.push_back(R("domain_x", [](const SimulationConfig& c) { return c.domain.hi[0]; }));
  v.push_back(R("domain_y", [](const SimulationConfig& c) { return c.domain.hi[1]; }));
  v.push_back(R("domain_z", [](const SimulationConfig& c) { return c.domain.hi[2]; },
                600e-6));
  v.push_back(R("hash_cell_size", [](const SimulationConfig& c) { return c.domain.hash_cell_size; }));
  v.push_back(R("ghost_width", [](const SimulationConfig& c) { return c.domain.ghost_width; }));
  v.push_back(S("chemistry_decomposition",
                [](const SimulationConfig& c) { return c.chemistry_decomposition; },
                "slab"));
  v.push_back(S("chemistry.decomposition",
                [](const SimulationConfig& c) { return c.chemistry_decomposition; },
                "slab"));
  v.push_back(S("species_subset",
                [](const SimulationConfig& c) { return c.species_subset; },
                "nutrient_only", false));
  v.push_back(S("chemistry.species_subset",
                [](const SimulationConfig& c) { return c.species_subset; },
                "nutrient_only", false));
  v.push_back(S("toxin_evaluation",
                [](const SimulationConfig& c) { return c.qssa.toxin_evaluation; },
                "agents"));
  v.push_back(S("chemistry.toxin_evaluation",
                [](const SimulationConfig& c) { return c.qssa.toxin_evaluation; },
                "agents"));
  v.push_back(S("toxin_lumping",
                [](const SimulationConfig& c) { return c.qssa.toxin_lumping; },
                "lumped"));
  v.push_back(S("chemistry.toxin_lumping",
                [](const SimulationConfig& c) { return c.qssa.toxin_lumping; },
                "lumped"));

  // ── Advection / crypts / peristalsis ──────────────────────────────────────
  v.push_back(R("mucus_thickness", [](const SimulationConfig& c) { return c.advection.mucus_thickness; }));
  v.push_back(R("radial_turnover", [](const SimulationConfig& c) { return c.advection.radial_turnover; }));
  v.push_back(S("washout.trap", [](const SimulationConfig& c) {
    return c.advection.washout_trap == WashoutTrapMode::IMPOSED
        ? "imposed" : "emergent";
  }, "imposed"));
  v.push_back(R("distal_transit", [](const SimulationConfig& c) { return c.advection.distal_transit_time; }));
  v.push_back(R("distal_length", [](const SimulationConfig& c) { return c.advection.distal_length; }));
  v.push_back(R("profile_alpha", [](const SimulationConfig& c) { return c.advection.profile_alpha; }));
  v.push_back(B("peristaltic_enabled", [](const SimulationConfig& c) { return c.advection.peristaltic_enabled; }));
  v.push_back(R("peristaltic_period", [](const SimulationConfig& c) { return c.advection.peristaltic_period; }));
  v.push_back(R("peristaltic_amplitude", [](const SimulationConfig& c) { return c.advection.peristaltic_amplitude; }));
  v.push_back(R("peristaltic_wavelength", [](const SimulationConfig& c) { return c.advection.peristaltic_wavelength; }));
  v.push_back(B("crypts_enabled", [](const SimulationConfig& c) { return c.advection.crypts_enabled; }));
  v.push_back(R("crypt_depth", [](const SimulationConfig& c) { return c.advection.crypt_depth; }));
  v.push_back(R("crypt_exit_rate", [](const SimulationConfig& c) { return c.advection.crypt_exit_rate; }));
  v.push_back(R("crypt_entry_rate", [](const SimulationConfig& c) { return c.advection.crypt_entry_rate; }));
  v.push_back(I("crypt_carrying_capacity", [](const SimulationConfig& c) { return static_cast<long long>(c.advection.crypt_carrying_capacity); }));

  // ── QSSA / FMM ────────────────────────────────────────────────────────────
  v.push_back(R("toxin_cutoff", [](const SimulationConfig& c) { return c.qssa.toxin_cutoff; }));
  v.push_back(R("qssa.toxin_cutoff", [](const SimulationConfig& c) { return c.qssa.toxin_cutoff; }, false));
  v.push_back(R("toxin.lumen_transfer_length", [](const SimulationConfig& c) {
    return c.qssa.lumen_transfer_length;
  }, 123.0e-6));
  v.push_back(S("toxin.lumen_transfer_basis",
                [](const SimulationConfig& c) {
                  return c.qssa.lumen_transfer_basis;
                }, "free"));
  v.push_back(R("image_series_relative_tolerance",
                [](const SimulationConfig& c) {
                  return c.qssa.image_series_relative_tolerance;
                }, 1.0e-6));
  v.push_back(I("image_series_max_shells",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(
                      c.qssa.image_series_max_shells);
                }));
  v.push_back(S("image_series_mode",
                [](const SimulationConfig& c) {
                  return c.qssa.image_series_mode;
                }, "pre_fix_duplicated_reflection"));
  v.push_back(S("qssa.low_screening_policy",
                [](const SimulationConfig& c) {
                  return c.qssa.low_screening_policy;
                }, "allow"));
  v.push_back(S("qssa.drift_envelope_policy",
                [](const SimulationConfig& c) {
                  return c.qssa.drift_envelope_policy;
                }, "allow"));
  v.push_back(S("drift_envelope_policy",
                [](const SimulationConfig& c) {
                  return c.qssa.drift_envelope_policy;
                }, "allow"));
  v.push_back(S("low_screening_policy",
                [](const SimulationConfig& c) {
                  return c.qssa.low_screening_policy;
                }, "allow"));
  v.push_back(B("qssa.drift_correction",
                [](const SimulationConfig& c) {
                  return c.qssa.drift_correction;
                }));
  v.push_back(R("qssa.peclet_z_threshold",
                [](const SimulationConfig& c) {
                  return c.qssa.peclet_z_threshold;
                }, 0.125));
  v.push_back(R("lumen_transfer_length", [](const SimulationConfig& c) {
    return c.qssa.lumen_transfer_length;
  }, 123.0e-6, false));
  v.push_back(R("nutrient_cutoff", [](const SimulationConfig& c) { return c.qssa.nutrient_cutoff; }));
  v.push_back(R("qssa.nutrient_cutoff", [](const SimulationConfig& c) { return c.qssa.nutrient_cutoff; }, false));
  v.push_back(R("colicin_release_rate", [](const SimulationConfig& c) { return c.qssa.colicin_release_rate; }));
  v.push_back(R("qssa.colicin_release_rate", [](const SimulationConfig& c) { return c.qssa.colicin_release_rate; }, false));
  v.push_back(R("microcin_secretion", [](const SimulationConfig& c) { return c.qssa.microcin_secretion; }));
  v.push_back(R("qssa.microcin_secretion", [](const SimulationConfig& c) { return c.qssa.microcin_secretion; }, false));
  v.push_back(B("use_fmm", [](const SimulationConfig& c) { return c.qssa.use_fmm; }));
  v.push_back(B("qssa.use_fmm", [](const SimulationConfig& c) { return c.qssa.use_fmm; }, false));
  v.push_back(R("fmm_theta", [](const SimulationConfig& c) { return c.qssa.fmm_theta; }));
  v.push_back(R("qssa.fmm_theta", [](const SimulationConfig& c) { return c.qssa.fmm_theta; }, false));
  v.push_back(I("fmm_expansion_order", [](const SimulationConfig& c) { return static_cast<long long>(c.qssa.fmm_expansion_order); }));
  v.push_back(I("qssa.fmm_expansion_order", [](const SimulationConfig& c) { return static_cast<long long>(c.qssa.fmm_expansion_order); }, false));
  const RealGet fmm_near_cutoff = [](const SimulationConfig& c) {
    return c.qssa.fmm_near_cutoff.value_or(0.0);
  };
  v.push_back(R("qssa.fmm_near_cutoff", fmm_near_cutoff, 40e-6, true));
  v.push_back(R("fmm_near_cutoff", fmm_near_cutoff, 40e-6, false));

  // ── VBF ───────────────────────────────────────────────────────────────────
  v.push_back(R("vbf_density", [](const SimulationConfig& c) { return c.vbf.density; }));
  v.push_back(R("vbf_viscosity", [](const SimulationConfig& c) { return c.vbf.viscosity; }));
  v.push_back(R("vbf_nutrient_sink", [](const SimulationConfig& c) { return c.vbf.nutrient_sink; }));
  v.push_back(R("vbf_mucin_liberation", [](const SimulationConfig& c) { return c.vbf.mucin_liberation; }));
  v.push_back(B("vbf_mucin_z_gradient", [](const SimulationConfig& c) { return c.vbf.mucin_z_gradient_enabled; }));
  v.push_back(R("vbf_mucin_z_lambda", [](const SimulationConfig& c) { return c.vbf.mucin_z_gradient_lambda; }));
  v.push_back(R("vbf_carbon_sink_vmax", [](const SimulationConfig& c) { return c.vbf.carbon_sink_vmax; }));
  v.push_back(R("vbf_carbon_sink_km", [](const SimulationConfig& c) { return c.vbf.carbon_sink_km; }));
  v.push_back(R("vbf_agent_carbon_coupling",
                [](const SimulationConfig& c) {
                  return c.vbf.agent_carbon_coupling;
                }));
  v.push_back(R("vbf.agent_carbon_coupling",
                [](const SimulationConfig& c) {
                  return c.vbf.agent_carbon_coupling;
                }));
  v.push_back(R("agent_carbon_coupling",
                [](const SimulationConfig& c) {
                  return c.vbf.agent_carbon_coupling;
                }));

  // ── Carbon z-gradient + bacteriocin SOS ───────────────────────────────────
  v.push_back(B("carbon_z_gradient", [](const SimulationConfig& c) { return carbon_spec(c).z_gradient_enabled; }));
  v.push_back(R("carbon_z_lambda", [](const SimulationConfig& c) { return carbon_spec(c).z_gradient_lambda; }));
  add_ns_real(v, "carbon.boundary_conc", "carbon_boundary_conc",
              [](const SimulationConfig& c) { return c.carbon_boundary_conc; });
  add_ns_real(v, "carbon.z_amplitude", "carbon_z_amplitude",
              [](const SimulationConfig& c) { return c.carbon_z_amplitude; });
  add_ns_real(v, "carbon.initial_conc", "carbon_initial_conc",
              [](const SimulationConfig& c) {
                return c.carbon_initial_conc.value_or(0.0);
              });
  add_ns_bool(v, "carbon.bulk_chemostat_mode", "carbon_bulk_chemostat_mode",
              [](const SimulationConfig& c) {
                return c.carbon_bulk_chemostat_mode;
              });
  v.push_back(R("b12.initial_conc",
                [](const SimulationConfig& c) { return c.b12_initial_conc; }));
  v.push_back(R("b12_initial_conc",
                [](const SimulationConfig& c) { return c.b12_initial_conc; }, false));
  v.push_back(R("corrinoid.initial_conc",
                [](const SimulationConfig& c) { return c.b12_initial_conc; }));
  v.push_back(R("corrinoid_initial_conc",
                [](const SimulationConfig& c) { return c.b12_initial_conc; }, false));
  v.push_back(R("bacteriocin.mucin_charge.r_min",
                [](const SimulationConfig& c) {
                  return c.fixes.bacteriocin.mucin_charge.r_min;
                }));
  v.push_back(R("bacteriocin.mucin_charge.amplitude",
                [](const SimulationConfig& c) {
                  return c.fixes.bacteriocin.mucin_charge.amplitude;
                }));
  v.push_back(R("bacteriocin.mucin_charge.dz_half",
                [](const SimulationConfig& c) {
                  return c.fixes.bacteriocin.mucin_charge.dz_half;
                }));
  v.push_back(R("bacteriocin.mucin_charge.width",
                [](const SimulationConfig& c) {
                  return c.fixes.bacteriocin.mucin_charge.width;
                }));
  v.push_back(R("bacteriocin.mucin_charge.ph",
                [](const SimulationConfig& c) {
                  return c.fixes.bacteriocin.mucin_charge.ph;
                }));
  v.push_back(R("plasmid_overrides.ColE1.retardation",
                [](const SimulationConfig& c) {
                  const auto it = c.plasmid_overrides.find("ColE1");
                  return it == c.plasmid_overrides.end()
                      || !it->second.retardation.has_value()
                      ? 0.0 : *it->second.retardation;
                }, 25.0));
  v.push_back(R("plasmid_overrides.ColE1.diff_coeff",
                [](const SimulationConfig& c) {
                  const auto it = c.plasmid_overrides.find("ColE1");
                  return it == c.plasmid_overrides.end()
                      || !it->second.diff_coeff.has_value()
                      ? 0.0 : *it->second.diff_coeff;
                }, 8.0e-11));
  v.push_back(R("plasmid_overrides.ColE1.burst_size",
                [](const SimulationConfig& c) {
                  const auto it = c.plasmid_overrides.find("ColE1");
                  return it == c.plasmid_overrides.end()
                      || !it->second.burst_size.has_value()
                      ? 0.0 : *it->second.burst_size;
                }, 2.0e5));
  v.push_back(R("plasmid_overrides.ColE1.protease_half_life",
                [](const SimulationConfig& c) {
                  const auto it = c.plasmid_overrides.find("ColE1");
                  return it == c.plasmid_overrides.end()
                      || !it->second.protease_half_life.has_value()
                      ? 0.0 : *it->second.protease_half_life;
                }, 1234.0));
  v.push_back(S("plasmid_overrides.ColE1.release_mode",
                [](const SimulationConfig& c) {
                  const auto it = c.plasmid_overrides.find("ColE1");
                  if (it == c.plasmid_overrides.end()
                      || !it->second.release_mode.has_value()) return std::string();
                  using enum ReleaseMode;
                  switch (*it->second.release_mode) {
                    case SOS_LYSIS: return std::string("sos_lysis");
                    case PHAGE_LYSIS: return std::string("phage_lysis");
                    case CONTINUOUS: return std::string("continuous");
                  }
                  return std::string();
                }, "phage_lysis"));
  v.push_back(S("carbon.epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.carbon_epithelial_boundary;
                }, "robin"));
  v.push_back(S("carbon_epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.carbon_epithelial_boundary;
                }, "flux", false));
  add_ns_real(v, "carbon.epithelial_transfer_coeff",
              "carbon_epithelial_transfer_coeff",
              [](const SimulationConfig& c) {
                return c.carbon_epithelial_transfer_coeff;
              });
  add_ns_real(v, "carbon.epithelial_flux", "carbon_epithelial_flux",
              [](const SimulationConfig& c) {
                return c.carbon_epithelial_flux;
              });
  add_ns_bool(v, "carbon2.enabled", "carbon2_enabled",
              [](const SimulationConfig& c) {
                return c.carbon2.enabled;
              });
  add_ns_real(v, "carbon2.boundary_conc", "carbon2_boundary_conc",
              [](const SimulationConfig& c) {
                return c.carbon2.boundary_conc;
              });
  add_ns_real(v, "carbon2.initial_conc", "carbon2_initial_conc",
              [](const SimulationConfig& c) {
                return c.carbon2.initial_conc.value_or(0.0);
              });
  add_ns_real(v, "carbon2.Km", "carbon2_Km",
              [](const SimulationConfig& c) {
                return c.carbon2.Km;
              });
  add_ns_real(v, "carbon2.diffusivity", "carbon2_diffusivity",
              [](const SimulationConfig& c) {
                return c.carbon2.diffusivity;
              });
  v.push_back(S("carbon2.epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.carbon2.epithelial_boundary;
                }, "robin"));
  v.push_back(S("carbon2_epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.carbon2.epithelial_boundary;
                }, "flux", false));
  add_ns_real(v, "carbon2.epithelial_transfer_coeff",
              "carbon2_epithelial_transfer_coeff",
              [](const SimulationConfig& c) {
                return c.carbon2.epithelial_transfer_coeff;
              });
  add_ns_real(v, "carbon2.epithelial_flux", "carbon2_epithelial_flux",
              [](const SimulationConfig& c) {
                return c.carbon2.epithelial_flux;
              });
  v.push_back(R("sos_lysis_prob", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_prob; }, 0.25));
  v.push_back(R("bacteriocin.sos_lysis_prob", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_prob; }, 0.25, false));
  v.push_back(R("sos_basal_rate", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_basal_rate; }));
  v.push_back(R("sos_cross_induction_rate_per_occ", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_cross_induction_rate_per_occ; }));
  v.push_back(R("bacteriocin.sos_lysis_delay_mean_s", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_delay_mean_s; }, 617.0));
  v.push_back(R("bacteriocin.sos_lysis_delay_cv", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_delay_cv; }, 0.37));
  v.push_back(R("bacteriocin.sos_growth_gate_exponent", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_growth_gate_exponent; }, 1.4));
  v.push_back(B("bacteriocin.couple_dilution_washout", [](const SimulationConfig& c) { return c.fixes.bacteriocin.couple_dilution_washout; }));
  v.push_back(R("bacteriocin.exogenous_decay_rate", [](const SimulationConfig& c) { return c.fixes.bacteriocin.exogenous_decay_rate; }, 2.5e-4));
  v.push_back(R("bacteriocin.exogenous_conc.ColE2",
                [](const SimulationConfig& c) {
                  const auto it = c.fixes.bacteriocin.exogenous_conc.find("ColE2");
                  return it == c.fixes.bacteriocin.exogenous_conc.end() ? 0.0 : it->second;
                }, 1.5e-6));
  v.push_back(R("bacteriocin.sos_basal_rate", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_basal_rate; }, 2.5e-6, false));
  v.push_back(R("bacteriocin.sos_cross_induction_rate_per_occ", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_cross_induction_rate_per_occ; }, 9.0e-4, false));
  v.push_back(R("bacteriocin.burst_release_tau", [](const SimulationConfig& c) { return c.fixes.bacteriocin.burst_release_tau; }, 420.0, false));
  v.push_back(R("bacteriocin.microcin_mu_penalty", [](const SimulationConfig& c) { return c.fixes.bacteriocin.microcin_mu_penalty; }, 0.017, false));
  v.push_back(R("sos_lysis_delay_mean_s", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_delay_mean_s; }, 617.0, false));
  v.push_back(R("sos_lysis_delay_cv", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_lysis_delay_cv; }, 0.37, false));
  v.push_back(R("sos_growth_gate_exponent", [](const SimulationConfig& c) { return c.fixes.bacteriocin.sos_growth_gate_exponent; }, 1.4, false));
  v.push_back(B("couple_dilution_washout", [](const SimulationConfig& c) { return c.fixes.bacteriocin.couple_dilution_washout; }, false));
  v.push_back(R("exogenous_decay_rate", [](const SimulationConfig& c) { return c.fixes.bacteriocin.exogenous_decay_rate; }, 2.5e-4, false));
  v.push_back(R("D_free_colicin", [](const SimulationConfig& c) { return c.fixes.bacteriocin.D_free_colicin; }, 7.0e-11));
  v.push_back(R("bacteriocin.D_free_colicin", [](const SimulationConfig& c) { return c.fixes.bacteriocin.D_free_colicin; }, 7.0e-11, false));
  v.push_back(R("burst_release_tau", [](const SimulationConfig& c) { return c.fixes.bacteriocin.burst_release_tau; }));
  v.push_back(R("microcin_mu_penalty", [](const SimulationConfig& c) { return c.fixes.bacteriocin.microcin_mu_penalty; }));

  // ── Metabolism Fix tunables ───────────────────────────────────────────────
  v.push_back(R("division_threshold", [](const SimulationConfig& c) { return c.fixes.metabolism.division_threshold; }));
  v.push_back(R("bacteriostasis_threshold", [](const SimulationConfig& c) { return c.fixes.metabolism.bacteriostasis_threshold; }));
  v.push_back(R("maintenance_rate", [](const SimulationConfig& c) { return c.fixes.metabolism.maintenance_rate; }));
  v.push_back(R("carbon_maintenance_rate",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.carbon_maintenance_rate;
                }));
  v.push_back(R("metabolism.carbon_maintenance_rate",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.carbon_maintenance_rate;
                }, 2.0e-5, false));
  v.push_back(R("metabolism.plasmid_cost_per_locus", [](const SimulationConfig& c) { return c.fixes.metabolism.plasmid_cost_per_locus; }, 0.0035));
  v.push_back(R("plasmid_cost_per_locus", [](const SimulationConfig& c) { return c.fixes.metabolism.plasmid_cost_per_locus; }, 0.0035, false));
  v.push_back(R("metabolism.plasmid_cost_cap", [](const SimulationConfig& c) { return c.fixes.metabolism.plasmid_cost_cap; }, 0.071));
  v.push_back(R("plasmid_cost_cap", [](const SimulationConfig& c) { return c.fixes.metabolism.plasmid_cost_cap; }, 0.071, false));
  v.push_back(R("metabolism.yield_carbon",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.yield_carbon;
                }, 3.33, false));
  v.push_back(R("yield_carbon",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.yield_carbon;
                }, 3.33, false));
  v.push_back(B("b12_growth_essential",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.b12_growth_essential;
                }));
  v.push_back(B("metabolism.b12_growth_essential",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.b12_growth_essential;
                }, false));
  v.push_back(B("metabolism_b12_growth_essential",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.b12_growth_essential;
                }, false));
  v.push_back(B("metabolism.iron_uptake_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.iron_uptake_enabled;
                }, false));
  v.push_back(B("iron_uptake_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.iron_uptake_enabled;
                }, false));
  v.push_back(B("metabolism_iron_uptake_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.iron_uptake_enabled;
                }, false));
  v.push_back(R("metE_penalty", [](const SimulationConfig& c) { return c.fixes.metabolism.metE_penalty; }));
  v.push_back(R("metE_acetate_km", [](const SimulationConfig& c) { return c.fixes.metabolism.metE_acetate_km; }));
  v.push_back(R("metE_acetate_max_factor", [](const SimulationConfig& c) { return c.fixes.metabolism.metE_acetate_max_factor; }));
  v.push_back(R("eut_km", [](const SimulationConfig& c) { return c.fixes.metabolism.eut_km; }));
  v.push_back(R("eut_max_penalty", [](const SimulationConfig& c) { return c.fixes.metabolism.eut_max_penalty; }));
  v.push_back(R("km_iron_primary", [](const SimulationConfig& c) { return c.fixes.metabolism.km_iron_primary; }));
  v.push_back(R("km_iron_iroN", [](const SimulationConfig& c) { return c.fixes.metabolism.km_iron_iroN; }));
  v.push_back(R("km_iron_iutA", [](const SimulationConfig& c) { return c.fixes.metabolism.km_iron_iutA; }));
  v.push_back(R("km_iron_fiu", [](const SimulationConfig& c) { return c.fixes.metabolism.km_iron_fiu; }));
  v.push_back(S("uptake_limit",
                [](const SimulationConfig& c) { return c.fixes.metabolism.uptake_limit; },
                "sherwood", false));
  v.push_back(S("metabolism.uptake_limit",
                [](const SimulationConfig& c) { return c.fixes.metabolism.uptake_limit; },
                "delivery"));
  v.push_back(B("acid_inhibition_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_enabled;
                }));
  v.push_back(R("acid_inhibition_max",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_max;
                }));
  v.push_back(R("acid_inhibition_Ki",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_Ki;
                }));
  v.push_back(R("acetate_pKa",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acetate_pKa;
                }));
  v.push_back(B("metabolism.acid_inhibition_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_enabled;
                }, false));
  v.push_back(B("metabolism_acid_inhibition_enabled",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_enabled;
                }, false));
  v.push_back(R("metabolism.acid_inhibition_max",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_max;
                }, 0.7, false));
  v.push_back(R("metabolism_acid_inhibition_max",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_max;
                }, 0.6, false));
  v.push_back(R("metabolism.acid_inhibition_Ki",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_Ki;
                }, 40.0, false));
  v.push_back(R("metabolism_acid_inhibition_Ki",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acid_inhibition_Ki;
                }, 30.0, false));
  v.push_back(R("metabolism.acetate_pKa",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acetate_pKa;
                }, 4.5, false));
  v.push_back(R("metabolism_acetate_pKa",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.acetate_pKa;
                }, 4.4, false));

  // ── Mechanics Fix tunables ────────────────────────────────────────────────
  v.push_back(R("hertz_k", [](const SimulationConfig& c) { return c.fixes.mechanics.hertz_k; }));
  v.push_back(B("hertzian_enabled", [](const SimulationConfig& c) { return c.fixes.mechanics.hertzian_enabled; }));
  v.push_back(B("adhesion_enabled", [](const SimulationConfig& c) { return c.fixes.mechanics.adhesion_enabled; }));
  v.push_back(R("adhesion_strength", [](const SimulationConfig& c) { return c.fixes.mechanics.adhesion_strength; }));
  v.push_back(R("adhesion_range", [](const SimulationConfig& c) { return c.fixes.mechanics.adhesion_range; }));

  // ── Receptor Fix tunables ─────────────────────────────────────────────────
  v.push_back(R("kd_b12_btuB", [](const SimulationConfig& c) { return c.fixes.receptor.kd_b12_btuB; }));
  v.push_back(R("iron.initial_conc", [](const SimulationConfig& c) { return c.iron_initial_conc; }, 2.5e-8));
  v.push_back(R("iron.conc", [](const SimulationConfig& c) { return c.iron_initial_conc; }, 2.5e-8, false));
  v.push_back(R("iron_conc", [](const SimulationConfig& c) { return c.iron_initial_conc; }, 2.5e-8, false));
  v.push_back(R("iron_initial_conc", [](const SimulationConfig& c) { return c.iron_initial_conc; }, 2.5e-8, false));
  v.push_back(R("iron.boundary_conc", [](const SimulationConfig& c) { return c.iron_boundary_conc; }, 2.5e-8));
  v.push_back(R("iron_boundary_conc", [](const SimulationConfig& c) { return c.iron_boundary_conc; }, 2.5e-8, false));
  v.push_back(R("culture.dilution_rate", [](const SimulationConfig& c) { return c.culture_dilution_rate; }, 1.2e-4));
  v.push_back(R("culture_dilution_rate", [](const SimulationConfig& c) { return c.culture_dilution_rate; }, 1.2e-4, false));
  v.push_back(R("chemostat.dilution_rate", [](const SimulationConfig& c) { return c.culture_dilution_rate; }, 1.2e-4, false));
  v.push_back(R("chemostat_dilution_rate", [](const SimulationConfig& c) { return c.culture_dilution_rate; }, 1.2e-4, false));
  add_ns_bool(v, "culture.mix_positions_each_step", "culture_mix_positions_each_step",
              [](const SimulationConfig& c) { return c.culture_mix_positions_each_step; });
  // Alias for kd_b12_btuB (writes the same field); non-primary so it does not
  // collide with kd_b12_btuB in the combined full-document JSON test.
  v.push_back(R("kd_corrinoid_btuB", [](const SimulationConfig& c) { return c.fixes.receptor.kd_b12_btuB; }, false));
  v.push_back(R("kd_colicinE_btuB", [](const SimulationConfig& c) { return c.fixes.receptor.kd_colicinE_btuB; }));
  v.push_back(R("kd_enterobactin", [](const SimulationConfig& c) { return c.fixes.receptor.kd_enterobactin; }));
  v.push_back(R("kd_colicinB_fepA", [](const SimulationConfig& c) { return c.fixes.receptor.kd_colicinB_fepA; }));
  v.push_back(R("kd_lin_enterobactin", [](const SimulationConfig& c) { return c.fixes.receptor.kd_lin_enterobactin; }));
  v.push_back(R("kd_colicinIa_cirA", [](const SimulationConfig& c) { return c.fixes.receptor.kd_colicinIa_cirA; }));
  v.push_back(R("kill_rate_colicin", [](const SimulationConfig& c) { return c.fixes.receptor.kill_rate_colicin; }));
  v.push_back(R("kill_rate_microcin", [](const SimulationConfig& c) { return c.fixes.receptor.kill_rate_microcin; }));
  v.push_back(R("immunity_factor", [](const SimulationConfig& c) { return c.fixes.receptor.immunity_factor; }));
  const auto btub_comp_get = [](const SimulationConfig& c) {
    return c.fixes.receptor.btuB_competitor_conc;
  };
  v.push_back(R("receptor.btub_competitor_conc", btub_comp_get, 1.0e-5));
  v.push_back(R("btub_competitor_conc", btub_comp_get, 1.0e-5, false));
  v.push_back(R("receptor.btuB_competitor_conc", btub_comp_get, 1.0e-5, false));
  v.push_back(R("btuB_competitor_conc", btub_comp_get, 1.0e-5, false));
  v.push_back(R("receptor.btuB_free_corrinoid_conc", btub_comp_get, 1.0e-5, false));
  v.push_back(R("btuB_free_corrinoid_conc", btub_comp_get, 1.0e-5, false));
  const auto b12_free_frac_get = [](const SimulationConfig& c) {
    return c.fixes.receptor.b12_free_fraction;
  };
  v.push_back(R("receptor.b12_free_fraction", b12_free_frac_get, 0.25));
  v.push_back(R("receptor.corrinoid_analog_kd_ratio", [](const SimulationConfig& c) { return c.fixes.receptor.corrinoid_analog_kd_ratio; }, 7.5));
  v.push_back(R("corrinoid_analog_kd_ratio", [](const SimulationConfig& c) { return c.fixes.receptor.corrinoid_analog_kd_ratio; }, 7.5, false));
  v.push_back(R("b12_free_fraction", b12_free_frac_get, 0.25, false));

  // ── Conjugation Fix tunables ──────────────────────────────────────────────
  v.push_back(R("pili_length", [](const SimulationConfig& c) { return c.fixes.conjugation.pili_length; }));
  v.push_back(R("base_transfer_rate", [](const SimulationConfig& c) { return c.fixes.conjugation.base_transfer_rate; }));
  v.push_back(R("shear_critical", [](const SimulationConfig& c) { return c.fixes.conjugation.shear_critical; }));
  v.push_back(R("plasmid_copy_cost", [](const SimulationConfig& c) { return c.fixes.conjugation.plasmid_copy_cost; }));
  v.push_back(B("pili_heterogeneity", [](const SimulationConfig& c) { return c.fixes.conjugation.pili_heterogeneity; }));
  v.push_back(R("pili_length_min", [](const SimulationConfig& c) { return c.fixes.conjugation.pili_length_min; }));
  v.push_back(R("pili_length_max", [](const SimulationConfig& c) { return c.fixes.conjugation.pili_length_max; }));

  // ── Mutation Fix tunables ─────────────────────────────────────────────────
  v.push_back(R("bi_duplication_rate", [](const SimulationConfig& c) { return c.fixes.mutation.bi_duplication_rate; }));
  v.push_back(R("bi_recombination_rate", [](const SimulationConfig& c) { return c.fixes.mutation.bi_recombination_rate; }));
  v.push_back(R("receptor_mutation_rate", [](const SimulationConfig& c) { return c.fixes.mutation.receptor_mutation_rate; }));
  v.push_back(R("super_killer_rate", [](const SimulationConfig& c) { return c.fixes.mutation.super_killer_rate; }));
  v.push_back(R("partial_resistance_rate", [](const SimulationConfig& c) { return c.fixes.mutation.partial_resistance_rate; }));
  v.push_back(R("receptor_reduction", [](const SimulationConfig& c) { return c.fixes.mutation.receptor_reduction; }));
  v.push_back(I("max_bi_loci", [](const SimulationConfig& c) { return static_cast<long long>(c.fixes.mutation.max_bi_loci); }));
  v.push_back(R("immunity_escape_prob", [](const SimulationConfig& c) { return c.fixes.mutation.immunity_escape_prob; }));
  v.push_back(R("escape_affinity_lo", [](const SimulationConfig& c) { return c.fixes.mutation.escape_affinity_lo; }));
  v.push_back(R("escape_affinity_hi", [](const SimulationConfig& c) { return c.fixes.mutation.escape_affinity_hi; }));
  v.push_back(R("compensatory_rate", [](const SimulationConfig& c) { return c.fixes.mutation.compensatory_rate; }));
  v.push_back(R("compensatory_reduction", [](const SimulationConfig& c) { return c.fixes.mutation.compensatory_reduction; }));

  // ── Output / checkpoint ───────────────────────────────────────────────────
  v.push_back(S("hdf5_file", [](const SimulationConfig& c) { return c.hdf5.filename; }, "probe_output.h5"));
  v.push_back(S("hdf5.file", [](const SimulationConfig& c) { return c.hdf5.filename; }, "probe_output.h5"));
  add_ns_int(v, "hdf5.schedule.summary", "hdf5_schedule_summary",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.summary); });
  add_ns_int(v, "hdf5.schedule.agents", "hdf5_schedule_agents",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.agents); });
  add_ns_int(v, "hdf5.schedule.grid", "hdf5_schedule_grid",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.grid); });
  add_ns_int(v, "hdf5.schedule.lineage", "hdf5_schedule_lineage",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.lineage); });
  add_ns_int(v, "hdf5.schedule.genome", "hdf5_schedule_genome",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.genome); });
  add_ns_int(v, "hdf5.schedule.provenance", "hdf5_schedule_provenance",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.schedule.provenance); });
  add_ns_bool(v, "hdf5.enabled", "hdf5_enabled", [](const SimulationConfig& c) { return c.hdf5.enabled; });
  v.push_back(S("hdf5.compression", [](const SimulationConfig& c) { return c.hdf5.compression; }, "none"));
  add_ns_int(v, "hdf5.compression_level", "hdf5_compression_level",
             [](const SimulationConfig& c) { return static_cast<long long>(c.hdf5.compression_level); });
  v.push_back(S("checkpoint_file", [](const SimulationConfig& c) { return c.checkpoint.file; }, "probe_checkpoint.h5"));
  v.push_back(S("checkpoint_step", [](const SimulationConfig& c) { return c.checkpoint.step; }, "step_000007"));
  add_ns_bool(v, "restart.enabled", "restart_enabled",
              [](const SimulationConfig& c) { return c.restart.enabled; });
  v.push_back(S("restart.directory", [](const SimulationConfig& c) { return c.restart.directory; },
                "probe_restart"));
  v.push_back(S("restart_directory", [](const SimulationConfig& c) { return c.restart.directory; },
                "probe_restart"));
  add_ns_int(v, "restart.interval_steps", "restart_interval_steps",
             [](const SimulationConfig& c) { return static_cast<long long>(c.restart.interval_steps); });

  // ── Adaptive timestep ─────────────────────────────────────────────────────
  v.push_back(B("adaptive_dt_enabled", [](const SimulationConfig& c) { return c.adaptive_dt.enabled; }));
  v.push_back(R("dt_min", [](const SimulationConfig& c) { return c.adaptive_dt.min; }));
  v.push_back(R("dt_max", [](const SimulationConfig& c) { return c.adaptive_dt.max; }));
  v.push_back(R("dt_safety", [](const SimulationConfig& c) { return c.adaptive_dt.safety; }));
  v.push_back(R("dt_growth_limit", [](const SimulationConfig& c) { return c.adaptive_dt.growth_limit; }));

  // ── Misc / GPU / profiling ────────────────────────────────────────────────
  v.push_back(B("gpu_enabled", [](const SimulationConfig& c) { return c.gpu.enabled; }));
  v.push_back(I("gpu_device_id", [](const SimulationConfig& c) { return static_cast<long long>(c.gpu.device_id); }));
  v.push_back(B("profile_steps", [](const SimulationConfig& c) { return c.profile_steps; }));
  v.push_back(R("dysbiosis_threshold", [](const SimulationConfig& c) { return c.dysbiosis_threshold; }));
  v.push_back(R("dysbiosis_sampling_interval",
                [](const SimulationConfig& c) {
                  return c.dysbiosis_sampling_interval;
                }));
  v.push_back(I("dysbiosis_sample_count",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.dysbiosis_sample_count);
                }));
  add_ns_bool(v, "closure.enforce_delivery_realization",
              "closure_enforce_delivery_realization",
              [](const SimulationConfig& c) {
                return c.closure.enforce_delivery_realization;
              });
  add_ns_int(v, "closure.zero_realization_grace_steps",
             "closure_zero_realization_grace_steps",
             [](const SimulationConfig& c) {
               return static_cast<long long>(
                   c.closure.zero_realization_grace_steps);
             });
  add_ns_bool(v, "closure.enforce_reaction_clip",
              "closure_enforce_reaction_clip",
              [](const SimulationConfig& c) {
                return c.closure.enforce_reaction_clip;
              });
  add_ns_real(v, "closure.reaction_clip_tolerance_fraction",
              "closure_reaction_clip_tolerance_fraction",
              [](const SimulationConfig& c) {
                return c.closure.reaction_clip_tolerance_fraction;
              });
  add_ns_real(v, "closure.all_species_clip_to_flux_max",
              "closure_all_species_clip_to_flux_max",
              [](const SimulationConfig& c) {
                return c.closure.all_species_clip_to_flux_max;
              });

  // ── Oxygen (Spec 1) ───────────────────────────────────────────────────────
  add_ns_bool(v, "oxygen.enabled", "oxygen_enabled", [](const SimulationConfig& c) { return c.chem_env.oxygen.enabled; });
  add_ns_string(v, "oxygen.respiration_driver", "oxygen_respiration_driver",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.respiration_driver;
                },
                "funded");
  add_ns_string(v, "oxygen.ros_driver", "oxygen_ros_driver",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.ros_driver;
                },
                "funded");
  v.push_back(R("delivery_far_field_radius",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.delivery_far_field_radius;
                },
                false));
  v.push_back(R("metabolism_delivery_far_field_radius",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.delivery_far_field_radius;
                },
                false));
  v.push_back(R("metabolism.delivery_far_field_radius",
                [](const SimulationConfig& c) {
                  return c.fixes.metabolism.delivery_far_field_radius;
                },
                3.7e-6, false));
  v.push_back(B("oxygen.delivery_uptake_enabled",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.delivery_uptake_enabled;
                },
                false));
  v.push_back(B("oxygen_delivery_uptake_enabled",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.delivery_uptake_enabled;
                },
                false));
  add_ns_real(v, "oxygen.epithelial_conc", "oxygen_epithelial_conc", [](const SimulationConfig& c) { return c.chem_env.oxygen.epithelial_conc; });
  v.push_back(S("oxygen.epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.oxygen_epithelial_boundary;
                }, "robin"));
  v.push_back(S("oxygen_epithelial_boundary",
                [](const SimulationConfig& c) {
                  return c.oxygen_epithelial_boundary;
                }, "flux", false));
  add_ns_real(v, "oxygen.epithelial_transfer_coeff",
              "oxygen_epithelial_transfer_coeff",
              [](const SimulationConfig& c) {
                return c.oxygen_epithelial_transfer_coeff;
              });
  add_ns_real(v, "oxygen.epithelial_flux", "oxygen_epithelial_flux",
              [](const SimulationConfig& c) {
                return c.oxygen_epithelial_flux;
              });
  add_ns_bool(v, "oxygen.z_gradient", "oxygen_z_gradient",
              [](const SimulationConfig& c) {
                return c.oxygen_z_gradient_enabled;
              });
  add_ns_real(v, "oxygen.D_free", "oxygen_D_free", [](const SimulationConfig& c) { return c.chem_env.oxygen.D_free; });
  add_ns_real(v, "oxygen.Km", "oxygen_Km", [](const SimulationConfig& c) { return c.chem_env.oxygen.Km; });
  add_ns_real(v, "oxygen.boost_max", "oxygen_boost_max", [](const SimulationConfig& c) { return c.chem_env.oxygen.boost_max; });
  add_ns_real(v, "oxygen.q_consumption", "oxygen_q_consumption", [](const SimulationConfig& c) { return c.chem_env.oxygen.q_consumption; });
  add_ns_real(v, "oxygen.q_maintenance", "oxygen_q_maintenance", [](const SimulationConfig& c) { return c.chem_env.oxygen.q_maintenance; });
  add_ns_real(v, "oxygen.vbf_sink", "oxygen_vbf_sink", [](const SimulationConfig& c) { return c.chem_env.oxygen.vbf_sink; });
  add_ns_real(v, "oxygen.k_ROS", "oxygen_k_ROS", [](const SimulationConfig& c) { return c.chem_env.oxygen.k_ROS; });
  add_ns_real(v, "oxygen.k_ROS_respiratory", "oxygen_k_ROS_respiratory",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.k_ROS_respiratory;
              });
  add_ns_real(v, "oxygen.k_ROS_funded", "oxygen_k_ROS_funded",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.k_ROS_funded;
              });
  add_ns_bool(v, "oxygen.luminal_robin_enabled",
              "oxygen_luminal_robin_enabled",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.luminal_robin_enabled;
              });
  add_ns_real(v, "oxygen.luminal_boundary_conc",
              "oxygen_luminal_boundary_conc",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.luminal_boundary_conc;
              });
  add_ns_real(v, "oxygen.luminal_transfer_coeff",
              "oxygen_luminal_transfer_coeff",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.luminal_transfer_coeff;
              });
  // luminal_dtn_auto is mutually exclusive with an arbitrary explicit
  // luminal_transfer_coeff in the combined JSON probe; tested individually
  // via apply_flat_key here and via JSON in test_strain_and_array_keys().
  v.push_back(B("oxygen.luminal_dtn_auto",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.luminal_dtn_auto;
                },
                false));
  v.push_back(B("oxygen_luminal_dtn_auto",
                [](const SimulationConfig& c) {
                  return c.chem_env.oxygen.luminal_dtn_auto;
                },
                false));
  add_ns_bool(v, "oxygen.robin_face_extrapolated",
              "oxygen_robin_face_extrapolated",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.robin_face_extrapolated;
              });
  add_ns_bool(v, "oxygen.metabolic_switch_enabled",
              "oxygen_metabolic_switch_enabled",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.metabolic_switch_enabled;
              });
  add_ns_real(v, "oxygen.mu_crit", "oxygen_mu_crit",
              [](const SimulationConfig& c) { return c.chem_env.oxygen.mu_crit; });
  add_ns_real(v, "oxygen.aerobic_mu_factor", "oxygen_aerobic_mu_factor",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.aerobic_mu_factor;
              });
  add_ns_real(v, "oxygen.anaerobic_mu_factor", "oxygen_anaerobic_mu_factor",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.anaerobic_mu_factor;
              });
  add_ns_real(v, "oxygen.aerobic_carbon_cost_factor",
              "oxygen_aerobic_carbon_cost_factor",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.aerobic_carbon_cost_factor;
              });
  add_ns_real(v, "oxygen.anaerobic_carbon_cost_factor",
              "oxygen_anaerobic_carbon_cost_factor",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.anaerobic_carbon_cost_factor;
              });
  add_ns_real(v, "oxygen.tau_metabolic_switch",
              "oxygen_tau_metabolic_switch",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.tau_metabolic_switch;
              });
  add_ns_real(v, "oxygen.ferm_acid_yield", "oxygen_ferm_acid_yield",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.ferm_acid_yield;
              });
  add_ns_real(v, "oxygen.anaerobic_maintenance_factor",
              "oxygen_anaerobic_maintenance_factor",
              [](const SimulationConfig& c) {
                return c.chem_env.oxygen.anaerobic_maintenance_factor;
              });

  // ── Acetate (Spec 1) ──────────────────────────────────────────────────────
  add_ns_bool(v, "acetate.enabled", "acetate_enabled", [](const SimulationConfig& c) { return c.chem_env.acetate.enabled; });
  add_ns_real(v, "acetate.D_free", "acetate_D_free", [](const SimulationConfig& c) { return c.chem_env.acetate.D_free; });
  add_ns_real(v, "acetate.initial_conc", "acetate_initial_conc", [](const SimulationConfig& c) { return c.chem_env.acetate.initial_conc; });
  add_ns_real(v, "acetate.boundary_conc", "acetate_boundary_conc", [](const SimulationConfig& c) { return c.chem_env.acetate.boundary_conc; });
  add_ns_real(v, "acetate.vbf_production", "acetate_vbf_production", [](const SimulationConfig& c) { return c.chem_env.acetate.vbf_production; });
  add_ns_real(v, "acetate.vbf_consumption", "acetate_vbf_consumption", [](const SimulationConfig& c) { return c.chem_env.acetate.vbf_consumption; });
  add_ns_real(v, "acetate.overflow_threshold", "acetate_overflow_threshold", [](const SimulationConfig& c) { return c.chem_env.acetate.overflow_threshold; });
  add_ns_real(v, "acetate.overflow_rate", "acetate_overflow_rate", [](const SimulationConfig& c) { return c.chem_env.acetate.overflow_rate; });
  add_ns_real(v, "acetate.scavenge_Km", "acetate_scavenge_Km", [](const SimulationConfig& c) { return c.chem_env.acetate.scavenge_Km; });
  add_ns_real(v, "acetate.scavenge_rate", "acetate_scavenge_rate", [](const SimulationConfig& c) { return c.chem_env.acetate.scavenge_rate; });
  add_ns_real(v, "acetate.epithelial_uptake", "acetate_epithelial_uptake", [](const SimulationConfig& c) { return c.chem_env.acetate.epithelial_uptake; });

  // ── Mucin (Spec 1) ────────────────────────────────────────────────────────
  add_ns_bool(v, "mucin.enabled", "mucin_enabled", [](const SimulationConfig& c) { return c.chem_env.mucin.enabled; });
  add_ns_real(v, "mucin.secretion_rate", "mucin_secretion_rate", [](const SimulationConfig& c) { return c.chem_env.mucin.secretion_rate; });
  add_ns_real(v, "mucin.Km_degradation", "mucin_Km_degradation", [](const SimulationConfig& c) { return c.chem_env.mucin.Km_degradation; });
  add_ns_real(v, "mucin.k_liberation", "mucin_k_liberation", [](const SimulationConfig& c) { return c.chem_env.mucin.k_liberation; });
  add_ns_real(v, "mucin.initial_conc", "mucin_initial_conc", [](const SimulationConfig& c) { return c.chem_env.mucin.initial_conc; });

  // ── Protease (Spec 1) ─────────────────────────────────────────────────────
  add_ns_bool(v, "protease.enabled", "protease_enabled", [](const SimulationConfig& c) { return c.chem_env.protease.enabled; });
  add_ns_real(v, "protease.default_half_life", "protease_default_half_life", [](const SimulationConfig& c) { return c.chem_env.protease.default_half_life; });
  add_ns_real(v, "protease.dilution_rate", "protease_dilution_rate", [](const SimulationConfig& c) { return c.chem_env.protease.dilution_rate; });

  // ── Siderophore (Spec 4) ───────────────────────────────────────────────────
  add_ns_bool(v, "siderophore.enabled", "siderophore_enabled", [](const SimulationConfig& c) { return c.chem_env.siderophore.enabled; });
  add_ns_real(v, "siderophore.secretion_rate", "siderophore_secretion_rate", [](const SimulationConfig& c) { return c.chem_env.siderophore.secretion_rate; });
  add_ns_real(v, "siderophore.D_free", "siderophore_D_free", [](const SimulationConfig& c) { return c.chem_env.siderophore.D_free; });
  add_ns_real(v, "siderophore.chelation_rate", "siderophore_chelation_rate", [](const SimulationConfig& c) { return c.chem_env.siderophore.chelation_rate; });
  add_ns_real(v, "siderophore.Km_reimport", "siderophore_Km_reimport", [](const SimulationConfig& c) { return c.chem_env.siderophore.Km_reimport; });
  add_ns_real(v, "siderophore.Vmax_reimport", "siderophore_Vmax_reimport", [](const SimulationConfig& c) { return c.chem_env.siderophore.Vmax_reimport; });

  // ── Ferrichrome ambient field ────────────────────────────────────────────
  add_ns_bool(v, "ferrichrome.enabled", "ferrichrome_enabled", [](const SimulationConfig& c) { return c.chem_env.ferrichrome.enabled; });
  add_ns_real(v, "ferrichrome.initial_conc", "ferrichrome_initial_conc", [](const SimulationConfig& c) { return c.chem_env.ferrichrome.initial_conc; });
  add_ns_real(v, "ferrichrome.boundary_conc", "ferrichrome_boundary_conc", [](const SimulationConfig& c) { return c.chem_env.ferrichrome.boundary_conc; });

  // ── Fur (Spec 3) ──────────────────────────────────────────────────────────
  add_ns_bool(v, "fur.enabled", "fur_enabled", [](const SimulationConfig& c) { return c.cell_bio.fur.enabled; });
  add_ns_real(v, "fur.Km", "fur_Km", [](const SimulationConfig& c) { return c.cell_bio.fur.Km; });
  add_ns_real(v, "fur.upregulation_max", "fur_upregulation_max", [](const SimulationConfig& c) { return c.cell_bio.fur.upregulation_max; });
  add_ns_real(v, "fur.receptor_max", "fur_receptor_max", [](const SimulationConfig& c) { return c.cell_bio.fur.receptor_max; });

  // ── CDI (Spec 3) ──────────────────────────────────────────────────────────
  add_ns_bool(v, "cdi.enabled", "cdi_enabled", [](const SimulationConfig& c) { return c.cell_bio.cdi.enabled; });
  add_ns_real(v, "cdi.kill_rate", "cdi_kill_rate", [](const SimulationConfig& c) { return c.cell_bio.cdi.kill_rate; });
  add_ns_real(v, "cdi.contact_radius", "cdi_contact_radius", [](const SimulationConfig& c) { return c.cell_bio.cdi.contact_radius; });
  add_ns_real(v, "cdi.corpse_persistence", "cdi_corpse_persistence", [](const SimulationConfig& c) { return c.cell_bio.cdi.corpse_persistence; });

  // ── Motility (Spec 3 / Spec 10v2) ──────────────────────────────────────────
  add_ns_bool(v, "motility.enabled", "motility_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.enabled; });
  add_ns_real(v, "motility.swim_speed", "motility_swim_speed", [](const SimulationConfig& c) { return c.cell_bio.motility.swim_speed; });
  add_ns_real(v, "motility.run_mean_duration", "motility_run_mean_duration", [](const SimulationConfig& c) { return c.cell_bio.motility.run_mean_duration; });
  add_ns_real(v, "motility.stop_probability", "motility_stop_probability", [](const SimulationConfig& c) { return c.cell_bio.motility.stop_probability; });
  add_ns_real(v, "motility.stop_duration", "motility_stop_duration", [](const SimulationConfig& c) { return c.cell_bio.motility.stop_duration; });
  add_ns_bool(v, "motility.chemotaxis_enabled", "motility_chemotaxis_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.chemotaxis_enabled; });
  add_ns_real(v, "motility.chi_carbon", "motility_chi_carbon", [](const SimulationConfig& c) { return c.cell_bio.motility.chi_carbon; });
  add_ns_real(v, "motility.chemotaxis_threshold", "motility_chemotaxis_threshold", [](const SimulationConfig& c) { return c.cell_bio.motility.chemotaxis_threshold; });
  add_ns_bool(v, "motility.aerotaxis_enabled", "motility_aerotaxis_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.aerotaxis_enabled; });
  add_ns_real(v, "motility.aerotaxis_sensitivity", "motility_aerotaxis_sensitivity", [](const SimulationConfig& c) { return c.cell_bio.motility.aerotaxis_sensitivity; });
  add_ns_bool(v, "motility.energy_taxis_enabled", "motility_energy_taxis_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.energy_taxis_enabled; });
  add_ns_real(v, "motility.energy_taxis_floor", "motility_energy_taxis_floor", [](const SimulationConfig& c) { return c.cell_bio.motility.energy_taxis_floor; });
  add_ns_bool(v, "motility.surface_sensing_enabled", "motility_surface_sensing_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.surface_sensing_enabled; });
  add_ns_real(v, "motility.surface_sensing_depth", "motility_surface_sensing_depth", [](const SimulationConfig& c) { return c.cell_bio.motility.surface_sensing_depth; });
  add_ns_real(v, "motility.surface_sensing_floor", "motility_surface_sensing_floor", [](const SimulationConfig& c) { return c.cell_bio.motility.surface_sensing_floor; });
  add_ns_bool(v, "motility.mucin_drag_enabled", "motility_mucin_drag_enabled", [](const SimulationConfig& c) { return c.cell_bio.motility.mucin_drag_enabled; });
  add_ns_real(v, "motility.mucin_drag_reference", "motility_mucin_drag_reference", [](const SimulationConfig& c) { return c.cell_bio.motility.mucin_drag_reference; });
  add_ns_real(v, "motility.cluster_suppress_radius", "motility_cluster_suppress_radius", [](const SimulationConfig& c) { return c.cell_bio.motility.cluster_suppress_radius; });
  add_ns_int(v, "motility.cluster_suppress_threshold", "motility_cluster_suppress_threshold", [](const SimulationConfig& c) { return static_cast<long long>(c.cell_bio.motility.cluster_suppress_threshold); });
  add_ns_real(v, "motility.cluster_tumble_factor", "motility_cluster_tumble_factor", [](const SimulationConfig& c) { return c.cell_bio.motility.cluster_tumble_factor; });

  // ── Quorum sensing / AI-2 (Spec 11) ───────────────────────────────────────
  add_ns_bool(v, "quorum_sensing.enabled", "quorum_sensing_enabled",
              [](const SimulationConfig& c) { return c.quorum_sensing.enabled; });
  add_ns_real(v, "quorum_sensing.ai2_basal_rate", "quorum_sensing_ai2_basal_rate",
              [](const SimulationConfig& c) { return c.quorum_sensing.ai2_basal_rate; });
  add_ns_real(v, "quorum_sensing.ai2_growth_coupled", "quorum_sensing_ai2_growth_coupled",
              [](const SimulationConfig& c) { return c.quorum_sensing.ai2_growth_coupled; });
  add_ns_real(v, "quorum_sensing.lsr_vmax", "quorum_sensing_lsr_vmax",
              [](const SimulationConfig& c) { return c.quorum_sensing.lsr_vmax; });
  add_ns_real(v, "quorum_sensing.lsr_km", "quorum_sensing_lsr_km",
              [](const SimulationConfig& c) { return c.quorum_sensing.lsr_km; });
  add_ns_real(v, "quorum_sensing.ai2_D_free", "quorum_sensing_ai2_D_free",
              [](const SimulationConfig& c) { return c.quorum_sensing.ai2_D_free; });
  add_ns_real(v, "quorum_sensing.ai2_decay_rate", "quorum_sensing_ai2_decay_rate",
              [](const SimulationConfig& c) { return c.quorum_sensing.ai2_decay_rate; });
  add_ns_bool(v, "quorum_sensing.ai2_chemotaxis", "quorum_sensing_ai2_chemotaxis",
              [](const SimulationConfig& c) { return c.quorum_sensing.ai2_chemotaxis_enabled; });
  add_ns_real(v, "quorum_sensing.chi_ai2", "quorum_sensing_chi_ai2",
              [](const SimulationConfig& c) { return c.quorum_sensing.chi_ai2; });

  // ── Spec 14 temperate prophage ───────────────────────────────────────────
  v.push_back(B("prophage.enabled",
                [](const SimulationConfig& c) { return c.prophage.enabled; }));
  v.push_back(R("prophage.lysogen_prevalence_init",
                [](const SimulationConfig& c) {
                  return c.prophage.lysogen_prevalence_init;
                },
                0.45));
  v.push_back(R("prophage.active_inducible_fraction",
                [](const SimulationConfig& c) {
                  return c.prophage.active_inducible_fraction;
                },
                0.65));
  v.push_back(R("prophage.k_spont",
                [](const SimulationConfig& c) { return c.prophage.k_spont; }));
  v.push_back(R("prophage.k_max_damage",
                [](const SimulationConfig& c) {
                  return c.prophage.k_max_damage;
                }));
  v.push_back(R("prophage.K_damage",
                [](const SimulationConfig& c) { return c.prophage.K_damage; }));
  v.push_back(R("prophage.hill_n",
                [](const SimulationConfig& c) { return c.prophage.hill_n; }));
  v.push_back(R("prophage.damage_stimulus",
                [](const SimulationConfig& c) {
                  return c.prophage.damage_stimulus;
                }));
  v.push_back(R("prophage.nuclease_damage_weight",
                [](const SimulationConfig& c) {
                  return c.prophage.nuclease_damage_weight;
                }));
  v.push_back(R("prophage.K_occ_nuclease",
                [](const SimulationConfig& c) {
                  return c.prophage.K_occ_nuclease;
                },
                0.35));
  v.push_back(R("prophage.ros_hazard_scale",
                [](const SimulationConfig& c) {
                  return c.prophage.ros_hazard_scale;
                }));
  v.push_back(R("prophage.lysis_delay_s",
                [](const SimulationConfig& c) {
                  return c.prophage.lysis_delay_s;
                }));
  v.push_back(R("prophage.virion_burst_size",
                [](const SimulationConfig& c) {
                  return c.prophage.virion_burst_size;
                }));
  v.push_back(R("prophage.D_virion",
                [](const SimulationConfig& c) { return c.prophage.D_virion; }));
  v.push_back(R("prophage.virion_retardation",
                [](const SimulationConfig& c) {
                  return c.prophage.virion_retardation;
                },
                2.5));
  v.push_back(R("prophage.k_virion_decay",
                [](const SimulationConfig& c) {
                  return c.prophage.k_virion_decay;
                }));
  v.push_back(R("prophage.virion_washout_scale",
                [](const SimulationConfig& c) {
                  return c.prophage.virion_washout_scale;
                }));
  v.push_back(R("prophage.k_adsorb",
                [](const SimulationConfig& c) { return c.prophage.k_adsorb; }));
  v.push_back(R("prophage.p_lysogeny",
                [](const SimulationConfig& c) { return c.prophage.p_lysogeny; },
                0.42));
  v.push_back(S("prophage.adsorption_receptor",
                [](const SimulationConfig& c) {
                  return c.prophage.adsorption_receptor;
                },
                "FhuA"));

  // ── Layer 2 audit slot & live-slot physics ────────────────────────────────
  v.push_back(I("layer2.audit_patch_index",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.layer2.audit.patch_index);
                }));
  v.push_back(I("layer2.audit.patch_index",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.layer2.audit.patch_index);
                }, false));
  v.push_back(S("layer2.live_physics_mode",
                [](const SimulationConfig& c) {
                  return c.layer2.live_physics_mode;
                },
                "inherit"));
  v.push_back(S("layer2.live_oxygen_preset",
                [](const SimulationConfig& c) {
                  return c.layer2.live_oxygen_preset;
                },
                "tissue_robin_inflamed"));
  v.push_back(B("layer2.live_crypt_flow_for_crypt_patches",
                [](const SimulationConfig& c) {
                  return c.layer2.live_crypt_flow_for_crypt_patches;
                }));
  v.push_back(B("layer2.live_crypt_flow_on_crypt_patches",
                [](const SimulationConfig& c) {
                  return c.layer2.live_crypt_flow_for_crypt_patches;
                },
                false));
  v.push_back(B("layer2.live_inherit_oxygen",
                [](const SimulationConfig& c) {
                  return c.layer2.live_inherit_oxygen;
                }));
  v.push_back(R("layer2.live_crypt_contraction_shelter_scale",
                [](const SimulationConfig& c) {
                  return c.layer2.live_crypt_contraction_shelter_scale;
                },
                0.5));
  v.push_back(B("layer2.live_align_patch_table_delivery",
                [](const SimulationConfig& c) {
                  return c.layer2.live_align_patch_table_delivery;
                }));
  v.push_back(R("layer2.live_immigration_rate_per_s",
                [](const SimulationConfig& c) {
                  return c.layer2.live_immigration_rate_per_s;
                },
                0.02));
  v.push_back(R("layer2.live_immigration_z_slab_fraction",
                [](const SimulationConfig& c) {
                  return c.layer2.live_immigration_z_slab_fraction;
                },
                0.5));
  v.push_back(S("layer2.lean_snapshot_file",
                [](const SimulationConfig& c) {
                  return c.layer2.lean_snapshot_file;
                },
                "probe_lean_snapshot.h5"));
  v.push_back(I("layer2.lean_snapshot_interval_steps",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.layer2.lean_snapshot_interval_steps);
                }));
  v.push_back(R("layer2.lean_snapshot_z_barrier_um",
                [](const SimulationConfig& c) {
                  return c.layer2.lean_snapshot_z_barrier_um;
                }));
  v.push_back(I("layer2.lean_snapshot_n_z_bins",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.layer2.lean_snapshot_n_z_bins);
                }));
  v.push_back(R("layer2.lean_snapshot_patch_spacing_um",
                [](const SimulationConfig& c) {
                  return c.layer2.lean_snapshot_patch_spacing_um;
                }));
  v.push_back(I("layer2.lean_snapshot_compression_level",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(c.layer2.lean_snapshot_compression_level);
                },
                3LL));

  // ── Dual-zone mucus steric barrier & top-carbon Robin (PR-A1) ─────────────
  v.push_back(B("mucus_dualzone.enabled",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.enabled;
                }));
  v.push_back(R("mucus_dualzone.inner_thickness_m",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.inner_thickness_m;
                },
                80.0e-6));
  v.push_back(R("mucus_dualzone.inner_penetration",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.inner_penetration;
                },
                0.42));
  v.push_back(R("mucus_dualzone.outer_radial_turnover_per_s",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.outer_radial_turnover_per_s;
                },
                5.0e-5));
  v.push_back(B("mucus_dualzone.lumen_top_carbon_robin",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.lumen_top_carbon_robin;
                }));
  v.push_back(R("mucus_dualzone.lumen_top_carbon_conc_mol_m3",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.lumen_top_carbon_conc_mol_m3;
                },
                2.5e-2));
  v.push_back(R("mucus_dualzone.lumen_top_carbon_transfer_m_per_s",
                [](const SimulationConfig& c) {
                  return c.mucus_dualzone.lumen_top_carbon_transfer_m_per_s;
                },
                5.0e-6));

  // ── Host ChemicalField OOM guard ──────────────────────────────────────────
  v.push_back(R("memory.max_host_chemical_gb",
                [](const SimulationConfig& c) {
                  return c.memory.max_host_chemical_gb;
                },
                12.5));
  v.push_back(S("memory.replicated_oom_policy",
                [](const SimulationConfig& c) {
                  return c.memory.replicated_oom_policy;
                },
                "auto_slab"));

  // ── Branch C (v2.2.0) exact 64-bit JSON seed key ─────────────────────────
  v.push_back(I("layer3.patch_table_v2_mc_replicate_seed",
                [](const SimulationConfig& c) {
                  return static_cast<long long>(
                      c.layer3.patch_table_v2_mc_replicate_seed);
                },
                777123LL));

  return v;
}

// Strain-object and top-level array keys handled in config_json.cpp. These are
// verified end-to-end in test_strain_and_array_keys(); listed here so the
// completeness guard treats them as covered.
const std::set<std::string, std::less<>>& array_and_strain_keys() {
  static const std::set<std::string, std::less<>> keys = {
      "initial_strains", "fixes", "hdf5", "schedule", "grid_species", "restart",
      "immigration", "initial_population", "carbon", "carbon2", "chemistry", "domain", "chemistry_stride",
      "advection", "washout", "closure", "memory", "bacteriocin", "mucin_charge",
      "exogenous_conc", "culture",
      "metabolism", "receptor", "prophage", "mucus_dualzone", "qssa",
      "mucosal_retention", "mucosal_adhesion", "space_limited_growth",
      "layer2", "layer3", "audit", "pulses",
      "oxygen.preset", "oxygen_preset", "layer3.host_preset",
      "layer2.audit_patch_indices", "layer2.audit.patch_indices",
      "layer2.pulses",
      "layer3.k_micro_per_mm2", "layer3.cecum_k_micro_per_mm2",
      "layer3.transverse_k_micro_per_mm2", "layer3.descending_k_micro_per_mm2",
      "layer3.guild_id_by_strain",
      "layer3.cohousing_initial_host_strains",
      "type",         "count",
      "mu_max",          "can_utilize_carbon2", "growth_rate_multiplier", "plasmids", "conjugative", "cdi_type",
      "cdi_immunity", "receptor_expression", "receptor_genotype", "receptors",
      "lysogen_prevalence", "active_inducible_fraction",
      "name", "phylogroup", "guild_id", "regional_mu_bias",
      "regional_attach_bias", "phenotype", "target_receptor", "is_immune",
      "toxin_affinity", "plasmid_cost", "resistance_cost",
      "sos_lysis_enabled", "is_lysogen",
    "layer3.calibration_hooks",
    "layer3.ecology",
    "layer3.purge",
      "plasmid_overrides", "hdf5.schedule.grid_species",
      "disabled_fixes", "disabled_mechanisms"};
  return keys;
}

// Relative tolerance is 1e-4 (0.01%): tight enough to catch a value routed to
// the wrong field, but loose enough to absorb the JSON scalar path's ~6
// significant-digit string round-trip (ConfigJson::apply_json_scalar reformats
// numbers with default stream precision). The distinctness check still holds
// because sentinels differ from defaults by a factor of ~3.
bool close(double a, double b) {
  const double scale = std::max(1.0, std::fabs(b));
  return std::fabs(a - b) <= 1e-4 * scale;
}

std::string fmt_real(double v) {
  std::ostringstream o;
  o << std::setprecision(17) << v;
  return o.str();
}

// Scale-robust sentinel: distinct from the default even for large magnitudes
// (default + 1.0 would be lost to rounding for values like 1e11).
double real_sentinel(double def) { return def * 3.0 + 7.0; }

// Scalar string fed to the parser for a probe (unquoted).
std::string sentinel_scalar(const Probe& p, const SimulationConfig& def) {
  using enum Kind;
  switch (p.kind) {
    case Real:
      return fmt_real(std::isnan(p.real_sentinel)
                          ? real_sentinel(p.gr(def)) : p.real_sentinel);
    case Int:
      return std::to_string(p.has_int_sentinel ? p.int_sentinel : (p.gi(def) + 7));
    case Bool:
      return (!p.gb(def)) ? "true" : "false";
    case Str:
      return p.sval;
  }
  return "";
}

// Assert the parsed config `got` holds the sentinel for probe `p`, and that the
// sentinel actually differs from the default (guards against dead wiring).
void check_ingested(const Probe& p, const SimulationConfig& def, const SimulationConfig& got) {
  using enum Kind;
  switch (p.kind) {
    case Real: {
      if (const double s = std::isnan(p.real_sentinel)
              ? real_sentinel(p.gr(def)) : p.real_sentinel;
          !close(p.gr(got), s)
              || (std::isnan(p.real_sentinel)
                      ? close(p.gr(got), p.gr(def))
                      : std::fabs(p.gr(got) - p.gr(def)) <= 1e-12)) {
        std::ostringstream m;
        m << "real key '" << p.key << "' got=" << p.gr(got) << " expected=" << s
          << " default=" << p.gr(def) << " (did not ingest into SimulationConfig)";
        record_failure(m.str());
      }
      break;
    }
    case Int: {
      if (const long long s = p.has_int_sentinel ? p.int_sentinel : (p.gi(def) + 7);
          p.gi(got) != s || p.gi(got) == p.gi(def)) {
        std::ostringstream m;
        m << "int key '" << p.key << "' got=" << p.gi(got) << " expected=" << s
          << " default=" << p.gi(def) << " (did not ingest into SimulationConfig)";
        record_failure(m.str());
      }
      break;
    }
    case Bool: {
      if (const bool s = !p.gb(def); p.gb(got) != s) {
        std::ostringstream m;
        m << "bool key '" << p.key << "' got=" << p.gb(got) << " expected=" << s
          << " (did not ingest into SimulationConfig)";
        record_failure(m.str());
      }
      break;
    }
    case Str: {
      if (p.gs(got) != p.sval || p.gs(got) == p.gs(def)) {
        std::ostringstream m;
        m << "string key '" << p.key << "' got='" << p.gs(got) << "' expected='"
          << p.sval << "' (did not ingest into SimulationConfig)";
        record_failure(m.str());
      }
      break;
    }
  }
}

std::string read_file(const std::string& path) {
  std::ifstream in(path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// Extract every `key == "LITERAL"` string literal from parser source. Value
// comparisons in the parser use `val == ...`, so this pattern captures only
// config keys.
void scan_source_keys(const std::string& path, std::set<std::string, std::less<>>& out) {
  const std::string src = read_file(path);
  const std::string tok = "key == \"";
  size_t pos = 0;
  while ((pos = src.find(tok, pos)) != std::string::npos) {
    const size_t start = pos + tok.size();
    const size_t end = src.find('"', start);
    if (end == std::string::npos) break;
    out.insert(src.substr(start, end - start));
    pos = end + 1;
  }
  const std::string bacteriocin_marker = "kBacteriocinChemicalKeys";
  if (const size_t bacteriocin_array = src.find(bacteriocin_marker);
      bacteriocin_array != std::string::npos) {
    const size_t array_end = src.find("};", bacteriocin_array);
    size_t array_pos = bacteriocin_array;
    while ((array_pos = src.find('"', array_pos)) != std::string::npos
           && array_pos < array_end) {
      const size_t end = src.find('"', array_pos + 1);
      if (end == std::string::npos || end >= array_end) break;
      out.insert("bacteriocin." + src.substr(array_pos + 1, end - array_pos - 1));
      array_pos = end + 1;
    }
  }
  if (src.find("constexpr std::string_view prefix = \"plasmid_overrides.\"")
      != std::string::npos) {
    out.emplace("plasmid_overrides.ColE1.retardation");
    out.emplace("plasmid_overrides.ColE1.diff_coeff");
    out.emplace("plasmid_overrides.ColE1.burst_size");
    out.emplace("plasmid_overrides.ColE1.protease_half_life");
    out.emplace("plasmid_overrides.ColE1.release_mode");
  }
  if (src.find("constexpr std::string_view exo_prefix = \"bacteriocin.exogenous_conc.\"")
      != std::string::npos) {
    out.emplace("bacteriocin.exogenous_conc.ColE2");
  }
}

std::string source_path(const char* rel) {
  return std::string(GUTIBM_SOURCE_DIR) + "/" + rel;
}

}  // namespace

// Every flat key ingests via InputParser::apply_flat_key (legacy + JSON scalar
// entry point), landing in the right SimulationConfig field.
void test_every_flat_key_ingests_via_apply() {
  const std::vector<Probe> probes = build_probes();
  const SimulationConfig def = InputParser::default_config();
  expect(std::abs(def.fixes.metabolism.delivery_far_field_radius - 1.0e-5)
             < 1.0e-18,
         "delivery_far_field_radius default changed unexpectedly");

  for (const Probe& p : probes) {
    SimulationConfig cfg = def;
    InputParser::apply_flat_key(cfg, p.key, sentinel_scalar(p, def));
    check_ingested(p, def, cfg);
  }

  std::cout << "  test_every_flat_key_ingests_via_apply: PASSED (" << probes.size()
            << " keys)\n";
}

// Every flat key survives the full JSON document path (InputParser::parse ->
// ConfigJson::parse_document -> apply_json_scalar -> apply_flat_key).
void test_every_flat_key_ingests_via_json_document() {
  const std::vector<Probe> probes = build_probes();
  const SimulationConfig def = InputParser::default_config();

  std::ostringstream doc;
  doc << "{\n  \"_comment\": \"exhaustive config ingestion probe\"";
  // Keep the generated slab probe compatible with the unsupported
  // regularized-delivery decomposition.
  doc << ",\n  \"metabolism.delivery_far_field_radius\": 0.0";
  for (const Probe& p : probes) {
    if (!p.primary) continue;
    doc << ",\n  \"" << p.key << "\": ";
    if (p.kind == Kind::Str) {
      doc << '"' << sentinel_scalar(p, def) << '"';
    } else {
      doc << sentinel_scalar(p, def);
    }
  }
  doc << "\n}\n";

  const std::string path = source_path("tests/fixtures/_config_ingestion_probe.json");
  {
    std::ofstream out(path);
    out << doc.str();
  }

  const SimulationConfig got = InputParser::parse(path);
  std::remove(path.c_str());

  int checked = 0;
  for (const Probe& p : probes) {
    if (!p.primary) continue;
    check_ingested(p, def, got);
    ++checked;
  }

  std::cout << "  test_every_flat_key_ingests_via_json_document: PASSED (" << checked
            << " keys)\n";
}

// Strain-object fields and the top-level initial_strains / fixes arrays ingest.
void test_strain_and_array_keys() {
  const std::string json = R"({
    "_comment": "strain + array key ingestion probe",
    "initial_strains": [
      {"type": 3, "count": 9, "mu_max": 7e-4, "growth_rate_multiplier": 0.85, "plasmids": ["ColE1", "ColB"],
       "conjugative": true, "cdi_type": 5, "cdi_immunity": 6,
       "receptor_expression": {"BtuB": 0.0, "FepA": 0.35},
       "lysogen_prevalence": 0.75, "active_inducible_fraction": 0.4}
    ],
    "prophage": {
      "enabled": true,
      "k_spont": 2.5e-6,
      "hill_n": 3.0
    },
    "plasmid_overrides": {
      "ColE1": {"retardation": 25.0, "diff_coeff": 8e-11, "burst_size": 2e5,
                "protease_half_life": 1234.0, "release_mode": "continuous"}
    },
    "fixes": ["metabolism", "mechanics"],
    "hdf5.schedule.grid_species": ["carbon", "oxygen"],
    "layer2.audit_patch_indices": [0, 3]
  })";

  const std::string path = source_path("tests/fixtures/_config_ingestion_strains.json");
  {
    std::ofstream out(path);
    out << json;
  }

  const SimulationConfig cfg = InputParser::parse(path);
  std::remove(path.c_str());

  expect(cfg.initial_strains.size() == 1, "initial_strains should parse one strain");
  if (cfg.initial_strains.size() == 1) {
    const auto& s = cfg.initial_strains[0];
    expect(s.type == 3, "strain 'type' not ingested");
    expect(s.count == 9, "strain 'count' not ingested");
    expect(std::abs(s.mu_max - 7e-4) < 1e-12, "strain 'mu_max' not ingested");
    expect(std::abs(s.growth_rate_multiplier - 0.85) < 1e-12,
           "strain 'growth_rate_multiplier' not ingested");
    expect(s.plasmids.size() == 2 && s.plasmids[0] == "ColE1" && s.plasmids[1] == "ColB",
           "strain 'plasmids' not ingested");
    expect(s.conjugative, "strain 'conjugative' not ingested");
    expect(s.cdi_type == 5, "strain 'cdi_type' not ingested");
    expect(s.cdi_immunity == 6, "strain 'cdi_immunity' not ingested");
    expect(s.receptor_expression.size() == 2,
           "strain 'receptor_expression' not ingested");
    expect(std::abs(s.receptor_expression.at("BtuB")) < 1e-15,
           "strain BtuB expression not ingested");
    expect(std::abs(s.receptor_expression.at("FepA") - 0.35) < 1e-12,
           "strain FepA expression not ingested");
    expect(s.lysogen_prevalence.has_value()
               && std::abs(*s.lysogen_prevalence - 0.75) < 1e-12,
           "strain 'lysogen_prevalence' not ingested");
    expect(s.active_inducible_fraction.has_value()
               && std::abs(*s.active_inducible_fraction - 0.4) < 1e-12,
           "strain 'active_inducible_fraction' not ingested");
  }
  expect(cfg.prophage.enabled, "nested 'prophage.enabled' not ingested");
  expect(std::abs(cfg.prophage.k_spont - 2.5e-6) < 1e-12,
         "nested 'prophage.k_spont' not ingested");
  expect(std::abs(cfg.prophage.hill_n - 3.0) < 1e-12,
         "nested 'prophage.hill_n' not ingested");

  expect(cfg.enabled_fixes.size() == 2, "'fixes' array not ingested");
  if (cfg.enabled_fixes.size() == 2) {
    expect(cfg.enabled_fixes[0] == "metabolism" && cfg.enabled_fixes[1] == "mechanics",
           "'fixes' array contents not ingested");
  }
  expect(cfg.hdf5.schedule.grid_species.size() == 2
             && cfg.hdf5.schedule.grid_species[0] == "carbon"
             && cfg.hdf5.schedule.grid_species[1] == "oxygen",
         "'hdf5.schedule.grid_species' array not ingested");
  expect(cfg.layer2.audit.patch_indices.size() == 2
             && cfg.layer2.audit.patch_indices[0] == 0
             && cfg.layer2.audit.patch_indices[1] == 3,
         "'layer2.audit_patch_indices' array not ingested");
  const auto override_it = cfg.plasmid_overrides.find("ColE1");
  expect(override_it != cfg.plasmid_overrides.end(),
         "'plasmid_overrides' object not ingested");
  if (override_it != cfg.plasmid_overrides.end()) {
    expect(override_it->second.retardation.has_value()
               && std::abs(*override_it->second.retardation - 25.0) < 1e-12,
           "plasmid retardation override not ingested");
    expect(override_it->second.diff_coeff.has_value()
               && std::abs(*override_it->second.diff_coeff - 8e-11) < 1e-20,
           "plasmid diffusion override not ingested");
    expect(override_it->second.burst_size.has_value()
               && std::abs(*override_it->second.burst_size - 2e5) < 1e-6,
           "plasmid burst override not ingested");
    expect(override_it->second.protease_half_life.has_value()
               && std::abs(*override_it->second.protease_half_life - 1234.0) < 1e-9,
           "plasmid protease-half-life override not ingested");
    expect(override_it->second.release_mode.has_value()
               && *override_it->second.release_mode == ReleaseMode::CONTINUOUS,
           "plasmid release-mode override not ingested");
  }

  // Nested layer2.audit.patch_indices + flat apply_flat_key probes
  {
    const std::string nested_json = R"({
      "layer2": {
        "n_patches": 10,
        "audit": {"patch_indices": [1, 4, 7]}
      }
    })";
    {
      std::ofstream out(path);
      out << nested_json;
    }
    const SimulationConfig nested_cfg = InputParser::parse(path);
    std::remove(path.c_str());
    expect(nested_cfg.layer2.audit.patch_indices == std::vector<Int>{1, 4, 7},
           "nested 'layer2.audit.patch_indices' array not ingested");

    SimulationConfig flat_cfg = InputParser::default_config();
    expect(InputParser::apply_flat_key(flat_cfg, "layer2.audit.patch_indices",
                                       "[2, 5]"),
           "flat 'layer2.audit.patch_indices' not handled");
    expect(flat_cfg.layer2.audit.patch_indices == std::vector<Int>{2, 5},
           "flat 'layer2.audit.patch_indices' value mismatch");
  }

  // Nested + flat layer2.pulses and live-slot physics JSON probes
  {
    const std::string pulse_json = R"({
      "layer2": {
        "n_patches": 10,
        "live_physics_mode": "ladder_delivery",
        "live_crypt_flow_for_crypt_patches": true,
        "live_inherit_oxygen": true,
        "live_crypt_contraction_shelter_scale": 0.25,
        "live_align_patch_table_delivery": true,
        "pulses": [
          {"time_s": 1800.0, "washout_fraction": 0.75, "mortality_fraction": 0.10,
           "patch_types": ["exposed_proximal", "distal"]},
          {"time_s": 3600.0, "washout_fraction": 0.50, "patch_types": ["all"]}
        ]
      }
    })";
    {
      std::ofstream out(path);
      out << pulse_json;
    }
    const SimulationConfig pcfg = InputParser::parse(path);
    std::remove(path.c_str());
    expect(pcfg.layer2.live_physics_mode == "ladder_delivery",
           "nested 'layer2.live_physics_mode' not ingested");
    expect(pcfg.layer2.live_crypt_flow_for_crypt_patches,
           "nested 'layer2.live_crypt_flow_for_crypt_patches' not ingested");
    expect(pcfg.layer2.live_inherit_oxygen,
           "nested 'layer2.live_inherit_oxygen' not ingested");
    expect(std::abs(pcfg.layer2.live_crypt_contraction_shelter_scale - 0.25) < 1e-12,
           "nested 'layer2.live_crypt_contraction_shelter_scale' not ingested");
    expect(pcfg.layer2.live_align_patch_table_delivery,
           "nested 'layer2.live_align_patch_table_delivery' not ingested");
    expect(pcfg.layer2.pulses.size() == 2,
           "nested 'layer2.pulses' array size mismatch");
    if (pcfg.layer2.pulses.size() == 2) {
      expect(std::abs(pcfg.layer2.pulses[0].time_s - 1800.0) < 1e-12,
             "pulse[0].time_s mismatch");
      expect(std::abs(pcfg.layer2.pulses[0].washout_fraction - 0.75) < 1e-12,
             "pulse[0].washout_fraction mismatch");
      expect(std::abs(pcfg.layer2.pulses[0].mortality_fraction - 0.10) < 1e-12,
             "pulse[0].mortality_fraction mismatch");
      expect(pcfg.layer2.pulses[0].patch_types.size() == 2 &&
                 pcfg.layer2.pulses[0].patch_types[0] == PatchType::ExposedProximal &&
                 pcfg.layer2.pulses[0].patch_types[1] == PatchType::ExposedDistal,
             "pulse[0].patch_types mismatch");
      expect(std::abs(pcfg.layer2.pulses[1].time_s - 3600.0) < 1e-12,
             "pulse[1].time_s mismatch");
      expect(pcfg.layer2.pulses[1].patch_types.empty(),
             "pulse[1] 'all' should normalize to empty patch_types");
    }

    const std::string flat_pulse_json = R"({
      "layer2.pulses": [
        {"time_s": 600.0, "washout_fraction": 0.4, "patch_types": ["crypt"]}
      ]
    })";
    {
      std::ofstream out(path);
      out << flat_pulse_json;
    }
    const SimulationConfig fpcfg = InputParser::parse(path);
    std::remove(path.c_str());
    expect(fpcfg.layer2.pulses.size() == 1 &&
               fpcfg.layer2.pulses[0].patch_types.size() == 1 &&
               fpcfg.layer2.pulses[0].patch_types[0] == PatchType::Crypt,
           "flat 'layer2.pulses' array not ingested");
  }

  // Validation probes: simultaneous patch_index + patch_indices, duplicate, OOB,
  // bad live_physics_mode/shelter_scale, and invalid pulses
  for (const char* bad_json : {
           R"({"layer2": {"n_patches": 5, "audit_patch_index": 0, "audit_patch_indices": [1]}})",
           R"({"layer2": {"n_patches": 5, "audit_patch_indices": [1, 1]}})",
           R"({"layer2": {"n_patches": 5, "audit_patch_indices": [0, 5]}})",
           R"({"layer2": {"n_patches": 5, "audit_patch_indices": [-1]}})",
           R"({"layer2": {"live_physics_mode": "invalid_mode"}})",
           R"({"layer2": {"live_crypt_contraction_shelter_scale": 1.5}})",
           R"({"oxygen": {"preset": "tissue_robin_healthy_dtn", "luminal_transfer_coeff": 1.0e-5}})",
           R"({"layer2": {"live_crypt_contraction_shelter_scale": -0.1}})",
           R"({"layer2": {"pulses": [{"washout_fraction": 0.5}]}})",
           R"({"layer2": {"pulses": [{"time_s": -10.0, "washout_fraction": 0.5}]}})",
           R"({"layer2": {"pulses": [{"time_s": 60.0, "washout_fraction": 0.7, "mortality_fraction": 0.5}]}})",
           R"({"layer2": {"pulses": [{"time_s": 60.0, "washout_fraction": 0.5, "patch_types": ["bogus"]}]}})",
       }) {
    {
      std::ofstream out(path);
      out << bad_json;
    }
    bool rejected = false;
    try {
      (void)InputParser::parse(path);
    } catch (const ConfigError&) {
      rejected = true;
    }
    std::remove(path.c_str());
    expect(rejected,
           std::string("invalid layer2 config should throw ConfigError: ")
               + bad_json);
  }

  // Layer-3 INTERFACES_V2 array keys (JSON + flat)
  {
    const std::string l3_json = R"({
      "layer3": {
        "k_micro_per_mm2": [41000.0, 56000.0, 51000.0],
        "cecum_k_micro_per_mm2": [42000.0, 57000.0, 52000.0],
        "transverse_k_micro_per_mm2": [43000.0, 58000.0, 53000.0],
        "descending_k_micro_per_mm2": [44000.0, 59000.0, 54000.0],
        "guild_id_by_strain": [0, 1, 2]
      }
    })";
    {
      std::ofstream out(path);
      out << l3_json;
    }
    const SimulationConfig l3cfg = InputParser::parse(path);
    std::remove(path.c_str());
    expect(l3cfg.layer3.k_micro_per_mm2[0] == 41000.0 &&
               l3cfg.layer3.cecum.k_micro_per_mm2[1] == 57000.0 &&
               l3cfg.layer3.transverse.k_micro_per_mm2[2] == 53000.0 &&
               l3cfg.layer3.descending.k_micro_per_mm2[0] == 44000.0 &&
               l3cfg.layer3.guild_id_by_strain.size() == 3 &&
               l3cfg.layer3.guild_id_by_strain[2] == 2,
           "JSON layer3 array keys not ingested");

    SimulationConfig flat_l3 = InputParser::default_config();
    expect(InputParser::apply_flat_key(flat_l3, "layer3.k_micro_per_mm2",
                                       "45000,60000,55000") &&
               InputParser::apply_flat_key(flat_l3, "layer3.cecum_k_micro_per_mm2",
                                           "46000,61000,56000") &&
               InputParser::apply_flat_key(flat_l3, "layer3.transverse_k_micro_per_mm2",
                                           "47000,62000,57000") &&
               InputParser::apply_flat_key(flat_l3, "layer3.descending_k_micro_per_mm2",
                                           "48000,63000,58000") &&
               InputParser::apply_flat_key(flat_l3, "layer3.guild_id_by_strain",
                                           "2,1,0"),
           "flat layer3 array keys not accepted");
    expect(flat_l3.layer3.k_micro_per_mm2[0] == 45000.0 &&
               flat_l3.layer3.cecum.k_micro_per_mm2[1] == 61000.0 &&
               flat_l3.layer3.transverse.k_micro_per_mm2[2] == 57000.0 &&
               flat_l3.layer3.descending.k_micro_per_mm2[0] == 48000.0 &&
               flat_l3.layer3.guild_id_by_strain.size() == 3 &&
               flat_l3.layer3.guild_id_by_strain[0] == 2,
           "flat layer3 array keys not ingested");
  }

  // Stage 1 Track C (PR-C1 / C1-07) JSON + flat + key-order invariance probes
  {
    const std::string c1_json_a = R"({
      "layer3": {
        "host_preset": "human_mri_v2",
        "ecology_v2_enabled": true,
        "colicin_enabled": true,
        "ecology": {
          "eco_env_tau_days": 3.5,
          "eco_env_sigma_shared": 0.18,
          "eco_env_sigma_guild": 0.45,
          "guild_partition_alpha": 0.65,
          "eco_host_load_log_sigma": 0.50,
          "eco_immigration_enabled": true,
          "eco_immigration_rate_per_day": 0.05,
          "eco_mutation_enabled": true,
          "eco_mutation_rate_per_day": 0.02
        },
        "calibration_hooks": {
          "t_unit_patch_mol_m3": 3.139272e-8,
          "t_unit_recalibration_status": "PENDING_POST_WAVE_F1",
          "spatial_hetero_overlap": 0.40,
          "sos_basal_vivo_scale": 0.20,
          "sos_lysis_prob_div": 0.015,
          "plasmid_carriage_cost": 0.007,
          "resistance_cost": 0.004,
          "toxin_protease_decay_s": 3.0e-4,
          "coprophagy_transfer_rate_per_day": 0.1,
          "coprophagy_bolus_cells": 2.0e5,
          "prophage_inducible_hazard_per_s": 1.9e-7,
          "prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION"
        },
        "purge": {
          "enabled": true,
          "protocol": "coordinated_mucosal_flush",
          "trigger_time_h": 24.0,
          "duration_h": 8.0,
          "lumen_wash_mult": 12.0,
          "mucosa_shear_mult": 3.0,
          "f_ecoli_post_purge": 0.01
        }
      },
      "initial_strains": [
        {
          "type": 0, "count": 50, "name": "Prod_B2", "phylogroup": "B2",
          "guild_id": 1, "regional_mu_bias": [-0.05, 0.0, 0.05],
          "regional_attach_bias": [0.8, 1.0, 1.2], "phenotype": "C",
          "target_receptor": "BtuB", "is_immune": true, "toxin_affinity": 0.9,
          "plasmid_cost": 0.006, "resistance_cost": 0.002,
          "sos_lysis_enabled": true, "is_lysogen": true
        }
      ]
    })";
    const std::string c1_json_b = R"({
      "layer3": {
        "purge": {
          "f_ecoli_post_purge": 0.01,
          "mucosa_shear_mult": 3.0,
          "lumen_wash_mult": 12.0,
          "duration_h": 8.0,
          "trigger_time_h": 24.0,
          "protocol": "coordinated_mucosal_flush",
          "enabled": true
        },
        "calibration_hooks": {
          "prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION",
          "prophage_inducible_hazard_per_s": 1.9e-7,
          "coprophagy_bolus_cells": 2.0e5,
          "coprophagy_transfer_rate_per_day": 0.1,
          "toxin_protease_decay_s": 3.0e-4,
          "resistance_cost": 0.004,
          "plasmid_carriage_cost": 0.007,
          "sos_lysis_prob_div": 0.015,
          "sos_basal_vivo_scale": 0.20,
          "spatial_hetero_overlap": 0.40,
          "t_unit_recalibration_status": "PENDING_POST_WAVE_F1",
          "t_unit_patch_mol_m3": 3.139272e-8
        },
        "ecology": {
          "eco_mutation_rate_per_day": 0.02,
          "eco_mutation_enabled": true,
          "eco_immigration_rate_per_day": 0.05,
          "eco_immigration_enabled": true,
          "eco_host_load_log_sigma": 0.50,
          "guild_partition_alpha": 0.65,
          "eco_env_sigma_guild": 0.45,
          "eco_env_sigma_shared": 0.18,
          "eco_env_tau_days": 3.5
        },
        "colicin_enabled": true,
        "ecology_v2_enabled": true,
        "host_preset": "human_mri_v2"
      },
      "initial_strains": [
        {
          "is_lysogen": true, "sos_lysis_enabled": true,
          "resistance_cost": 0.002, "plasmid_cost": 0.006,
          "toxin_affinity": 0.9, "is_immune": true,
          "target_receptor": "BtuB", "phenotype": "C",
          "regional_attach_bias": [0.8, 1.0, 1.2],
          "regional_mu_bias": [-0.05, 0.0, 0.05], "guild_id": 1,
          "phylogroup": "B2", "name": "Prod_B2", "count": 50, "type": 0
        }
      ]
    })";
    auto parse_str = [&](const std::string& s) {
      {
        std::ofstream out(path);
        out << s;
      }
      SimulationConfig parsed = InputParser::parse(path);
      std::remove(path.c_str());
      return parsed;
    };
    const SimulationConfig ca = parse_str(c1_json_a);
    const SimulationConfig cb = parse_str(c1_json_b);
    expect(ca.layer3.ecology_v2_enabled && cb.layer3.ecology_v2_enabled,
           "C1-07 ecology_v2_enabled ingested");
    expect(std::abs(ca.layer3.eco_env_tau_days - 3.5) < 1e-12 &&
               std::abs(cb.layer3.eco_env_tau_days - 3.5) < 1e-12,
           "C1-07 key-order invariant eco_env_tau_days");
    expect(std::abs(ca.layer3.guild_partition_alpha - 0.65) < 1e-12 &&
               std::abs(cb.layer3.guild_partition_alpha - 0.65) < 1e-12,
           "C1-07 key-order invariant guild_partition_alpha");
    expect(std::abs(ca.layer3.t_unit_patch_mol_m3 - 3.139272e-8) < 1e-18 &&
               std::abs(cb.layer3.t_unit_patch_mol_m3 - 3.139272e-8) < 1e-18,
           "C1-07 key-order invariant t_unit_patch_mol_m3");
    expect(std::abs(ca.layer3.prophage_inducible_hazard_per_s - 1.9e-7) < 1e-18 &&
               ca.layer3.has_prophage_inducible_hazard &&
               ca.layer3.prophage_recalibration_status ==
                   "PENDING_POST_FIXPROPHAGE_RECALIBRATION" &&
               cb.layer3.prophage_recalibration_status ==
                   "PENDING_POST_FIXPROPHAGE_RECALIBRATION",
           "C1-07 key-order invariant prophage recalibration hook");
    expect(ca.layer3.purge.enabled && cb.layer3.purge.enabled &&
               ca.layer3.purge.protocol ==
                   interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush &&
               cb.layer3.purge.protocol ==
                   interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush &&
               std::abs(ca.layer3.purge.f_ecoli_post_purge - 0.01) < 1e-12,
           "C1-07 key-order invariant nested purge object");
    expect(ca.initial_strains.size() == 1 && cb.initial_strains.size() == 1 &&
               ca.initial_strains[0].name == "Prod_B2" &&
               cb.initial_strains[0].name == "Prod_B2" &&
               ca.initial_strains[0].phylogroup == "B2" &&
               ca.initial_strains[0].guild_id == 1 &&
               ca.initial_strains[0].phenotype == "C" &&
               ca.initial_strains[0].target_receptor == "BtuB" &&
               ca.initial_strains[0].is_immune &&
               ca.initial_strains[0].is_lysogen &&
               ca.initial_strains[0].sos_lysis_enabled.value_or(false),
           "C1-07 initial_strains Track C fields key-order invariant");
  }

  {
    auto parse_str = [&](const std::string& s) {
      {
        std::ofstream out(path);
        out << s;
      }
      SimulationConfig parsed = InputParser::parse(path);
      std::remove(path.c_str());
      return parsed;
    };
    const std::string coh_a = R"({
      "layer3": {
        "cohousing_n_hosts": 3,
        "cohousing_initial_host_strains": [[0], [2], [1]],
        "coprophagy_transfer_rate_per_day": 0.2,
        "coprophagy_bolus_cells": 6.0e6,
        "coprophagy_pellet_halflife_h": 6.0
      }
    })";
    const std::string coh_b = R"({
      "layer3": {
        "coprophagy_pellet_halflife_h": 6.0,
        "coprophagy_bolus_cells": 6.0e6,
        "coprophagy_transfer_rate_per_day": 0.2,
        "cohousing_initial_host_strains": [[0], [2], [1]],
        "cohousing_n_hosts": 3
      }
    })";
    const SimulationConfig ca = parse_str(coh_a);
    const SimulationConfig cb = parse_str(coh_b);
    expect(ca.layer3.cohousing_n_hosts == 3 && cb.layer3.cohousing_n_hosts == 3 &&
               std::abs(ca.layer3.coprophagy_pellet_halflife_h - 6.0) < 1e-12 &&
               std::abs(cb.layer3.coprophagy_pellet_halflife_h - 6.0) < 1e-12,
           "cohousing_n_hosts and coprophagy_pellet_halflife_h key-order invariant");
    expect(ca.layer3.cohousing_initial_host_strains.size() == 3 &&
               ca.layer3.cohousing_initial_host_strains ==
                   cb.layer3.cohousing_initial_host_strains &&
               ca.layer3.cohousing_initial_host_strains[0] == std::vector<Int>{0} &&
               ca.layer3.cohousing_initial_host_strains[1] == std::vector<Int>{2} &&
               ca.layer3.cohousing_initial_host_strains[2] == std::vector<Int>{1},
           "cohousing_initial_host_strains JSON array round-trip & key-order invariant");
  }
  std::cout << "  test_strain_and_array_keys: checked strain + array keys\n";
}

void test_disabled_robin_infinity_round_trip() {
  const SimulationConfig original = InputParser::default_config();
  const std::string serialized = ConfigJson::serialize_document(original);
  expect(serialized.find(R"("toxin.lumen_transfer_length":"inf")")
             != std::string::npos,
         "default disabled Robin transfer should serialize as inf");

  const std::string path = source_path(
      "tests/fixtures/_config_ingestion_inf_round_trip.json");
  {
    std::ofstream out(path);
    out << serialized;
  }

  const char* previous = std::getenv("GUTIBM_STRICT_CONFIG");
  const std::string saved = previous == nullptr ? "" : previous;
  setenv("GUTIBM_STRICT_CONFIG", "1", 1);
  SimulationConfig restored = InputParser::default_config();
  bool parsed = true;
  try {
    restored = InputParser::parse(path);
  } catch (const ConfigError& ex) {
    parsed = false;
    record_failure("strict config rejected serialized infinity: "
                   + std::string(ex.what()));
  }
  if (previous == nullptr) {
    unsetenv("GUTIBM_STRICT_CONFIG");
  } else {
    setenv("GUTIBM_STRICT_CONFIG", saved.c_str(), 1);
  }
  std::remove(path.c_str());

  expect(parsed, "serialized default config should parse under strict mode");
  expect(std::isinf(restored.qssa.lumen_transfer_length)
             && restored.qssa.lumen_transfer_length > 0.0,
         "serialized default should retain disabled Robin transfer");
  expect(restored.qssa.lumen_transfer_basis == "effective",
         "disabled Robin round trip should retain effective basis");
  std::cout << "  test_disabled_robin_infinity_round_trip: PASSED\n";
}

const std::set<std::string, std::less<>>& rejected_legacy_keys() {
  static const std::set<std::string, std::less<>> keys = {
      "prophage.ros_damage_weight",
      "sos_cross_induction_rate",
      "bacteriocin.sos_cross_induction_rate"};
  return keys;
}

void test_rejected_legacy_keys() {
  for (const std::string& key : rejected_legacy_keys()) {
    SimulationConfig cfg = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(cfg, key, "1.0");
    } catch (const ConfigError&) {
      threw = true;
    }
    expect(threw, "legacy key '" + key + "' must throw ConfigError");
  }
  std::cout << "  test_rejected_legacy_keys: PASSED ("
            << rejected_legacy_keys().size() << " keys)\n";
}

// Completeness guard: the set of keys parsed by the sources must equal the set
// of keys tracked here. Adding a parser key without a probe (or removing a
// probe for a still-parsed key) fails CI.
void test_all_parser_keys_are_tracked() {
  std::set<std::string, std::less<>> source_keys;
  scan_source_keys(source_path("src/io/input_parser.cpp"), source_keys);
  scan_source_keys(source_path("src/io/config_json.cpp"), source_keys);
  expect(!source_keys.empty(), "failed to scan parser sources for config keys");

  std::set<std::string, std::less<>> covered;
  for (const Probe& p : build_probes()) covered.insert(p.key);
  for (const std::string& k : array_and_strain_keys()) covered.insert(k);
  for (const std::string& k : rejected_legacy_keys()) covered.insert(k);

  std::vector<std::string> untracked;   // parsed but no probe
  std::vector<std::string> stale;       // probe but no longer parsed
  for (const std::string& k : source_keys) {
    if (!covered.contains(k)) untracked.push_back(k);
  }
  for (const std::string& k : covered) {
    if (!source_keys.contains(k)) stale.push_back(k);
  }

  if (!untracked.empty()) {
    std::cerr << "ERROR: config keys parsed but NOT tracked by an ingestion probe:\n";
    for (const std::string& k : untracked) std::cerr << "  - " << k << "\n";
    std::cerr << "Add a probe in build_probes() (or array_and_strain_keys()) in "
                 "tests/test_config_ingestion.cpp.\n";
  }
  if (!stale.empty()) {
    std::cerr << "ERROR: ingestion probes for keys the parser no longer recognizes:\n";
    for (const std::string& k : stale) std::cerr << "  - " << k << "\n";
  }
  expect(untracked.empty(), "every parsed config key must have an ingestion probe");
  expect(stale.empty(), "remove ingestion probes for keys no longer parsed");

  std::cout << "  test_all_parser_keys_are_tracked: " << source_keys.size()
            << " parser keys checked against tracked probes\n";
}

int main() {
  std::cout << "=== Config Ingestion Tracking Tests ===\n";
  test_every_flat_key_ingests_via_apply();
  test_every_flat_key_ingests_via_json_document();
  test_strain_and_array_keys();
  test_disabled_robin_infinity_round_trip();
  test_rejected_legacy_keys();
  test_all_parser_keys_are_tracked();
  if (failure_counter().value != 0) {
    std::cerr << failure_counter().value << " config ingestion check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All config ingestion tracking tests passed.\n";
  return 0;
}
