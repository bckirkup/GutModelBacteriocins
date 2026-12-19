/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A2):
   PatchTableV2 implementation (strict JSON loader, fail-closed provenance
   verification, log-linear lookup, area-normalized capacity, and Track C
   WS2A v2 receptor-competitive + Hill colicin kernel).
   ----------------------------------------------------------------------- */

#include "patch_table_v2.h"

#include "error.h"
#include "path_utils.h"
#include "types.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <utility>
#include <variant>

#if __has_include(<format>)
#include <format>
#define GUTIBM_HAS_STD_FORMAT 1
#else
#define GUTIBM_HAS_STD_FORMAT 0
#endif

namespace gutibm::layer2 {

namespace {

using gutibm::ConfigError;
using gutibm::IOError;
using gutibm::to_underlying;

// ── Minimal strict RFC-8259 JSON DOM parser (zero external deps) ──────────

struct JsonValue;
using JsonObject = std::map<std::string, JsonValue, std::less<>>;
using JsonArray = std::vector<JsonValue>;
using KeySet = std::set<std::string, std::less<>>;

struct JsonValue {
  using Storage =
      std::variant<std::nullptr_t, bool, double, std::string, JsonArray, JsonObject>;
  Storage data = nullptr;
  bool is_integer_token = false;

  [[nodiscard]] bool is_bool() const noexcept {
    return std::holds_alternative<bool>(data);
  }
  [[nodiscard]] bool is_number() const noexcept {
    return std::holds_alternative<double>(data);
  }
  [[nodiscard]] bool is_string() const noexcept {
    return std::holds_alternative<std::string>(data);
  }
  [[nodiscard]] bool is_array() const noexcept {
    return std::holds_alternative<JsonArray>(data);
  }
  [[nodiscard]] bool is_object() const noexcept {
    return std::holds_alternative<JsonObject>(data);
  }

  [[nodiscard]] bool as_bool(std::string_view ctx) const {
    if (!is_bool()) {
      throw ConfigError("PatchTableV2 JSON: expected boolean for " + std::string(ctx));
    }
    return std::get<bool>(data);
  }

  [[nodiscard]] double as_number(std::string_view ctx) const {
    if (!is_number()) {
      throw ConfigError("PatchTableV2 JSON: expected number for " + std::string(ctx));
    }
    const double val = std::get<double>(data);
    if (!std::isfinite(val)) {
      throw ConfigError("PatchTableV2 JSON: non-finite number for " + std::string(ctx));
    }
    return val;
  }

  [[nodiscard]] int as_int(std::string_view ctx) const {
    if (!is_number() || !is_integer_token) {
      throw ConfigError("PatchTableV2 JSON: expected integer for " + std::string(ctx));
    }
    const double val = as_number(ctx);
    const double rounded = std::trunc(val);
    if (val != rounded || val < -2147483648.0 || val > 2147483647.0) {
      throw ConfigError("PatchTableV2 JSON: integer out of range for " + std::string(ctx));
    }
    return static_cast<int>(rounded);
  }

  [[nodiscard]] const std::string& as_string(std::string_view ctx) const {
    if (!is_string()) {
      throw ConfigError("PatchTableV2 JSON: expected string for " + std::string(ctx));
    }
    return std::get<std::string>(data);
  }

  [[nodiscard]] const JsonArray& as_array(std::string_view ctx) const {
    if (!is_array()) {
      throw ConfigError("PatchTableV2 JSON: expected array for " + std::string(ctx));
    }
    return std::get<JsonArray>(data);
  }

  [[nodiscard]] const JsonObject& as_object(std::string_view ctx) const {
    if (!is_object()) {
      throw ConfigError("PatchTableV2 JSON: expected object for " + std::string(ctx));
    }
    return std::get<JsonObject>(data);
  }
};

class StrictJsonParser {
 public:
  explicit StrictJsonParser(std::string_view text) : text_(text) {}

  [[nodiscard]] JsonValue parse_document() {
    skip_ws();
    JsonValue root = parse_value(0);
    skip_ws();
    if (pos_ != text_.size()) {
      throw ConfigError("PatchTableV2 JSON: unexpected trailing characters");
    }
    return root;
  }

 private:
  static constexpr int kMaxDepth = 32;

  [[nodiscard]] bool has_digit() const noexcept {
    return pos_ < text_.size() &&
           std::isdigit(static_cast<unsigned char>(text_[pos_])) != 0;
  }

  void skip_ws() noexcept {
    while (pos_ < text_.size()) {
      const char c = text_[pos_];
      if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
        ++pos_;
      } else {
        break;
      }
    }
  }

  [[nodiscard]] bool consume(char expected) noexcept {
    skip_ws();
    if (pos_ < text_.size() && text_[pos_] == expected) {
      ++pos_;
      return true;
    }
    return false;
  }

  void consume_digits(std::string_view err_msg) {
    if (!has_digit()) {
      throw ConfigError(std::string(err_msg));
    }
    while (has_digit()) {
      ++pos_;
    }
  }

  void consume_integer_part() {
    if (pos_ < text_.size() && text_[pos_] == '-') {
      ++pos_;
    }
    if (!has_digit()) {
      throw ConfigError("PatchTableV2 JSON: invalid number");
    }
    if (text_[pos_] == '0') {
      ++pos_;
      return;
    }
    consume_digits("PatchTableV2 JSON: invalid integer digits");
  }

  [[nodiscard]] bool consume_fraction_part() {
    if (pos_ >= text_.size() || text_[pos_] != '.') {
      return false;
    }
    ++pos_;
    consume_digits("PatchTableV2 JSON: invalid fractional number");
    return true;
  }

  [[nodiscard]] bool consume_exponent_part() {
    if (pos_ >= text_.size() || (text_[pos_] != 'e' && text_[pos_] != 'E')) {
      return false;
    }
    ++pos_;
    if (pos_ < text_.size() && (text_[pos_] == '+' || text_[pos_] == '-')) {
      ++pos_;
    }
    consume_digits("PatchTableV2 JSON: invalid exponent in number");
    return true;
  }

  [[nodiscard]] JsonValue parse_value(int depth) {
    if (depth > kMaxDepth) {
      throw ConfigError("PatchTableV2 JSON: nesting depth exceeded");
    }
    skip_ws();
    if (pos_ >= text_.size()) {
      throw ConfigError("PatchTableV2 JSON: unexpected end of input");
    }
    const char c = text_[pos_];
    if (c == '{') return parse_object(depth + 1);
    if (c == '[') return parse_array(depth + 1);
    if (c == '"') return JsonValue{parse_string(), false};
    if (c == 't' || c == 'f') return parse_bool();
    if (c == 'n') return parse_null();
    if (c == '-' || (c >= '0' && c <= '9')) return parse_number();
    throw ConfigError("PatchTableV2 JSON: invalid token");
  }

  [[nodiscard]] JsonValue parse_object(int depth) {
    ++pos_;  // consume '{'
    JsonObject obj;
    if (consume('}')) {
      return JsonValue{std::move(obj), false};
    }
    while (true) {
      skip_ws();
      std::string key = parse_string();
      if (!consume(':')) {
        throw ConfigError("PatchTableV2 JSON: expected ':' after object key");
      }
      JsonValue val = parse_value(depth);
      if (auto [it, inserted] = obj.try_emplace(std::move(key), std::move(val));
          !inserted) {
        throw ConfigError("PatchTableV2 JSON: duplicate key '" + it->first + "'");
      }
      if (consume('}')) {
        break;
      }
      if (!consume(',')) {
        throw ConfigError("PatchTableV2 JSON: expected ',' or '}' in object");
      }
    }
    return JsonValue{std::move(obj), false};
  }

  [[nodiscard]] JsonValue parse_array(int depth) {
    ++pos_;  // consume '['
    JsonArray arr;
    if (consume(']')) {
      return JsonValue{std::move(arr), false};
    }
    while (true) {
      arr.push_back(parse_value(depth));
      if (consume(']')) {
        break;
      }
      if (!consume(',')) {
        throw ConfigError("PatchTableV2 JSON: expected ',' or ']' in array");
      }
    }
    return JsonValue{std::move(arr), false};
  }

  [[nodiscard]] std::string parse_string() {
    skip_ws();
    if (pos_ >= text_.size() || text_[pos_] != '"') {
      throw ConfigError("PatchTableV2 JSON: expected string");
    }
    ++pos_;
    std::string out;
    while (pos_ < text_.size()) {
      const char c = text_[pos_++];
      if (c == '"') {
        return out;
      }
      if (c == '\\') {
        out.push_back(parse_escape());
      } else {
        if (static_cast<unsigned char>(c) < 0x20u) {
          throw ConfigError("PatchTableV2 JSON: unescaped control character");
        }
        out.push_back(c);
      }
    }
    throw ConfigError("PatchTableV2 JSON: unterminated string");
  }

  [[nodiscard]] char parse_escape() {
    if (pos_ >= text_.size()) {
      throw ConfigError("PatchTableV2 JSON: truncated escape sequence");
    }
    const char esc = text_[pos_++];
    switch (esc) {
      case '"':
      case '\\':
      case '/':
        return esc;
      case 'b':
        return '\b';
      case 'f':
        return '\f';
      case 'n':
        return '\n';
      case 'r':
        return '\r';
      case 't':
        return '\t';
      default:
        throw ConfigError("PatchTableV2 JSON: unsupported escape sequence");
    }
  }

  [[nodiscard]] JsonValue parse_bool() {
    if (text_.substr(pos_, 4) == "true") {
      pos_ += 4;
      return JsonValue{true, false};
    }
    if (text_.substr(pos_, 5) == "false") {
      pos_ += 5;
      return JsonValue{false, false};
    }
    throw ConfigError("PatchTableV2 JSON: invalid boolean literal");
  }

  [[nodiscard]] JsonValue parse_null() {
    if (text_.substr(pos_, 4) == "null") {
      pos_ += 4;
      return JsonValue{nullptr, false};
    }
    throw ConfigError("PatchTableV2 JSON: invalid null literal");
  }

  [[nodiscard]] JsonValue parse_number() {
    const std::size_t start = pos_;
    consume_integer_part();
    const bool has_frac = consume_fraction_part();
    const bool has_exp = consume_exponent_part();
    const bool is_int = !has_frac && !has_exp;

    const std::string token(text_.substr(start, pos_ - start));
    char* end_ptr = nullptr;
    const double val = std::strtod(token.c_str(), &end_ptr);
    if (end_ptr != token.c_str() + token.size() || !std::isfinite(val)) {
      throw ConfigError("PatchTableV2 JSON: non-finite or unparseable number '" +
                        token + "'");
    }
    return JsonValue{val, is_int};
  }

  std::string_view text_;
  std::size_t pos_ = 0;
};

// ── Schema/field validation helpers ───────────────────────────────────────

const JsonValue& require_field(const JsonObject& obj,
                               std::string_view key,
                               std::string_view section) {
  if (auto it = obj.find(key); it != obj.end()) {
    return it->second;
  }
  throw ConfigError("PatchTableV2: missing required field '" + std::string(key) +
                    "' in " + std::string(section));
}

void reject_unknown_keys(const JsonObject& obj,
                         const KeySet& allowed,
                         std::string_view section) {
  for (const auto& [key, unused] : obj) {
    (void)unused;
    if (!allowed.contains(key)) {
      throw ConfigError("PatchTableV2: unexpected property '" + key + "' in " +
                        std::string(section));
    }
  }
}

void require_positive(double val, std::string_view field) {
  if (!std::isfinite(val) || val <= 0.0) {
    throw ConfigError("PatchTableV2: field '" + std::string(field) +
                      "' must be finite and > 0");
  }
}

void require_non_negative(double val, std::string_view field) {
  if (!std::isfinite(val) || val < 0.0) {
    throw ConfigError("PatchTableV2: field '" + std::string(field) +
                      "' must be finite and >= 0");
  }
}

void require_unit_interval(double val, std::string_view field) {
  if (!std::isfinite(val) || val < 0.0 || val > 1.0) {
    throw ConfigError("PatchTableV2: field '" + std::string(field) +
                      "' must lie in [0, 1]");
  }
}

bool is_valid_git_sha(std::string_view sha) noexcept {
  if (sha.size() < 7 || sha.size() > 40) {
    return false;
  }
  return std::ranges::all_of(sha, [](char c) {
    return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
  });
}

std::array<double, 2> parse_iqr_pair(const JsonValue& val,
                                     std::string_view field) {
  const JsonArray& arr = val.as_array(field);
  if (arr.size() != 2) {
    throw ConfigError("PatchTableV2: field '" + std::string(field) +
                      "' must contain exactly 2 elements");
  }
  const double lo = arr[0].as_number(field);
  const double hi = arr[1].as_number(field);
  require_non_negative(lo, field);
  require_non_negative(hi, field);
  if (lo > hi) {
    throw ConfigError("PatchTableV2: IQR lower bound exceeds upper bound in '" +
                      std::string(field) + "'");
  }
  return {lo, hi};
}

std::string format_neg_o2_error(int excursions) {
#if GUTIBM_HAS_STD_FORMAT
  return std::format(
      "PatchTableV2: fail-closed numerics gate rejected table with "
      "max_negative_o2_excursions={} (must be 0)",
      excursions);
#else
  std::ostringstream oss;
  oss << "PatchTableV2: fail-closed numerics gate rejected table with "
      << "max_negative_o2_excursions=" << excursions << " (must be 0)";
  return oss.str();
#endif
}

std::string format_grid_count_error(std::size_t expected_total,
                                    std::size_t found_total) {
#if GUTIBM_HAS_STD_FORMAT
  return std::format(
      "PatchTableV2: expected {} grid entries (minimum 30), found {}",
      expected_total,
      found_total);
#else
  std::ostringstream oss;
  oss << "PatchTableV2: expected " << expected_total
      << " grid entries (minimum 30), found " << found_total;
  return oss.str();
#endif
}

PatchTableProvenance parse_provenance(const JsonObject& root_obj) {
  const std::string& schema_version =
      require_field(root_obj, "schema_version", "root").as_string("schema_version");
  if (schema_version != PatchTableV2::kExpectedSchemaVersion) {
    throw ConfigError("PatchTableV2: unsupported schema_version '" +
                      schema_version + "' (expected '2.0.0')");
  }

  const JsonObject& prov_obj =
      require_field(root_obj, "provenance", "root").as_object("provenance");
  static const KeySet kAllowedProvKeys = {
      "git_sha",
      "yield_carbon_mol_per_kg",
      "acid_inhibition_enabled",
      "acid_inhibition_Ki_mM",
      "grid_dx_m",
      "bio_dt_s",
      "calibration_horizon_s",
      "seeds_per_point",
      "oxygen_preset_hash",
      "max_negative_o2_excursions",
      "created_utc",
  };
  reject_unknown_keys(prov_obj, kAllowedProvKeys, "provenance");

  PatchTableProvenance prov;
  prov.schema_version = schema_version;
  prov.git_sha = require_field(prov_obj, "git_sha", "provenance").as_string("git_sha");
  if (!is_valid_git_sha(prov.git_sha)) {
    throw ConfigError("PatchTableV2: invalid provenance.git_sha '" + prov.git_sha + "'");
  }
  prov.yield_carbon_mol_per_kg =
      require_field(prov_obj, "yield_carbon_mol_per_kg", "provenance")
          .as_number("yield_carbon_mol_per_kg");
  require_positive(prov.yield_carbon_mol_per_kg, "yield_carbon_mol_per_kg");

  prov.acid_inhibition_enabled =
      require_field(prov_obj, "acid_inhibition_enabled", "provenance")
          .as_bool("acid_inhibition_enabled");
  prov.acid_inhibition_Ki_mM =
      require_field(prov_obj, "acid_inhibition_Ki_mM", "provenance")
          .as_number("acid_inhibition_Ki_mM");
  require_positive(prov.acid_inhibition_Ki_mM, "acid_inhibition_Ki_mM");

  prov.grid_dx_m =
      require_field(prov_obj, "grid_dx_m", "provenance").as_number("grid_dx_m");
  require_positive(prov.grid_dx_m, "grid_dx_m");

  prov.bio_dt_s =
      require_field(prov_obj, "bio_dt_s", "provenance").as_number("bio_dt_s");
  require_positive(prov.bio_dt_s, "bio_dt_s");

  prov.calibration_horizon_s =
      require_field(prov_obj, "calibration_horizon_s", "provenance")
          .as_number("calibration_horizon_s");
  if (!std::isfinite(prov.calibration_horizon_s) ||
      prov.calibration_horizon_s < 43200.0) {
    throw ConfigError("PatchTableV2: calibration_horizon_s must be >= 43200.0");
  }

  prov.seeds_per_point =
      require_field(prov_obj, "seeds_per_point", "provenance").as_int("seeds_per_point");
  if (prov.seeds_per_point < 3) {
    throw ConfigError("PatchTableV2: seeds_per_point must be >= 3");
  }

  prov.oxygen_preset_hash =
      require_field(prov_obj, "oxygen_preset_hash", "provenance")
          .as_string("oxygen_preset_hash");
  if (prov.oxygen_preset_hash.size() < 8) {
    throw ConfigError("PatchTableV2: oxygen_preset_hash must be at least 8 chars");
  }

  prov.max_negative_o2_excursions =
      require_field(prov_obj, "max_negative_o2_excursions", "provenance")
          .as_int("max_negative_o2_excursions");
  if (prov.max_negative_o2_excursions != 0) {
    throw ConfigError(format_neg_o2_error(prov.max_negative_o2_excursions));
  }

  if (auto it = prov_obj.find("created_utc"); it != prov_obj.end()) {
    prov.created_utc = it->second.as_string("created_utc");
  }
  return prov;
}

void verify_runtime_provenance(const PatchTableProvenance& prov,
                               double runtime_yield_carbon,
                               bool runtime_acid_inhibition_enabled,
                               std::string_view runtime_oxygen_preset_hash,
                               bool allow_unverified_legacy) {
  if (allow_unverified_legacy) {
    return;
  }
  if (!std::isfinite(runtime_yield_carbon) ||
      std::abs(prov.yield_carbon_mol_per_kg - runtime_yield_carbon) >
          PatchTableV2::kYieldTolerance) {
    throw ConfigError("PatchTableV2: provenance mismatch on yield_carbon_mol_per_kg");
  }
  if (prov.acid_inhibition_enabled != runtime_acid_inhibition_enabled) {
    throw ConfigError("PatchTableV2: provenance mismatch on acid_inhibition_enabled");
  }
  if (prov.oxygen_preset_hash != runtime_oxygen_preset_hash) {
    throw ConfigError("PatchTableV2: provenance mismatch on oxygen_preset_hash");
  }
}

std::vector<double> parse_axes(const JsonObject& root_obj) {
  const JsonObject& axes_obj =
      require_field(root_obj, "axes", "root").as_object("axes");
  static const KeySet kAllowedAxesKeys = {
      "supply_mult", "oxygen_regime", "geometry_stratum"};
  reject_unknown_keys(axes_obj, kAllowedAxesKeys, "axes");

  const JsonArray& supply_arr =
      require_field(axes_obj, "supply_mult", "axes").as_array("axes.supply_mult");
  if (supply_arr.size() < PatchTableV2::kMinSupplyPoints) {
    throw ConfigError("PatchTableV2: axes.supply_mult must have at least 5 items");
  }
  std::vector<double> supply_axis;
  supply_axis.reserve(supply_arr.size());
  for (const auto& item : supply_arr) {
    const double val = item.as_number("axes.supply_mult[]");
    require_positive(val, "axes.supply_mult[]");
    supply_axis.push_back(val);
  }
  std::ranges::sort(supply_axis);
  for (std::size_t i = 1; i < supply_axis.size(); ++i) {
    if (supply_axis[i] <= supply_axis[i - 1]) {
      throw ConfigError("PatchTableV2: duplicate supply_mult value in axes");
    }
  }

  const JsonArray& o2_arr =
      require_field(axes_obj, "oxygen_regime", "axes").as_array("axes.oxygen_regime");
  std::set<OxygenRegime> o2_set;
  for (const auto& item : o2_arr) {
    const auto regime = oxygen_regime_from_string(item.as_string("axes.oxygen_regime[]"));
    if (!regime.has_value()) {
      throw ConfigError("PatchTableV2: unknown oxygen_regime in axes");
    }
    o2_set.insert(*regime);
  }
  if (o2_set.size() != 3) {
    throw ConfigError("PatchTableV2: axes.oxygen_regime must contain all 3 regimes");
  }

  const JsonArray& geom_arr =
      require_field(axes_obj, "geometry_stratum", "axes")
          .as_array("axes.geometry_stratum");
  std::set<GeometryStratum> geom_set;
  for (const auto& item : geom_arr) {
    const auto stratum =
        geometry_stratum_from_string(item.as_string("axes.geometry_stratum[]"));
    if (!stratum.has_value()) {
      throw ConfigError("PatchTableV2: unknown geometry_stratum in axes");
    }
    geom_set.insert(*stratum);
  }
  if (geom_set.size() != 2) {
    throw ConfigError("PatchTableV2: axes.geometry_stratum must contain both strata");
  }
  return supply_axis;
}

ReceptorKernelParams parse_receptor_params(const JsonObject& rec_obj,
                                           std::string_view name) {
  static const KeySet kAllowedRecKeys = {
      "kd_tox_mol_m3", "kd_lig_mol_m3", "kill_rate_per_s", "ligand_scale"};
  reject_unknown_keys(rec_obj, kAllowedRecKeys, name);

  ReceptorKernelParams params;
  params.kd_tox_mol_m3 =
      require_field(rec_obj, "kd_tox_mol_m3", name).as_number("kd_tox_mol_m3");
  params.kd_lig_mol_m3 =
      require_field(rec_obj, "kd_lig_mol_m3", name).as_number("kd_lig_mol_m3");
  params.kill_rate_per_s =
      require_field(rec_obj, "kill_rate_per_s", name).as_number("kill_rate_per_s");
  params.ligand_scale =
      require_field(rec_obj, "ligand_scale", name).as_number("ligand_scale");

  require_positive(params.kd_tox_mol_m3, "kd_tox_mol_m3");
  require_positive(params.kd_lig_mol_m3, "kd_lig_mol_m3");
  require_positive(params.kill_rate_per_s, "kill_rate_per_s");
  require_positive(params.ligand_scale, "ligand_scale");
  return params;
}

ColicinKernelDefaultsV2 parse_colicin_defaults(const JsonObject& root_obj) {
  const JsonObject& col_obj =
      require_field(root_obj, "colicin_kernel_defaults", "root")
          .as_object("colicin_kernel_defaults");
  static const KeySet kAllowedColKeys = {
      "T_unit_patch_mol_m3",
      "k_clear_ref_per_s",
      "spatial_hetero_overlap",
      "plasmid_carriage_cost_mu_frac",
      "resistance_cost_mu_frac",
      "hill_exponent",
      "receptors",
  };
  reject_unknown_keys(col_obj, kAllowedColKeys, "colicin_kernel_defaults");

  ColicinKernelDefaultsV2 defaults;
  defaults.T_unit_patch_mol_m3 =
      require_field(col_obj, "T_unit_patch_mol_m3", "colicin_kernel_defaults")
          .as_number("T_unit_patch_mol_m3");
  require_positive(defaults.T_unit_patch_mol_m3, "T_unit_patch_mol_m3");

  defaults.k_clear_ref_per_s =
      require_field(col_obj, "k_clear_ref_per_s", "colicin_kernel_defaults")
          .as_number("k_clear_ref_per_s");
  require_positive(defaults.k_clear_ref_per_s, "k_clear_ref_per_s");

  defaults.spatial_hetero_overlap =
      require_field(col_obj, "spatial_hetero_overlap", "colicin_kernel_defaults")
          .as_number("spatial_hetero_overlap");
  require_unit_interval(defaults.spatial_hetero_overlap, "spatial_hetero_overlap");

  defaults.plasmid_carriage_cost_mu_frac =
      require_field(col_obj, "plasmid_carriage_cost_mu_frac", "colicin_kernel_defaults")
          .as_number("plasmid_carriage_cost_mu_frac");
  if (!std::isfinite(defaults.plasmid_carriage_cost_mu_frac) ||
      defaults.plasmid_carriage_cost_mu_frac < 0.0 ||
      defaults.plasmid_carriage_cost_mu_frac > 0.5) {
    throw ConfigError("PatchTableV2: plasmid_carriage_cost_mu_frac out of [0, 0.5]");
  }

  defaults.resistance_cost_mu_frac =
      require_field(col_obj, "resistance_cost_mu_frac", "colicin_kernel_defaults")
          .as_number("resistance_cost_mu_frac");
  if (!std::isfinite(defaults.resistance_cost_mu_frac) ||
      defaults.resistance_cost_mu_frac < 0.0 ||
      defaults.resistance_cost_mu_frac > 0.5) {
    throw ConfigError("PatchTableV2: resistance_cost_mu_frac out of [0, 0.5]");
  }

  defaults.hill_exponent =
      require_field(col_obj, "hill_exponent", "colicin_kernel_defaults")
          .as_number("hill_exponent");
  if (!std::isfinite(defaults.hill_exponent) || defaults.hill_exponent < 1.0 ||
      defaults.hill_exponent > 4.0) {
    throw ConfigError("PatchTableV2: hill_exponent out of [1.0, 4.0]");
  }

  const JsonObject& recs_obj =
      require_field(col_obj, "receptors", "colicin_kernel_defaults")
          .as_object("receptors");
  static const KeySet kAllowedReceptorNames = {"BtuB", "FepA", "CirA", "FhuA"};
  reject_unknown_keys(recs_obj, kAllowedReceptorNames, "receptors");

  for (const auto& name : kAllowedReceptorNames) {
    const JsonObject& rec_obj =
        require_field(recs_obj, name, "receptors").as_object(name);
    const auto rec_enum = receptor_type_from_string(name);
    if (!rec_enum.has_value()) {
      throw ConfigError("PatchTableV2: unknown receptor '" + name + "'");
    }
    defaults.receptors[to_underlying(*rec_enum)] = parse_receptor_params(rec_obj, name);
  }
  return defaults;
}

PatchTableEntryV2 parse_entry(const JsonObject& obj) {
  static const KeySet kAllowedEntryKeys = {
      "supply_mult",
      "oxygen_regime",
      "geometry_stratum",
      "patch_area_mm2_ref",
      "inner_thickness_um",
      "outer_thickness_um",
      "K_inner_per_mm2",
      "K_outer_per_mm2",
      "mu_eff_inner_per_s",
      "mu_eff_outer_per_s",
      "f_ferment_mean",
      "o2_apical_mmHg_mean",
      "o2_top_mmHg_mean",
      "T_unit_patch_mol_m3",
      "k_clear_mucus_per_s",
      "rho_half_colicin_per_mm2",
      "K_inner_iqr_per_mm2",
      "K_outer_iqr_per_mm2",
      "n_seeds_verified",
  };
  reject_unknown_keys(obj, kAllowedEntryKeys, "entries[]");

  PatchTableEntryV2 entry;
  entry.supply_mult =
      require_field(obj, "supply_mult", "entry").as_number("supply_mult");
  require_positive(entry.supply_mult, "entry.supply_mult");

  const std::string& o2_str =
      require_field(obj, "oxygen_regime", "entry").as_string("oxygen_regime");
  const auto o2_opt = oxygen_regime_from_string(o2_str);
  if (!o2_opt.has_value()) {
    throw ConfigError("PatchTableV2: invalid entry.oxygen_regime '" + o2_str + "'");
  }
  entry.oxygen_regime = *o2_opt;

  const std::string& geom_str =
      require_field(obj, "geometry_stratum", "entry").as_string("geometry_stratum");
  const auto geom_opt = geometry_stratum_from_string(geom_str);
  if (!geom_opt.has_value()) {
    throw ConfigError("PatchTableV2: invalid entry.geometry_stratum '" + geom_str + "'");
  }
  entry.geometry_stratum = *geom_opt;

  entry.patch_area_mm2_ref =
      require_field(obj, "patch_area_mm2_ref", "entry").as_number("patch_area_mm2_ref");
  require_positive(entry.patch_area_mm2_ref, "patch_area_mm2_ref");

  entry.inner_thickness_um =
      require_field(obj, "inner_thickness_um", "entry").as_number("inner_thickness_um");
  require_positive(entry.inner_thickness_um, "inner_thickness_um");

  entry.outer_thickness_um =
      require_field(obj, "outer_thickness_um", "entry").as_number("outer_thickness_um");
  require_non_negative(entry.outer_thickness_um, "outer_thickness_um");

  entry.K_inner_per_mm2 =
      require_field(obj, "K_inner_per_mm2", "entry").as_number("K_inner_per_mm2");
  require_non_negative(entry.K_inner_per_mm2, "K_inner_per_mm2");

  entry.K_outer_per_mm2 =
      require_field(obj, "K_outer_per_mm2", "entry").as_number("K_outer_per_mm2");
  require_non_negative(entry.K_outer_per_mm2, "K_outer_per_mm2");

  entry.mu_eff_inner_per_s =
      require_field(obj, "mu_eff_inner_per_s", "entry").as_number("mu_eff_inner_per_s");
  require_non_negative(entry.mu_eff_inner_per_s, "mu_eff_inner_per_s");

  entry.mu_eff_outer_per_s =
      require_field(obj, "mu_eff_outer_per_s", "entry").as_number("mu_eff_outer_per_s");
  require_non_negative(entry.mu_eff_outer_per_s, "mu_eff_outer_per_s");

  entry.f_ferment_mean =
      require_field(obj, "f_ferment_mean", "entry").as_number("f_ferment_mean");
  require_unit_interval(entry.f_ferment_mean, "f_ferment_mean");

  entry.o2_apical_mmHg_mean =
      require_field(obj, "o2_apical_mmHg_mean", "entry")
          .as_number("o2_apical_mmHg_mean");
  require_non_negative(entry.o2_apical_mmHg_mean, "o2_apical_mmHg_mean");

  entry.o2_top_mmHg_mean =
      require_field(obj, "o2_top_mmHg_mean", "entry").as_number("o2_top_mmHg_mean");
  require_non_negative(entry.o2_top_mmHg_mean, "o2_top_mmHg_mean");

  entry.T_unit_patch_mol_m3 =
      require_field(obj, "T_unit_patch_mol_m3", "entry")
          .as_number("T_unit_patch_mol_m3");
  require_positive(entry.T_unit_patch_mol_m3, "T_unit_patch_mol_m3");

  entry.k_clear_mucus_per_s =
      require_field(obj, "k_clear_mucus_per_s", "entry")
          .as_number("k_clear_mucus_per_s");
  require_positive(entry.k_clear_mucus_per_s, "k_clear_mucus_per_s");

  entry.rho_half_colicin_per_mm2 =
      require_field(obj, "rho_half_colicin_per_mm2", "entry")
          .as_number("rho_half_colicin_per_mm2");
  require_positive(entry.rho_half_colicin_per_mm2, "rho_half_colicin_per_mm2");

  if (auto it = obj.find("K_inner_iqr_per_mm2"); it != obj.end()) {
    entry.K_inner_iqr_per_mm2 = parse_iqr_pair(it->second, "K_inner_iqr_per_mm2");
  }
  if (auto it = obj.find("K_outer_iqr_per_mm2"); it != obj.end()) {
    entry.K_outer_iqr_per_mm2 = parse_iqr_pair(it->second, "K_outer_iqr_per_mm2");
  }

  entry.n_seeds_verified =
      require_field(obj, "n_seeds_verified", "entry").as_int("n_seeds_verified");
  if (entry.n_seeds_verified < 3) {
    throw ConfigError("PatchTableV2: entry.n_seeds_verified must be >= 3");
  }
  return entry;
}

std::optional<std::size_t> find_supply_index(const std::vector<double>& axis,
                                             double target) noexcept {
  for (std::size_t i = 0; i < axis.size(); ++i) {
    if (std::abs(axis[i] - target) <= 1.0e-12 * std::max(1.0, axis[i])) {
      return i;
    }
  }
  return std::nullopt;
}

double round_to_decimals(double value, int decimals) noexcept {
  const double scale = std::pow(10.0, static_cast<double>(decimals));
  return std::round(value * scale) / scale;
}

void append_reference_header(std::ostringstream& out,
                             const ColicinKernelDefaultsV2& defaults) {
  out << "{\n";
  out << R"(  "schema_version": "2.0.0",)" << "\n";
  out << R"(  "provenance": {)" << "\n";
  out << R"(    "git_sha": "4540795",)" << "\n";
  out << R"(    "yield_carbon_mol_per_kg": )" << PatchTableV2::kReferenceYieldCarbon << ",\n";
  out << R"(    "acid_inhibition_enabled": false,)" << "\n";
  out << R"(    "acid_inhibition_Ki_mM": 2.0,)" << "\n";
  out << R"(    "grid_dx_m": 4.0e-6,)" << "\n";
  out << R"(    "bio_dt_s": 60.0,)" << "\n";
  out << R"(    "calibration_horizon_s": 86400.0,)" << "\n";
  out << R"(    "seeds_per_point": 5,)" << "\n";
  out << R"(    "oxygen_preset_hash": ")" << PatchTableV2::kReferenceOxygenPresetHash
      << R"(",)" << "\n";
  out << R"(    "max_negative_o2_excursions": 0,)" << "\n";
  out << R"(    "created_utc": "2026-12-18T00:00:00Z")" << "\n";
  out << "  },\n";
  out << R"(  "axes": {)" << "\n";
  out << R"(    "supply_mult": [0.25, 0.5, 1.0, 2.0, 4.0],)" << "\n";
  out << R"(    "oxygen_regime": ["anoxic", "tissue_robin_healthy", "tissue_robin_inflamed"],)"
      << "\n";
  out << R"(    "geometry_stratum": ["cecal_crypt_60um", "distal_dualzone_150um"])" << "\n";
  out << "  },\n";
  out << R"(  "colicin_kernel_defaults": {)" << "\n";
  out << R"(    "T_unit_patch_mol_m3": )" << defaults.T_unit_patch_mol_m3 << ",\n";
  out << R"(    "k_clear_ref_per_s": )" << defaults.k_clear_ref_per_s << ",\n";
  out << R"(    "spatial_hetero_overlap": )" << defaults.spatial_hetero_overlap << ",\n";
  out << R"(    "plasmid_carriage_cost_mu_frac": )"
      << defaults.plasmid_carriage_cost_mu_frac << ",\n";
  out << R"(    "resistance_cost_mu_frac": )" << defaults.resistance_cost_mu_frac << ",\n";
  out << R"(    "hill_exponent": )" << defaults.hill_exponent << ",\n";
  out << R"(    "receptors": {)" << "\n";
  static constexpr std::array<ReceptorType, 4> kReceptors = {
      ReceptorType::BtuB, ReceptorType::FepA, ReceptorType::CirA, ReceptorType::FhuA};
  for (std::size_t r = 0; r < kReceptors.size(); ++r) {
    const auto rec = kReceptors[r];
    const auto& p = defaults.receptors[to_underlying(rec)];
    out << R"(      ")" << to_string(rec) << R"(": {)"
        << R"("kd_tox_mol_m3": )" << p.kd_tox_mol_m3 << ", "
        << R"("kd_lig_mol_m3": )" << p.kd_lig_mol_m3 << ", "
        << R"("kill_rate_per_s": )" << p.kill_rate_per_s << ", "
        << R"("ligand_scale": )" << p.ligand_scale << "}";
    out << (r + 1 < kReceptors.size() ? ",\n" : "\n");
  }
  out << "    }\n";
  out << "  },\n";
}

void append_reference_entry(std::ostringstream& out,
                            GeometryStratum geom,
                            OxygenRegime o2,
                            double sm,
                            const ColicinKernelDefaultsV2& defaults,
                            bool& first_entry) {
  static constexpr std::array<double, 3> kO2Mult = {0.55, 1.00, 1.45};
  static constexpr std::array<double, 3> kO2Ferm = {1.00, 0.62, 0.18};
  static constexpr std::array<double, 3> kO2Apical = {0.0, 14.61, 41.65};
  static constexpr std::array<double, 3> kO2Top = {0.0, 9.22, 36.10};

  const bool is_cecal = (geom == GeometryStratum::CecalCrypt60um);
  const double inner_um = is_cecal ? 30.0 : 100.0;
  const double outer_um = is_cecal ? 30.0 : 50.0;
  const double retard = is_cecal ? 1.5 : 3.5;
  const double area_mm2 = 0.0036;
  const auto o_idx = static_cast<std::size_t>(to_underlying(o2));

  const double base_k = 2.8e4 * std::pow(sm, 1.15) * kO2Mult[o_idx];
  const double k_in = round_to_decimals((is_cecal ? 0.55 : 0.032) * base_k, 1);
  const double k_out = round_to_decimals((is_cecal ? 0.45 : 0.95) * base_k, 1);
  const double mu_base =
      1.6e-4 * (sm / (0.6 + sm)) * (0.7 + 0.3 * kO2Mult[o_idx]);
  const double k_clear = round_to_decimals(defaults.k_clear_ref_per_s / retard, 7);
  const double rho_half = round_to_decimals(250.0 / area_mm2, 1);

  if (!first_entry) {
    out << ",\n";
  }
  first_entry = false;
  out << "    {\n";
  out << R"(      "supply_mult": )" << sm << ",\n";
  out << R"(      "oxygen_regime": ")" << to_string(o2) << R"(",)" << "\n";
  out << R"(      "geometry_stratum": ")" << to_string(geom) << R"(",)" << "\n";
  out << R"(      "patch_area_mm2_ref": )" << area_mm2 << ",\n";
  out << R"(      "inner_thickness_um": )" << inner_um << ",\n";
  out << R"(      "outer_thickness_um": )" << outer_um << ",\n";
  out << R"(      "K_inner_per_mm2": )" << k_in << ",\n";
  out << R"(      "K_outer_per_mm2": )" << k_out << ",\n";
  out << R"(      "mu_eff_inner_per_s": )" << round_to_decimals(mu_base, 7) << ",\n";
  out << R"(      "mu_eff_outer_per_s": )" << round_to_decimals(mu_base * 0.92, 7) << ",\n";
  out << R"(      "f_ferment_mean": )" << kO2Ferm[o_idx] << ",\n";
  out << R"(      "o2_apical_mmHg_mean": )" << kO2Apical[o_idx] << ",\n";
  out << R"(      "o2_top_mmHg_mean": )" << kO2Top[o_idx] << ",\n";
  out << R"(      "T_unit_patch_mol_m3": )" << defaults.T_unit_patch_mol_m3 << ",\n";
  out << R"(      "k_clear_mucus_per_s": )" << k_clear << ",\n";
  out << R"(      "rho_half_colicin_per_mm2": )" << rho_half << ",\n";
  out << R"(      "K_inner_iqr_per_mm2": [)" << round_to_decimals(0.85 * k_in, 1)
      << ", " << round_to_decimals(1.15 * k_in, 1) << "],\n";
  out << R"(      "K_outer_iqr_per_mm2": [)" << round_to_decimals(0.85 * k_out, 1)
      << ", " << round_to_decimals(1.15 * k_out, 1) << "],\n";
  out << R"(      "n_seeds_verified": 5)" << "\n";
  out << "    }";
}

void append_reference_entries_for_stratum(std::ostringstream& out,
                                          GeometryStratum geom,
                                          const ColicinKernelDefaultsV2& defaults,
                                          bool& first_entry) {
  using enum OxygenRegime;
  static constexpr std::array<OxygenRegime, 3> kO2 = {
      Anoxic,
      TissueRobinHealthy,
      TissueRobinInflamed,
  };
  static constexpr std::array<double, 5> kSupply = {0.25, 0.5, 1.0, 2.0, 4.0};
  for (const auto o2 : kO2) {
    for (const double sm : kSupply) {
      append_reference_entry(out, geom, o2, sm, defaults, first_entry);
    }
  }
}

}  // namespace

// ── Enum string conversions ───────────────────────────────────────────────

std::optional<OxygenRegime> oxygen_regime_from_string(
    std::string_view name) noexcept {
  using enum OxygenRegime;
  if (name == "anoxic") return Anoxic;
  if (name == "tissue_robin_healthy" || name == "tissue_robin_healthy_dtn") {
    return TissueRobinHealthy;
  }
  if (name == "tissue_robin_inflamed" || name == "tissue_robin_inflamed_dtn") {
    return TissueRobinInflamed;
  }
  return std::nullopt;
}

std::string_view to_string(OxygenRegime regime) noexcept {
  using enum OxygenRegime;
  switch (regime) {
    case Anoxic:
      return "anoxic";
    case TissueRobinHealthy:
      return "tissue_robin_healthy";
    case TissueRobinInflamed:
      return "tissue_robin_inflamed";
    case Count:
      break;
  }
  return "unknown";
}

std::optional<GeometryStratum> geometry_stratum_from_string(
    std::string_view name) noexcept {
  using enum GeometryStratum;
  if (name == "cecal_crypt_60um") return CecalCrypt60um;
  if (name == "distal_dualzone_150um") return DistalDualZone150um;
  return std::nullopt;
}

std::string_view to_string(GeometryStratum stratum) noexcept {
  using enum GeometryStratum;
  switch (stratum) {
    case CecalCrypt60um:
      return "cecal_crypt_60um";
    case DistalDualZone150um:
      return "distal_dualzone_150um";
    case Count:
      break;
  }
  return "unknown";
}

std::optional<ReceptorType> receptor_type_from_string(
    std::string_view name) noexcept {
  using enum ReceptorType;
  if (name == "BtuB") return BtuB;
  if (name == "FepA") return FepA;
  if (name == "CirA") return CirA;
  if (name == "FhuA") return FhuA;
  return std::nullopt;
}

std::string_view to_string(ReceptorType receptor) noexcept {
  using enum ReceptorType;
  switch (receptor) {
    case BtuB:
      return "BtuB";
    case FepA:
      return "FepA";
    case CirA:
      return "CirA";
    case FhuA:
      return "FhuA";
    case Count:
      break;
  }
  return "unknown";
}

// ── PatchTableV2 methods ──────────────────────────────────────────────────

std::size_t PatchTableV2::flat_index(GeometryStratum geom,
                                     OxygenRegime o2,
                                     std::size_t supply_idx) const noexcept {
  const auto g_idx = static_cast<std::size_t>(to_underlying(geom));
  const auto o_idx = static_cast<std::size_t>(to_underlying(o2));
  return ((g_idx * kNumOxygenRegimes) + o_idx) * supply_axis_.size() + supply_idx;
}

PatchTableV2 PatchTableV2::load_and_verify(
    const std::string& json_path,
    double runtime_yield_carbon,
    bool runtime_acid_inhibition_enabled,
    std::string_view runtime_oxygen_preset_hash,
    bool allow_unverified_legacy) {
  const std::string validated_path = gutibm::validate_input_file_path(json_path);
  std::ifstream in(validated_path, std::ios::in | std::ios::binary);
  if (!in.is_open()) {
    throw IOError("PatchTableV2: failed to open '" + validated_path + "'");
  }
  std::ostringstream buffer;
  buffer << in.rdbuf();
  if (!in.good() && !in.eof()) {
    throw IOError("PatchTableV2: failed to read '" + validated_path + "'");
  }
  return load_from_json_string(buffer.str(),
                               runtime_yield_carbon,
                               runtime_acid_inhibition_enabled,
                               runtime_oxygen_preset_hash,
                               allow_unverified_legacy);
}

PatchTableV2 PatchTableV2::load_from_json_string(
    std::string_view json_content,
    double runtime_yield_carbon,
    bool runtime_acid_inhibition_enabled,
    std::string_view runtime_oxygen_preset_hash,
    bool allow_unverified_legacy) {
  StrictJsonParser parser(json_content);
  const JsonValue root = parser.parse_document();
  const JsonObject& root_obj = root.as_object("root");

  static const KeySet kAllowedRootKeys = {
      "schema_version",
      "provenance",
      "axes",
      "colicin_kernel_defaults",
      "entries",
  };
  reject_unknown_keys(root_obj, kAllowedRootKeys, "root");

  PatchTableV2 table;
  table.provenance_ = parse_provenance(root_obj);
  verify_runtime_provenance(table.provenance_,
                            runtime_yield_carbon,
                            runtime_acid_inhibition_enabled,
                            runtime_oxygen_preset_hash,
                            allow_unverified_legacy);
  table.supply_axis_ = parse_axes(root_obj);
  table.colicin_defaults_ = parse_colicin_defaults(root_obj);

  const JsonArray& entries_arr =
      require_field(root_obj, "entries", "root").as_array("entries");
  const std::size_t expected_total =
      kNumGeometryStrata * kNumOxygenRegimes * table.supply_axis_.size();
  if (entries_arr.size() < kMinGridEntries || entries_arr.size() != expected_total) {
    throw ConfigError(format_grid_count_error(expected_total, entries_arr.size()));
  }

  table.entries_.resize(expected_total);
  std::vector<bool> populated(expected_total, false);
  for (const auto& entry_val : entries_arr) {
    PatchTableEntryV2 parsed = parse_entry(entry_val.as_object("entries[]"));
    const auto s_idx = find_supply_index(table.supply_axis_, parsed.supply_mult);
    if (!s_idx.has_value()) {
      throw ConfigError("PatchTableV2: entry supply_mult not found in axes.supply_mult");
    }
    const std::size_t idx =
        table.flat_index(parsed.geometry_stratum, parsed.oxygen_regime, *s_idx);
    if (populated[idx]) {
      throw ConfigError("PatchTableV2: duplicate grid point in entries");
    }
    populated[idx] = true;
    table.entries_[idx] = parsed;
  }

  if (std::ranges::any_of(populated, [](bool seen) { return !seen; })) {
    throw ConfigError("PatchTableV2: incomplete 3D surrogate grid");
  }
  return table;
}

std::string PatchTableV2::make_reference_json_for_tests() {
  static constexpr std::array<GeometryStratum, 2> kGeom = {
      GeometryStratum::CecalCrypt60um,
      GeometryStratum::DistalDualZone150um,
  };
  const ColicinKernelDefaultsV2 defaults;
  std::ostringstream out;
  out << std::setprecision(10);
  append_reference_header(out, defaults);
  out << R"(  "entries": [)" << "\n";
  bool first_entry = true;
  for (const auto geom : kGeom) {
    append_reference_entries_for_stratum(out, geom, defaults, first_entry);
  }
  out << "\n  ]\n}\n";
  return out.str();
}

PatchTableV2 PatchTableV2::make_reference_default_for_tests() {
  return load_from_json_string(make_reference_json_for_tests(),
                               kReferenceYieldCarbon,
                               kReferenceAcidInhibition,
                               kReferenceOxygenPresetHash,
                               false);
}

PatchTableEntryV2 PatchTableV2::lookup(double supply_mult,
                                       OxygenRegime oxygen_regime,
                                       GeometryStratum geometry_stratum) const {
  if (entries_.empty() || supply_axis_.empty()) {
    throw ConfigError("PatchTableV2::lookup called on uninitialized table");
  }
  if (!std::isfinite(supply_mult)) {
    throw ConfigError("PatchTableV2::lookup requires finite supply_mult");
  }
  if (to_underlying(oxygen_regime) >= kNumOxygenRegimes ||
      to_underlying(geometry_stratum) >= kNumGeometryStrata) {
    throw ConfigError("PatchTableV2::lookup received invalid regime or stratum enum");
  }

  const std::size_t n_supply = supply_axis_.size();
  if (supply_mult <= supply_axis_.front()) {
    return entries_[flat_index(geometry_stratum, oxygen_regime, 0)];
  }
  if (supply_mult >= supply_axis_.back()) {
    return entries_[flat_index(geometry_stratum, oxygen_regime, n_supply - 1)];
  }

  std::size_t hi = 1;
  while (hi < n_supply && supply_axis_[hi] < supply_mult) {
    ++hi;
  }
  const std::size_t lo = hi - 1;
  const double lx = std::log(supply_mult);
  const double lx0 = std::log(supply_axis_[lo]);
  const double lx1 = std::log(supply_axis_[hi]);
  const double w = std::clamp((lx - lx0) / (lx1 - lx0), 0.0, 1.0);

  const PatchTableEntryV2& e0 =
      entries_[flat_index(geometry_stratum, oxygen_regime, lo)];
  const PatchTableEntryV2& e1 =
      entries_[flat_index(geometry_stratum, oxygen_regime, hi)];

  PatchTableEntryV2 out;
  out.supply_mult = supply_mult;
  out.oxygen_regime = oxygen_regime;
  out.geometry_stratum = geometry_stratum;
  out.patch_area_mm2_ref =
      std::max(0.0, std::lerp(e0.patch_area_mm2_ref, e1.patch_area_mm2_ref, w));
  out.inner_thickness_um =
      std::max(0.0, std::lerp(e0.inner_thickness_um, e1.inner_thickness_um, w));
  out.outer_thickness_um =
      std::max(0.0, std::lerp(e0.outer_thickness_um, e1.outer_thickness_um, w));
  out.K_inner_per_mm2 =
      std::max(0.0, std::lerp(e0.K_inner_per_mm2, e1.K_inner_per_mm2, w));
  out.K_outer_per_mm2 =
      std::max(0.0, std::lerp(e0.K_outer_per_mm2, e1.K_outer_per_mm2, w));
  out.mu_eff_inner_per_s =
      std::max(0.0, std::lerp(e0.mu_eff_inner_per_s, e1.mu_eff_inner_per_s, w));
  out.mu_eff_outer_per_s =
      std::max(0.0, std::lerp(e0.mu_eff_outer_per_s, e1.mu_eff_outer_per_s, w));
  out.f_ferment_mean =
      std::clamp(std::lerp(e0.f_ferment_mean, e1.f_ferment_mean, w), 0.0, 1.0);
  out.o2_apical_mmHg_mean =
      std::max(0.0, std::lerp(e0.o2_apical_mmHg_mean, e1.o2_apical_mmHg_mean, w));
  out.o2_top_mmHg_mean =
      std::max(0.0, std::lerp(e0.o2_top_mmHg_mean, e1.o2_top_mmHg_mean, w));
  out.T_unit_patch_mol_m3 =
      std::max(0.0, std::lerp(e0.T_unit_patch_mol_m3, e1.T_unit_patch_mol_m3, w));
  out.k_clear_mucus_per_s =
      std::max(0.0, std::lerp(e0.k_clear_mucus_per_s, e1.k_clear_mucus_per_s, w));
  out.rho_half_colicin_per_mm2 = std::max(
      0.0, std::lerp(e0.rho_half_colicin_per_mm2, e1.rho_half_colicin_per_mm2, w));
  out.K_inner_iqr_per_mm2 = {
      std::max(0.0,
               std::lerp(e0.K_inner_iqr_per_mm2[0], e1.K_inner_iqr_per_mm2[0], w)),
      std::max(0.0,
               std::lerp(e0.K_inner_iqr_per_mm2[1], e1.K_inner_iqr_per_mm2[1], w)),
  };
  out.K_outer_iqr_per_mm2 = {
      std::max(0.0,
               std::lerp(e0.K_outer_iqr_per_mm2[0], e1.K_outer_iqr_per_mm2[0], w)),
      std::max(0.0,
               std::lerp(e0.K_outer_iqr_per_mm2[1], e1.K_outer_iqr_per_mm2[1], w)),
  };
  out.n_seeds_verified = std::min(e0.n_seeds_verified, e1.n_seeds_verified);
  return out;
}

double PatchTableV2::patch_area_mm2_from_meters(double lx_m, double ly_m) {
  if (!std::isfinite(lx_m) || !std::isfinite(ly_m) || lx_m < 0.0 || ly_m < 0.0) {
    throw ConfigError("PatchTableV2: patch dimensions must be finite and >= 0");
  }
  return (lx_m * 1.0e3) * (ly_m * 1.0e3);
}

double PatchTableV2::capacity_inner_cells(const PatchTableEntryV2& entry,
                                          double patch_area_mm2) {
  if (!std::isfinite(patch_area_mm2) || patch_area_mm2 < 0.0) {
    throw ConfigError("PatchTableV2: patch_area_mm2 must be finite and >= 0");
  }
  if (!std::isfinite(entry.K_inner_per_mm2) || entry.K_inner_per_mm2 < 0.0) {
    throw ConfigError("PatchTableV2: K_inner_per_mm2 must be finite and >= 0");
  }
  return entry.K_inner_per_mm2 * patch_area_mm2;
}

double PatchTableV2::capacity_outer_cells(const PatchTableEntryV2& entry,
                                          double patch_area_mm2) {
  if (!std::isfinite(patch_area_mm2) || patch_area_mm2 < 0.0) {
    throw ConfigError("PatchTableV2: patch_area_mm2 must be finite and >= 0");
  }
  if (!std::isfinite(entry.K_outer_per_mm2) || entry.K_outer_per_mm2 < 0.0) {
    throw ConfigError("PatchTableV2: K_outer_per_mm2 must be finite and >= 0");
  }
  return entry.K_outer_per_mm2 * patch_area_mm2;
}

double PatchTableV2::compute_colicin_kill_rate_per_s(
    const PatchTableEntryV2& entry,
    ReceptorType receptor,
    double producer_fraction,
    double rho_total_per_mm2,
    double ligand_conc_mol_m3,
    double outer_retention,
    double spatial_overlap_override) const {
  const auto rec_idx = static_cast<std::size_t>(to_underlying(receptor));
  if (rec_idx >= colicin_defaults_.receptors.size()) {
    throw ConfigError("PatchTableV2: invalid ReceptorType in colicin kernel");
  }
  if (!std::isfinite(producer_fraction) || !std::isfinite(rho_total_per_mm2) ||
      !std::isfinite(ligand_conc_mol_m3) || !std::isfinite(outer_retention)) {
    throw ConfigError("PatchTableV2: non-finite input to colicin kernel");
  }
  if (!std::isfinite(entry.k_clear_mucus_per_s) || entry.k_clear_mucus_per_s <= 0.0 ||
      !std::isfinite(entry.T_unit_patch_mol_m3) || entry.T_unit_patch_mol_m3 < 0.0) {
    throw ConfigError("PatchTableV2: invalid entry colicin parameters");
  }

  const double f_p = std::clamp(producer_fraction, 0.0, 1.0);
  const double rho = std::max(0.0, rho_total_per_mm2);
  if (f_p <= 0.0 || rho <= 0.0 || entry.T_unit_patch_mol_m3 <= 0.0) {
    return 0.0;
  }

  const ReceptorKernelParams& rec = colicin_defaults_.receptors[rec_idx];
  const double r_out = std::clamp(outer_retention, 0.0, 1.0);
  // Smooth mucus gel retention factor (Track B/A harmonized, kink-free in [0, 1]).
  const double k_clear_eff = entry.k_clear_mucus_per_s * (1.0 - 0.70 * r_out);
  const double clearance_scale = colicin_defaults_.k_clear_ref_per_s / k_clear_eff;
  const double t_eff = entry.T_unit_patch_mol_m3 * f_p * clearance_scale;
  const double l_eff = std::max(0.0, ligand_conc_mol_m3) * rec.ligand_scale;

  const double t_term = t_eff / rec.kd_tox_mol_m3;
  const double l_term = l_eff / rec.kd_lig_mol_m3;
  const double theta_tox = t_term / (1.0 + t_term + l_term);

  double h_rho = 1.0;
  if (entry.rho_half_colicin_per_mm2 > 0.0) {
    const double ratio = rho / entry.rho_half_colicin_per_mm2;
    const double r_h = std::pow(ratio, colicin_defaults_.hill_exponent);
    h_rho = std::isinf(r_h) ? 1.0 : (r_h / (1.0 + r_h));
  }

  const double overlap = (spatial_overlap_override >= 0.0)
                             ? std::clamp(spatial_overlap_override, 0.0, 1.0)
                             : colicin_defaults_.spatial_hetero_overlap;
  return rec.kill_rate_per_s * theta_tox * overlap * h_rho;
}

}  // namespace gutibm::layer2
