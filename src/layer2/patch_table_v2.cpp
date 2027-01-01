/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A2):
   PatchTableV2 implementation (strict JSON loader, fail-closed provenance
   verification, log-linear lookup, area-normalized capacity, and Track C
   WS2A v2 receptor-competitive + Hill colicin kernel).
   ----------------------------------------------------------------------- */

#include "patch_table_v2.h"

#include "error.h"
#include "random.h"
#include "path_utils.h"
#include "types.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <random>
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

// ── Schema v2 (format_version=4 / INTERFACES_V2) helpers ─────────────────

constexpr double kConstTol = 1.0e-9;

bool approx_eq(double a, double b, double rel_tol = kConstTol) noexcept {
  const double scale = std::max({1.0, std::abs(a), std::abs(b)});
  return std::abs(a - b) <= rel_tol * scale;
}

void require_approx_const(double val, double expected, std::string_view field) {
  if (!std::isfinite(val) || !approx_eq(val, expected)) {
    throw ConfigError("PatchTableV2: field '" + std::string(field) +
                      "' does not match locked INTERFACES_V2 constant");
  }
}

void require_true(bool val, std::string_view field) {
  if (!val) {
    throw ConfigError("PatchTableV2: fail-closed contract field '" +
                      std::string(field) + "' must be true");
  }
}

bool is_hex_lower(char c) noexcept {
  return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
}

bool is_digit_char(char c) noexcept {
  return c >= '0' && c <= '9';
}

bool is_alnum_lower(char c) noexcept {
  return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'z');
}

bool is_valid_hex_string(std::string_view s,
                         std::size_t min_len,
                         std::size_t max_len) noexcept {
  if (s.size() < min_len || s.size() > max_len) return false;
  return std::ranges::all_of(s, is_hex_lower);
}

bool is_valid_release_version(std::string_view ver) noexcept {
  if (ver.size() < 6 || ver.front() != 'v') return false;
  const std::string_view semver = ver.substr(1);
  std::size_t pos = 0;
  for (int part = 0; part < 3; ++part) {
    const std::size_t start = pos;
    while (pos < semver.size() && is_digit_char(semver[pos])) ++pos;
    if (pos == start) return false;
    if (part < 2) {
      if (pos >= semver.size() || semver[pos] != '.') return false;
      ++pos;
    }
  }
  return pos == semver.size();
}

// Exact match for Schema v2 ecr_archival_tag pattern:
//   ^(?:campaign-[a-z0-9][a-z0-9._-]{1,48}-[0-9a-f]{8}-[0-9]{8}
//      |release-v[0-9]+\.[0-9]+\.[0-9]+-[0-9a-f]{8})$
bool is_valid_ecr_archival_tag(std::string_view tag) noexcept {
  if (tag.starts_with("campaign-")) {
    const std::string_view rest = tag.substr(9);
    // Must end with -[0-9a-f]{8}-[0-9]{8} (18 chars total).
    if (rest.size() < 2 + 18) return false;
    const std::string_view date_part = rest.substr(rest.size() - 8);
    const char dash2 = rest[rest.size() - 9];
    const std::string_view sha_part = rest.substr(rest.size() - 17, 8);
    const char dash1 = rest[rest.size() - 18];
    const std::string_view slug = rest.substr(0, rest.size() - 18);
    if (dash1 != '-' || dash2 != '-') return false;
    if (!std::ranges::all_of(date_part, is_digit_char)) return false;
    if (!std::ranges::all_of(sha_part, is_hex_lower)) return false;
    if (slug.size() < 2 || slug.size() > 49) return false;
    if (!is_alnum_lower(slug.front())) return false;
    for (std::size_t i = 1; i < slug.size(); ++i) {
      const char ch = slug[i];
      if (!is_alnum_lower(ch) && ch != '.' && ch != '_' && ch != '-') {
        return false;
      }
    }
    return true;
  }
  if (tag.starts_with("release-v")) {
    const std::string_view rest = tag.substr(9);
    // Must end with -[0-9a-f]{8} (9 chars).
    if (rest.size() < 5 + 9) return false;
    const std::string_view sha_part = rest.substr(rest.size() - 8);
    if (rest[rest.size() - 9] != '-') return false;
    if (!std::ranges::all_of(sha_part, is_hex_lower)) return false;
    const std::string_view semver = rest.substr(0, rest.size() - 9);
    // Parse [0-9]+\.[0-9]+\.[0-9]+
    std::size_t pos = 0;
    for (int part = 0; part < 3; ++part) {
      const std::size_t start = pos;
      while (pos < semver.size() && is_digit_char(semver[pos])) ++pos;
      if (pos == start) return false;
      if (part < 2) {
        if (pos >= semver.size() || semver[pos] != '.') return false;
        ++pos;
      }
    }
    return pos == semver.size();
  }
  return false;
}

KnotStat parse_knot_stat(const JsonObject& obj, std::string_view ctx) {
  static const KeySet kAllowedKeys = {
      "mean", "sd", "n", "cv", "ci95_rel_half_width_pct"};
  reject_unknown_keys(obj, kAllowedKeys, ctx);

  KnotStat stat;
  stat.mean = require_field(obj, "mean", ctx).as_number("mean");
  require_non_negative(stat.mean, "mean");
  stat.sd = require_field(obj, "sd", ctx).as_number("sd");
  require_non_negative(stat.sd, "sd");
  stat.n = require_field(obj, "n", ctx).as_int("n");
  if (stat.n < PatchTableV2::kMinSeedsPerKnotV2) {
    throw ConfigError("PatchTableV2: KnotStat.n must be >= 10 in " +
                      std::string(ctx));
  }
  if (auto it = obj.find("cv"); it != obj.end()) {
    stat.cv = it->second.as_number("cv");
    require_non_negative(stat.cv, "cv");
  } else {
    stat.cv = (stat.mean > 0.0) ? (stat.sd / stat.mean) : 0.0;
  }
  if (auto it = obj.find("ci95_rel_half_width_pct"); it != obj.end()) {
    stat.ci95_rel_half_width_pct =
        it->second.as_number("ci95_rel_half_width_pct");
    require_non_negative(stat.ci95_rel_half_width_pct,
                         "ci95_rel_half_width_pct");
  } else {
    stat.ci95_rel_half_width_pct =
        (stat.mean > 0.0)
            ? (100.0 * 1.96 * stat.sd /
               (stat.mean * std::sqrt(static_cast<double>(stat.n))))
            : 0.0;
  }
  return stat;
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

void parse_v2_mucus_pair(const JsonObject& obj, std::string_view ctx) {
  static const KeySet kAllowedKeys = {"inner_penetration", "outer_retention"};
  reject_unknown_keys(obj, kAllowedKeys, ctx);
  require_unit_interval(
      require_field(obj, "inner_penetration", ctx).as_number("inner_penetration"),
      "inner_penetration");
  require_unit_interval(
      require_field(obj, "outer_retention", ctx).as_number("outer_retention"),
      "outer_retention");
}

void parse_v2_oxygen_preset_slot(const JsonObject& obj,
                                 std::string_view preset_name) {
  static const KeySet kAllowedKeys = {
      "luminal_robin_enabled",
      "k_transfer_m_s",
      "vbf_sink_per_s",
      "k_out_m_s",
      "luminal_boundary_conc_mol_m3",
      "lambda_um",
      "bi_lambda",
      "po2_z0_mmhg",
      "po2_z150_mmhg",
      "outer_100_150_mean_mmhg",
      "outer_ratio_vs_healthy",
  };
  reject_unknown_keys(obj, kAllowedKeys, preset_name);

  const bool robin_en =
      require_field(obj, "luminal_robin_enabled", preset_name)
          .as_bool("luminal_robin_enabled");
  require_non_negative(
      require_field(obj, "k_transfer_m_s", preset_name).as_number("k_transfer_m_s"),
      "k_transfer_m_s");
  require_non_negative(
      require_field(obj, "vbf_sink_per_s", preset_name).as_number("vbf_sink_per_s"),
      "vbf_sink_per_s");
  require_non_negative(
      require_field(obj, "k_out_m_s", preset_name).as_number("k_out_m_s"),
      "k_out_m_s");
  const double lum_bc =
      require_field(obj, "luminal_boundary_conc_mol_m3", preset_name)
          .as_number("luminal_boundary_conc_mol_m3");
  if (lum_bc != 0.0) {
    throw ConfigError("PatchTableV2: luminal_boundary_conc_mol_m3 must be 0.0");
  }
  require_non_negative(
      require_field(obj, "lambda_um", preset_name).as_number("lambda_um"),
      "lambda_um");
  require_non_negative(
      require_field(obj, "bi_lambda", preset_name).as_number("bi_lambda"),
      "bi_lambda");
  require_non_negative(
      require_field(obj, "po2_z0_mmhg", preset_name).as_number("po2_z0_mmhg"),
      "po2_z0_mmhg");
  const double po2_z150 =
      require_field(obj, "po2_z150_mmhg", preset_name).as_number("po2_z150_mmhg");
  require_non_negative(po2_z150, "po2_z150_mmhg");
  require_non_negative(
      require_field(obj, "outer_100_150_mean_mmhg", preset_name)
          .as_number("outer_100_150_mean_mmhg"),
      "outer_100_150_mean_mmhg");
  const double outer_ratio =
      require_field(obj, "outer_ratio_vs_healthy", preset_name)
          .as_number("outer_ratio_vs_healthy");
  require_non_negative(outer_ratio, "outer_ratio_vs_healthy");

  if (preset_name == "anoxic") {
    if (robin_en) {
      throw ConfigError("PatchTableV2: anoxic preset must have luminal_robin_enabled=false");
    }
  } else {
    require_true(robin_en, "luminal_robin_enabled");
    if (preset_name == "tissue_robin_healthy_dtn" && po2_z150 > 1.0) {
      throw ConfigError(
          "PatchTableV2: tissue_robin_healthy_dtn po2_z150_mmhg must be <= 1.0");
    }
    if (preset_name == "tissue_robin_antibiotic_dtn" && outer_ratio < 3.0) {
      throw ConfigError(
          "PatchTableV2: tissue_robin_antibiotic_dtn outer_ratio_vs_healthy must be >= 3.0");
    }
  }
}

PatchTableProvenance parse_v2_provenance(const JsonObject& root_obj) {
  const std::string& schema_version =
      require_field(root_obj, "schema_version", "root").as_string("schema_version");
  if (schema_version != PatchTableV2::kExpectedSchemaVersion) {
    throw ConfigError("PatchTableV2: unsupported schema_version '" +
                      schema_version + "' (expected '2.0.0')");
  }
  const int format_version =
      require_field(root_obj, "format_version", "root").as_int("format_version");
  if (format_version != PatchTableV2::kExpectedFormatVersion) {
    throw ConfigError("PatchTableV2: unsupported format_version (expected 4)");
  }
  const std::string& contract_id =
      require_field(root_obj, "contract_id", "root").as_string("contract_id");
  if (contract_id != PatchTableV2::kExpectedContractId) {
    throw ConfigError("PatchTableV2: unsupported contract_id '" + contract_id +
                      "' (expected 'INTERFACES_V2')");
  }

  const JsonObject& prov_obj =
      require_field(root_obj, "provenance", "root").as_object("provenance");
  static const KeySet kAllowedProvKeys = {
      "gutibm_git_sha",
      "generated_utc",
      "binary_platform",
      "ecr_archival_tag",
      "oxygen_preset_name",
      "oxygen_preset_hash",
      "bio_dt_s",
      "calibration_horizon_h",
      "evaluation_horizon_h",
      "terminal_window_start_h",
      "mucosal_adhesion_site_density_per_m3",
      "space_limited_growth_arrest_areal_fraction",
      "motility_swim_speed_m_per_s",
      "motility_surface_sensing_enabled",
      "seeds_per_point",
      "max_negative_o2_excursions",
      "o2_closure_semantics",
      "max_terminal_o2_negative_cells",
      "max_delivery_infeasible_steps",
      "strict_zero_reaction_clip_violations",
      "max_all_species_clip_to_flux_ratio",
      "wave_f0_signed_pass",
      "acid_inhibition_enabled",
      "split_campaign_provenance",
  };
  reject_unknown_keys(prov_obj, kAllowedProvKeys, "provenance");

  PatchTableProvenance prov;
  prov.schema_version = schema_version;
  prov.format_version = format_version;
  prov.contract_id = contract_id;
  prov.yield_carbon_mol_per_kg = PatchTableV2::kReferenceYieldCarbon;
  prov.is_legacy_v1 = false;

  prov.git_sha =
      require_field(prov_obj, "gutibm_git_sha", "provenance").as_string("gutibm_git_sha");
  if (!is_valid_git_sha(prov.git_sha)) {
    throw ConfigError("PatchTableV2: invalid provenance.gutibm_git_sha '" +
                      prov.git_sha + "'");
  }
  prov.created_utc =
      require_field(prov_obj, "generated_utc", "provenance").as_string("generated_utc");
  prov.binary_platform =
      require_field(prov_obj, "binary_platform", "provenance").as_string("binary_platform");
  if (prov.binary_platform != "linux_x86_64_cpu" &&
      prov.binary_platform != "linux_x86_64_cuda_t4" &&
      prov.binary_platform != "linux_x86_64_cuda_a10g") {
    throw ConfigError("PatchTableV2: unsupported provenance.binary_platform '" +
                      prov.binary_platform + "'");
  }
  prov.ecr_archival_tag =
      require_field(prov_obj, "ecr_archival_tag", "provenance").as_string("ecr_archival_tag");
  if (!is_valid_ecr_archival_tag(prov.ecr_archival_tag)) {
    throw ConfigError("PatchTableV2: mutable or malformed provenance.ecr_archival_tag '" +
                      prov.ecr_archival_tag + "'");
  }
  prov.oxygen_preset_name =
      require_field(prov_obj, "oxygen_preset_name", "provenance")
          .as_string("oxygen_preset_name");
  if (prov.oxygen_preset_name != "anoxic" &&
      prov.oxygen_preset_name != "tissue_robin_healthy_dtn" &&
      prov.oxygen_preset_name != "tissue_robin_antibiotic_dtn" &&
      prov.oxygen_preset_name != "tissue_robin_inflamed_dtn") {
    throw ConfigError("PatchTableV2: invalid provenance.oxygen_preset_name '" +
                      prov.oxygen_preset_name + "'");
  }
  prov.oxygen_preset_hash =
      require_field(prov_obj, "oxygen_preset_hash", "provenance")
          .as_string("oxygen_preset_hash");
  if (!is_valid_hex_string(prov.oxygen_preset_hash, 8, 64)) {
    throw ConfigError("PatchTableV2: invalid provenance.oxygen_preset_hash");
  }

  prov.bio_dt_s =
      require_field(prov_obj, "bio_dt_s", "provenance").as_number("bio_dt_s");
  require_positive(prov.bio_dt_s, "bio_dt_s");
  if (prov.bio_dt_s > PatchTableV2::kMaxBioDtS) {
    throw ConfigError("PatchTableV2: provenance.bio_dt_s must be <= 60.0");
  }

  const double horizon_h =
      require_field(prov_obj, "calibration_horizon_h", "provenance")
          .as_number("calibration_horizon_h");
  if (!std::isfinite(horizon_h) || horizon_h < 24.0) {
    throw ConfigError("PatchTableV2: provenance.calibration_horizon_h must be >= 24.0");
  }
  prov.calibration_horizon_s = horizon_h * 3600.0;

  prov.evaluation_horizon_h =
      require_field(prov_obj, "evaluation_horizon_h", "provenance")
          .as_number("evaluation_horizon_h");
  if (!std::isfinite(prov.evaluation_horizon_h) ||
      prov.evaluation_horizon_h <= 0.0 ||
      prov.evaluation_horizon_h >= horizon_h) {
    throw ConfigError(
        "PatchTableV2: provenance.evaluation_horizon_h must be positive and below calibration_horizon_h");
  }
  prov.terminal_window_start_h =
      require_field(prov_obj, "terminal_window_start_h", "provenance")
          .as_number("terminal_window_start_h");
  if (!std::isfinite(prov.terminal_window_start_h) ||
      prov.terminal_window_start_h < 0.0 ||
      prov.terminal_window_start_h >= prov.evaluation_horizon_h) {
    throw ConfigError(
        "PatchTableV2: provenance.terminal_window_start_h must be nonnegative and below evaluation_horizon_h");
  }
  prov.mucosal_adhesion_site_density_per_m3 =
      require_field(prov_obj, "mucosal_adhesion_site_density_per_m3", "provenance")
          .as_number("mucosal_adhesion_site_density_per_m3");
  require_positive(prov.mucosal_adhesion_site_density_per_m3,
                   "mucosal_adhesion_site_density_per_m3");
  prov.space_limited_growth_arrest_areal_fraction =
      require_field(prov_obj, "space_limited_growth_arrest_areal_fraction", "provenance")
          .as_number("space_limited_growth_arrest_areal_fraction");
  require_non_negative(prov.space_limited_growth_arrest_areal_fraction,
                       "space_limited_growth_arrest_areal_fraction");
  if (prov.space_limited_growth_arrest_areal_fraction > 1.0) {
    throw ConfigError(
        "PatchTableV2: provenance.space_limited_growth_arrest_areal_fraction must be <= 1.0");
  }
  prov.motility_swim_speed_m_per_s =
      require_field(prov_obj, "motility_swim_speed_m_per_s", "provenance")
          .as_number("motility_swim_speed_m_per_s");
  require_positive(prov.motility_swim_speed_m_per_s,
                   "motility_swim_speed_m_per_s");
  if (std::abs(prov.motility_swim_speed_m_per_s - 0.776e-6) > 1.0e-15) {
    throw ConfigError(
        "PatchTableV2: provenance.motility_swim_speed_m_per_s must equal "
        "0.776e-6 for SPD010_SURF0");
  }
  prov.motility_surface_sensing_enabled =
      require_field(prov_obj, "motility_surface_sensing_enabled", "provenance")
          .as_bool("motility_surface_sensing_enabled");
  if (prov.motility_surface_sensing_enabled) {
    throw ConfigError(
        "PatchTableV2: provenance.motility_surface_sensing_enabled must be "
        "false for SPD010_SURF0");
  }

  prov.seeds_per_point =
      require_field(prov_obj, "seeds_per_point", "provenance").as_int("seeds_per_point");
  if (prov.seeds_per_point < PatchTableV2::kMinSeedsPerKnotV2) {
    throw ConfigError("PatchTableV2: provenance.seeds_per_point must be >= 10");
  }

  prov.max_negative_o2_excursions =
      require_field(prov_obj, "max_negative_o2_excursions", "provenance")
          .as_int("max_negative_o2_excursions");
  if (prov.max_negative_o2_excursions < 0) {
    throw ConfigError(
        "PatchTableV2: provenance.max_negative_o2_excursions must be nonnegative");
  }

  prov.o2_closure_semantics =
      require_field(prov_obj, "o2_closure_semantics", "provenance")
          .as_string("o2_closure_semantics");
  if (prov.o2_closure_semantics != PatchTableV2::kAmendedO2ClosureSemantics) {
    throw ConfigError(
        "PatchTableV2: provenance.o2_closure_semantics does not match the amended terminal closure contract");
  }
  prov.max_terminal_o2_negative_cells =
      require_field(prov_obj, "max_terminal_o2_negative_cells", "provenance")
          .as_int("max_terminal_o2_negative_cells");
  if (prov.max_terminal_o2_negative_cells != 0) {
    throw ConfigError(
        "PatchTableV2: provenance.max_terminal_o2_negative_cells must be 0");
  }
  prov.max_delivery_infeasible_steps =
      require_field(prov_obj, "max_delivery_infeasible_steps", "provenance")
          .as_int("max_delivery_infeasible_steps");
  if (prov.max_delivery_infeasible_steps != 0) {
    throw ConfigError(
        "PatchTableV2: provenance.max_delivery_infeasible_steps must be 0");
  }
  prov.strict_zero_reaction_clip_violations =
      require_field(prov_obj, "strict_zero_reaction_clip_violations", "provenance")
          .as_int("strict_zero_reaction_clip_violations");
  if (prov.strict_zero_reaction_clip_violations != 0) {
    throw ConfigError(
        "PatchTableV2: provenance.strict_zero_reaction_clip_violations must be 0");
  }

  prov.max_all_species_clip_to_flux_ratio =
      require_field(prov_obj, "max_all_species_clip_to_flux_ratio", "provenance")
          .as_number("max_all_species_clip_to_flux_ratio");
  require_non_negative(prov.max_all_species_clip_to_flux_ratio,
                       "max_all_species_clip_to_flux_ratio");
  if (prov.max_all_species_clip_to_flux_ratio > PatchTableV2::kMaxClipToFluxRatio) {
    throw ConfigError(
        "PatchTableV2: provenance.max_all_species_clip_to_flux_ratio exceeds 1e-4");
  }

  prov.wave_f0_signed_pass =
      require_field(prov_obj, "wave_f0_signed_pass", "provenance")
          .as_bool("wave_f0_signed_pass");
  require_true(prov.wave_f0_signed_pass, "provenance.wave_f0_signed_pass");

  if (auto it = prov_obj.find("acid_inhibition_enabled"); it != prov_obj.end()) {
    prov.acid_inhibition_enabled = it->second.as_bool("acid_inhibition_enabled");
    prov.has_acid_inhibition_enabled = true;
  } else {
    prov.acid_inhibition_enabled = true;
    prov.has_acid_inhibition_enabled = false;
  }

  if (auto it = prov_obj.find("split_campaign_provenance"); it != prov_obj.end()) {
    const JsonObject& split =
        it->second.as_object("provenance.split_campaign_provenance");
    static const KeySet kSplitKeys = {
        "demographic_knots",
        "colicin_kernel_knots",
        "minimum_compatible_release",
        "superseded_locked_table_sha256",
        "coupled_takeover_revalidation_status",
        "note",
    };
    reject_unknown_keys(split, kSplitKeys, "provenance.split_campaign_provenance");
    static const KeySet kCampaignKeys = {
        "release_version", "ecr_archival_tag", "gutibm_git_sha",
        "generated_utc", "scope"};
    SplitCampaignProvenanceV2 split_prov;
    auto parse_lineage = [&](const char* sub_key) -> SplitCampaignLineageV2 {
      const JsonObject& sub =
          require_field(split, sub_key, "provenance.split_campaign_provenance")
              .as_object(sub_key);
      reject_unknown_keys(
          sub, kCampaignKeys,
          std::string("provenance.split_campaign_provenance.") + sub_key);
      SplitCampaignLineageV2 lin;
      lin.release_version =
          require_field(sub, "release_version", sub_key).as_string("release_version");
      if (lin.release_version.empty()) {
        throw ConfigError(std::string("PatchTableV2: empty split_campaign_provenance.") +
                          sub_key + ".release_version");
      }
      lin.ecr_archival_tag =
          require_field(sub, "ecr_archival_tag", sub_key).as_string("ecr_archival_tag");
      if (!is_valid_ecr_archival_tag(lin.ecr_archival_tag)) {
        throw ConfigError(std::string("PatchTableV2: invalid split_campaign_provenance.") +
                          sub_key + ".ecr_archival_tag");
      }
      lin.gutibm_git_sha =
          require_field(sub, "gutibm_git_sha", sub_key).as_string("gutibm_git_sha");
      if (!is_valid_git_sha(lin.gutibm_git_sha)) {
        throw ConfigError(std::string("PatchTableV2: invalid split_campaign_provenance.") +
                          sub_key + ".gutibm_git_sha");
      }
      lin.generated_utc =
          require_field(sub, "generated_utc", sub_key).as_string("generated_utc");
      if (lin.generated_utc.empty()) {
        throw ConfigError(std::string("PatchTableV2: empty split_campaign_provenance.") +
                          sub_key + ".generated_utc");
      }
      lin.scope = require_field(sub, "scope", sub_key).as_string("scope");
      if (lin.scope.empty()) {
        throw ConfigError(std::string("PatchTableV2: empty split_campaign_provenance.") +
                          sub_key + ".scope");
      }
      return lin;
    };
    split_prov.demographic_knots = parse_lineage("demographic_knots");
    split_prov.colicin_kernel_knots = parse_lineage("colicin_kernel_knots");

    split_prov.minimum_compatible_release =
        require_field(split, "minimum_compatible_release",
                      "provenance.split_campaign_provenance")
            .as_string("minimum_compatible_release");
    if (!is_valid_release_version(split_prov.minimum_compatible_release)) {
      throw ConfigError(
          "PatchTableV2: invalid provenance.split_campaign_provenance."
          "minimum_compatible_release '" +
          split_prov.minimum_compatible_release + "'");
    }

    split_prov.superseded_locked_table_sha256 =
        require_field(split, "superseded_locked_table_sha256",
                      "provenance.split_campaign_provenance")
            .as_string("superseded_locked_table_sha256");
    if (!is_valid_hex_string(split_prov.superseded_locked_table_sha256, 64, 64)) {
      throw ConfigError(
          "PatchTableV2: provenance.split_campaign_provenance."
          "superseded_locked_table_sha256 must be a 64-char lowercase hex SHA-256");
    }

    split_prov.coupled_takeover_revalidation_status =
        require_field(split, "coupled_takeover_revalidation_status",
                      "provenance.split_campaign_provenance")
            .as_string("coupled_takeover_revalidation_status");
    if (split_prov.coupled_takeover_revalidation_status !=
            "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE" &&
        split_prov.coupled_takeover_revalidation_status !=
            "VALIDATED_FOR_PROMOTED_TABLE") {
      throw ConfigError(
          "PatchTableV2: invalid provenance.split_campaign_provenance."
          "coupled_takeover_revalidation_status '" +
          split_prov.coupled_takeover_revalidation_status + "'");
    }

    if (auto note_it = split.find("note"); note_it != split.end()) {
      split_prov.note =
          note_it->second.as_string("provenance.split_campaign_provenance.note");
      if (split_prov.note.empty()) {
        throw ConfigError(
            "PatchTableV2: provenance.split_campaign_provenance.note must be non-empty");
      }
    }
    prov.split_campaign_provenance = std::move(split_prov);
  }
  return prov;
}

void parse_v2_stage0_oxygen_contract(const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "stage0_oxygen_contract", "root")
          .as_object("stage0_oxygen_contract");
  static const KeySet kAllowedKeys = {
      "stage0_lock_status",
      "d_o2_ref_m2_s",
      "c_tissue_mol_m3",
      "po2_tissue_mmhg",
      "henry_mmhg_per_mol_m3",
      "robin_face_extrapolated_default",
      "presets",
  };
  reject_unknown_keys(obj, kAllowedKeys, "stage0_oxygen_contract");

  if (require_field(obj, "stage0_lock_status", "stage0_oxygen_contract")
          .as_string("stage0_lock_status") != "LOCKED_WITH_SUBAGENT_6A_PR_S0_2") {
    throw ConfigError("PatchTableV2: stage0_lock_status mismatch");
  }
  require_approx_const(
      require_field(obj, "d_o2_ref_m2_s", "stage0_oxygen_contract").as_number("d_o2_ref_m2_s"),
      2.1e-9, "d_o2_ref_m2_s");
  require_approx_const(
      require_field(obj, "c_tissue_mol_m3", "stage0_oxygen_contract").as_number("c_tissue_mol_m3"),
      0.055, "c_tissue_mol_m3");
  require_approx_const(
      require_field(obj, "po2_tissue_mmhg", "stage0_oxygen_contract").as_number("po2_tissue_mmhg"),
      42.0, "po2_tissue_mmhg");
  const double henry =
      require_field(obj, "henry_mmhg_per_mol_m3", "stage0_oxygen_contract")
          .as_number("henry_mmhg_per_mol_m3");
  if (!std::isfinite(henry) || henry < 763.6 || henry > 763.7) {
    throw ConfigError("PatchTableV2: henry_mmhg_per_mol_m3 out of [763.6, 763.7]");
  }
  require_true(
      require_field(obj, "robin_face_extrapolated_default", "stage0_oxygen_contract")
          .as_bool("robin_face_extrapolated_default"),
      "robin_face_extrapolated_default");

  const JsonObject& presets =
      require_field(obj, "presets", "stage0_oxygen_contract").as_object("presets");
  static const KeySet kAllowedPresets = {
      "anoxic",
      "tissue_robin_healthy_dtn",
      "tissue_robin_antibiotic_dtn",
      "tissue_robin_inflamed_dtn",
  };
  reject_unknown_keys(presets, kAllowedPresets, "stage0_oxygen_contract.presets");
  for (const auto& name : kAllowedPresets) {
    parse_v2_oxygen_preset_slot(
        require_field(presets, name, "stage0_oxygen_contract.presets").as_object(name),
        name);
  }
}

void parse_v2_microcolony_coupling_law(const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "microcolony_coupling_law", "root")
          .as_object("microcolony_coupling_law");
  static const KeySet kAllowedKeys = {
      "mode",
      "forbid_uniform_k_dilution_for_colicins",
      "f_ecoli_default_human",
      "f_ecoli_bounds",
      "k_macro_formula",
      "k_micro_areal_normalization",
      "inv_a2_outer_ge_inner_enforced",
      "exit_scaling_law",
      "regional_monod_carbon_coupling",
  };
  reject_unknown_keys(obj, kAllowedKeys, "microcolony_coupling_law");

  if (require_field(obj, "mode", "microcolony_coupling_law").as_string("mode") !=
      "sparse_microcolony_occupancy") {
    throw ConfigError(
        "PatchTableV2: microcolony_coupling_law.mode must be 'sparse_microcolony_occupancy'");
  }
  require_true(
      require_field(obj, "forbid_uniform_k_dilution_for_colicins",
                    "microcolony_coupling_law")
          .as_bool("forbid_uniform_k_dilution_for_colicins"),
      "forbid_uniform_k_dilution_for_colicins");
  const double f_ecoli =
      require_field(obj, "f_ecoli_default_human", "microcolony_coupling_law")
          .as_number("f_ecoli_default_human");
  if (!std::isfinite(f_ecoli) || f_ecoli < 0.001 || f_ecoli > 0.01) {
    throw ConfigError("PatchTableV2: f_ecoli_default_human out of [0.001, 0.01]");
  }

  const JsonObject& bounds =
      require_field(obj, "f_ecoli_bounds", "microcolony_coupling_law")
          .as_object("f_ecoli_bounds");
  static const KeySet kBoundKeys = {"min", "max"};
  reject_unknown_keys(bounds, kBoundKeys, "f_ecoli_bounds");
  const double b_min = require_field(bounds, "min", "f_ecoli_bounds").as_number("min");
  const double b_max = require_field(bounds, "max", "f_ecoli_bounds").as_number("max");
  if (b_min <= 0.0 || b_min > 0.01 || b_max < 0.01 || b_max > 1.0) {
    throw ConfigError("PatchTableV2: invalid f_ecoli_bounds");
  }

  if (require_field(obj, "k_macro_formula", "microcolony_coupling_law")
          .as_string("k_macro_formula") != "K_macro = f_ecoli * K_micro") {
    throw ConfigError("PatchTableV2: invalid k_macro_formula");
  }

  const JsonObject& areal =
      require_field(obj, "k_micro_areal_normalization", "microcolony_coupling_law")
          .as_object("k_micro_areal_normalization");
  static const KeySet kArealKeys = {
      "units", "k_micro_cells_formula", "reference_patch_area_mm2"};
  reject_unknown_keys(areal, kArealKeys, "k_micro_areal_normalization");
  if (require_field(areal, "units", "k_micro_areal_normalization").as_string("units") !=
      "cells_per_mm2") {
    throw ConfigError("PatchTableV2: k_micro_areal_normalization.units must be cells_per_mm2");
  }
  if (require_field(areal, "k_micro_cells_formula", "k_micro_areal_normalization")
          .as_string("k_micro_cells_formula") !=
      "K_micro_cells = K_micro_per_mm2 * A_patch_mm2") {
    throw ConfigError("PatchTableV2: invalid k_micro_cells_formula");
  }
  require_approx_const(
      require_field(areal, "reference_patch_area_mm2", "k_micro_areal_normalization")
          .as_number("reference_patch_area_mm2"),
      0.09, "reference_patch_area_mm2");

  require_true(
      require_field(obj, "inv_a2_outer_ge_inner_enforced", "microcolony_coupling_law")
          .as_bool("inv_a2_outer_ge_inner_enforced"),
      "inv_a2_outer_ge_inner_enforced");

  const JsonObject& exit_law =
      require_field(obj, "exit_scaling_law", "microcolony_coupling_law")
          .as_object("exit_scaling_law");
  static const KeySet kExitKeys = {
      "scale_pool_exit_by_area_fraction",
      "regime_large_host_formula",
      "regime_small_host_formula",
      "arbitrary_cap_prohibited",
  };
  reject_unknown_keys(exit_law, kExitKeys, "exit_scaling_law");
  require_true(
      require_field(exit_law, "scale_pool_exit_by_area_fraction", "exit_scaling_law")
          .as_bool("scale_pool_exit_by_area_fraction"),
      "scale_pool_exit_by_area_fraction");
  if (require_field(exit_law, "regime_large_host_formula", "exit_scaling_law")
          .as_string("regime_large_host_formula") !=
      "if A_sim <= f_ecoli * A_region: S_exit = f_ecoli / area_frac, n_active = n_patches") {
    throw ConfigError("PatchTableV2: invalid regime_large_host_formula");
  }
  if (require_field(exit_law, "regime_small_host_formula", "exit_scaling_law")
          .as_string("regime_small_host_formula") !=
      "if f_ecoli * A_region < A_sim: S_exit = 1.0, n_active = max(1, round(f_ecoli * A_region / A_patch))") {
    throw ConfigError("PatchTableV2: invalid regime_small_host_formula");
  }
  require_true(
      require_field(exit_law, "arbitrary_cap_prohibited", "exit_scaling_law")
          .as_bool("arbitrary_cap_prohibited"),
      "arbitrary_cap_prohibited");

  const JsonObject& monod =
      require_field(obj, "regional_monod_carbon_coupling", "microcolony_coupling_law")
          .as_object("regional_monod_carbon_coupling");
  static const KeySet kMonodKeys = {
      "c_mucin_baseline_mol_m3", "km_carbon_mol_m3", "c_ref_mol_m3"};
  reject_unknown_keys(monod, kMonodKeys, "regional_monod_carbon_coupling");
  require_positive(
      require_field(monod, "c_mucin_baseline_mol_m3", "regional_monod_carbon_coupling")
          .as_number("c_mucin_baseline_mol_m3"),
      "c_mucin_baseline_mol_m3");
  require_positive(
      require_field(monod, "km_carbon_mol_m3", "regional_monod_carbon_coupling")
          .as_number("km_carbon_mol_m3"),
      "km_carbon_mol_m3");
  require_positive(
      require_field(monod, "c_ref_mol_m3", "regional_monod_carbon_coupling")
          .as_number("c_ref_mol_m3"),
      "c_ref_mol_m3");
}

interfaces_v2::MucusBarrierConfig parse_v2_mucus_barrier_contract(
    const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "mucus_barrier_contract", "root")
          .as_object("mucus_barrier_contract");
  static const KeySet kAllowedKeys = {
      "legacy_mucus_accessibility_deprecated",
      "c1_smooth_guaranteed",
      "weights",
      "human_mri_v2_defaults",
  };
  reject_unknown_keys(obj, kAllowedKeys, "mucus_barrier_contract");

  require_true(
      require_field(obj, "legacy_mucus_accessibility_deprecated",
                    "mucus_barrier_contract")
          .as_bool("legacy_mucus_accessibility_deprecated"),
      "legacy_mucus_accessibility_deprecated");
  require_true(
      require_field(obj, "c1_smooth_guaranteed", "mucus_barrier_contract")
          .as_bool("c1_smooth_guaranteed"),
      "c1_smooth_guaranteed");

  const JsonObject& w_obj =
      require_field(obj, "weights", "mucus_barrier_contract").as_object("weights");
  static const KeySet kWeightKeys = {
      "w_disrupt",
      "w_entrainment",
      "w_wash",
      "w_pool_exit",
      "c_reattach_amp",
      "c_establish_amp",
  };
  reject_unknown_keys(w_obj, kWeightKeys, "mucus_barrier_contract.weights");

  interfaces_v2::MucusBarrierConfig w;
  w.w_disrupt = require_field(w_obj, "w_disrupt", "weights").as_number("w_disrupt");
  w.w_entrainment =
      require_field(w_obj, "w_entrainment", "weights").as_number("w_entrainment");
  w.w_wash = require_field(w_obj, "w_wash", "weights").as_number("w_wash");
  w.w_pool_exit =
      require_field(w_obj, "w_pool_exit", "weights").as_number("w_pool_exit");
  w.c_reattach_amp =
      require_field(w_obj, "c_reattach_amp", "weights").as_number("c_reattach_amp");
  w.c_establish_amp =
      require_field(w_obj, "c_establish_amp", "weights").as_number("c_establish_amp");

  const auto& locked = interfaces_v2::kLockedC1MucusWeights;
  require_approx_const(w.w_disrupt, locked.w_disrupt, "weights.w_disrupt");
  require_approx_const(w.w_entrainment, locked.w_entrainment, "weights.w_entrainment");
  require_approx_const(w.w_wash, locked.w_wash, "weights.w_wash");
  require_approx_const(w.w_pool_exit, locked.w_pool_exit, "weights.w_pool_exit");
  require_approx_const(w.c_reattach_amp, locked.c_reattach_amp, "weights.c_reattach_amp");
  require_approx_const(w.c_establish_amp, locked.c_establish_amp,
                       "weights.c_establish_amp");

  const JsonObject& mri =
      require_field(obj, "human_mri_v2_defaults", "mucus_barrier_contract")
          .as_object("human_mri_v2_defaults");
  static const KeySet kRegionKeys = {"cecum", "transverse", "descending"};
  reject_unknown_keys(mri, kRegionKeys, "human_mri_v2_defaults");
  for (const auto& r : kRegionKeys) {
    parse_v2_mucus_pair(require_field(mri, r, "human_mri_v2_defaults").as_object(r), r);
  }
  return w;
}

void parse_v2_acid_inhibition_contract(const JsonObject& root_obj,
                                       PatchTableProvenance& prov) {
  const JsonObject& obj =
      require_field(root_obj, "acid_inhibition_contract", "root")
          .as_object("acid_inhibition_contract");
  static const KeySet kAllowedKeys = {
      "symmetric_layers_1_to_3",
      "legacy_lumen_only_bug_prohibited",
      "scfa_background_mM",
      "acetate_pka",
      "acid_inhibition_ki_mM",
      "acid_inhibition_max",
      "mucosal_ph_policy",
  };
  reject_unknown_keys(obj, kAllowedKeys, "acid_inhibition_contract");

  require_true(
      require_field(obj, "symmetric_layers_1_to_3", "acid_inhibition_contract")
          .as_bool("symmetric_layers_1_to_3"),
      "symmetric_layers_1_to_3");
  require_true(
      require_field(obj, "legacy_lumen_only_bug_prohibited",
                    "acid_inhibition_contract")
          .as_bool("legacy_lumen_only_bug_prohibited"),
      "legacy_lumen_only_bug_prohibited");

  const JsonObject& scfa =
      require_field(obj, "scfa_background_mM", "acid_inhibition_contract")
          .as_object("scfa_background_mM");
  static const KeySet kRegionKeys = {"cecum", "transverse", "descending"};
  reject_unknown_keys(scfa, kRegionKeys, "scfa_background_mM");
  require_approx_const(require_field(scfa, "cecum", "scfa_background_mM").as_number("cecum"),
                       125.0, "scfa_background_mM.cecum");
  require_approx_const(
      require_field(scfa, "transverse", "scfa_background_mM").as_number("transverse"),
      100.0, "scfa_background_mM.transverse");
  require_approx_const(
      require_field(scfa, "descending", "scfa_background_mM").as_number("descending"),
      80.0, "scfa_background_mM.descending");

  require_approx_const(
      require_field(obj, "acetate_pka", "acid_inhibition_contract").as_number("acetate_pka"),
      4.76, "acetate_pka");
  const double ki =
      require_field(obj, "acid_inhibition_ki_mM", "acid_inhibition_contract")
          .as_number("acid_inhibition_ki_mM");
  require_approx_const(ki, 2.0, "acid_inhibition_ki_mM");
  prov.acid_inhibition_Ki_mM = ki;
  require_approx_const(
      require_field(obj, "acid_inhibition_max", "acid_inhibition_contract")
          .as_number("acid_inhibition_max"),
      0.8, "acid_inhibition_max");

  const JsonObject& ph =
      require_field(obj, "mucosal_ph_policy", "acid_inhibition_contract")
          .as_object("mucosal_ph_policy");
  static const KeySet kPhKeys = {
      "default_mode",
      "juxtamucosal_buffered_ph",
      "bulk_luminal_ph",
      "pro04_sensitivity_documented",
  };
  reject_unknown_keys(ph, kPhKeys, "mucosal_ph_policy");
  const std::string& ph_mode =
      require_field(ph, "default_mode", "mucosal_ph_policy").as_string("default_mode");
  if (!interfaces_v2::mucosal_ph_mode_from_string(ph_mode).has_value()) {
    throw ConfigError("PatchTableV2: invalid mucosal_ph_policy.default_mode '" +
                      ph_mode + "'");
  }
  const double buf_ph =
      require_field(ph, "juxtamucosal_buffered_ph", "mucosal_ph_policy")
          .as_number("juxtamucosal_buffered_ph");
  if (!std::isfinite(buf_ph) || buf_ph < 6.8 || buf_ph > 7.4) {
    throw ConfigError("PatchTableV2: juxtamucosal_buffered_ph out of [6.8, 7.4]");
  }
  const JsonObject& bulk_ph =
      require_field(ph, "bulk_luminal_ph", "mucosal_ph_policy")
          .as_object("bulk_luminal_ph");
  reject_unknown_keys(bulk_ph, kRegionKeys, "bulk_luminal_ph");
  require_approx_const(require_field(bulk_ph, "cecum", "bulk_luminal_ph").as_number("cecum"),
                       6.25, "bulk_luminal_ph.cecum");
  require_approx_const(
      require_field(bulk_ph, "transverse", "bulk_luminal_ph").as_number("transverse"),
      6.6, "bulk_luminal_ph.transverse");
  require_approx_const(
      require_field(bulk_ph, "descending", "bulk_luminal_ph").as_number("descending"),
      6.8, "bulk_luminal_ph.descending");
  require_true(
      require_field(ph, "pro04_sensitivity_documented", "mucosal_ph_policy")
          .as_bool("pro04_sensitivity_documented"),
      "pro04_sensitivity_documented");
}

ColicinKernelDefaultsV2 parse_v2_colicin_and_prophage_binding(
    const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "colicin_and_prophage_binding", "root")
          .as_object("colicin_and_prophage_binding");
  static const KeySet kAllowedKeys = {
      "receptor_source_of_truth",
      "plasmid_cost_default",
      "resistance_cost_default",
      "per_benchmark_cost_override_prohibited",
      "btub_kd_cole_mol_m3",
      "btub_kd_b12_mol_m3",
      "fepa_kd_colb_mol_m3",
      "fepa_kd_feent_mol_m3",
      "cira_kd_colia_mol_m3",
      "cira_kd_lin_feent_mol_m3",
      "cira_linearized_fraction",
      "t_unit_patch_mol_m3",
      "t_unit_recalibration_status",
      "prophage_inducible_hazard_decoupled_from_sos",
      "prophage_recalibration_status",
      "mucus_retardation_by_region",
      "rho_half_colicin_per_mm2",
      "hill_exponent",
      "prophage_handoff_provenance",
      "group_b_fepa_quarantine",
      "colicin_t_unit_regime_policy",
  };
  reject_unknown_keys(obj, kAllowedKeys, "colicin_and_prophage_binding");

  if (require_field(obj, "receptor_source_of_truth", "colicin_and_prophage_binding")
          .as_string("receptor_source_of_truth") !=
      "cpp_head_fix_receptor_0438578_read_only") {
    throw ConfigError("PatchTableV2: invalid receptor_source_of_truth");
  }

  ColicinKernelDefaultsV2 defaults;
  defaults.plasmid_carriage_cost_mu_frac =
      require_field(obj, "plasmid_cost_default", "colicin_and_prophage_binding")
          .as_number("plasmid_cost_default");
  require_approx_const(defaults.plasmid_carriage_cost_mu_frac, 0.006,
                       "plasmid_cost_default");
  defaults.resistance_cost_mu_frac =
      require_field(obj, "resistance_cost_default", "colicin_and_prophage_binding")
          .as_number("resistance_cost_default");
  require_approx_const(defaults.resistance_cost_mu_frac, 0.003,
                       "resistance_cost_default");
  require_true(
      require_field(obj, "per_benchmark_cost_override_prohibited",
                    "colicin_and_prophage_binding")
          .as_bool("per_benchmark_cost_override_prohibited"),
      "per_benchmark_cost_override_prohibited");

  const double btub_tox =
      require_field(obj, "btub_kd_cole_mol_m3", "colicin_and_prophage_binding")
          .as_number("btub_kd_cole_mol_m3");
  const double btub_lig =
      require_field(obj, "btub_kd_b12_mol_m3", "colicin_and_prophage_binding")
          .as_number("btub_kd_b12_mol_m3");
  const double fepa_tox =
      require_field(obj, "fepa_kd_colb_mol_m3", "colicin_and_prophage_binding")
          .as_number("fepa_kd_colb_mol_m3");
  const double fepa_lig =
      require_field(obj, "fepa_kd_feent_mol_m3", "colicin_and_prophage_binding")
          .as_number("fepa_kd_feent_mol_m3");
  const double cira_tox =
      require_field(obj, "cira_kd_colia_mol_m3", "colicin_and_prophage_binding")
          .as_number("cira_kd_colia_mol_m3");
  const double cira_lig =
      require_field(obj, "cira_kd_lin_feent_mol_m3", "colicin_and_prophage_binding")
          .as_number("cira_kd_lin_feent_mol_m3");
  const double cira_frac =
      require_field(obj, "cira_linearized_fraction", "colicin_and_prophage_binding")
          .as_number("cira_linearized_fraction");

  require_approx_const(btub_tox, 5.0e-7, "btub_kd_cole_mol_m3");
  require_approx_const(btub_lig, 1.0e-6, "btub_kd_b12_mol_m3");
  require_approx_const(fepa_tox, 2.0e-6, "fepa_kd_colb_mol_m3");
  require_approx_const(fepa_lig, 1.0e-6, "fepa_kd_feent_mol_m3");
  require_approx_const(cira_tox, 3.0e-6, "cira_kd_colia_mol_m3");
  require_approx_const(cira_lig, 7.3e-3, "cira_kd_lin_feent_mol_m3");
  require_approx_const(cira_frac, 0.30, "cira_linearized_fraction");

  defaults.receptors[to_underlying(ReceptorType::BtuB)] = {btub_tox, btub_lig, 1.0e-3, 1.0};
  defaults.receptors[to_underlying(ReceptorType::FepA)] = {fepa_tox, fepa_lig, 1.0e-3, 1.0};
  defaults.receptors[to_underlying(ReceptorType::CirA)] = {cira_tox, cira_lig, 1.0e-3, cira_frac};
  defaults.receptors[to_underlying(ReceptorType::FhuA)] = {2.5e-6, 1.0e-5, 1.0e-3, 1.0};

  defaults.T_unit_patch_mol_m3 =
      require_field(obj, "t_unit_patch_mol_m3", "colicin_and_prophage_binding")
          .as_number("t_unit_patch_mol_m3");
  require_positive(defaults.T_unit_patch_mol_m3, "t_unit_patch_mol_m3");

  const std::string& t_status_str =
      require_field(obj, "t_unit_recalibration_status", "colicin_and_prophage_binding")
          .as_string("t_unit_recalibration_status");
  const auto t_status =
      interfaces_v2::t_unit_recalibration_status_from_string(t_status_str);
  if (!t_status.has_value()) {
    throw ConfigError("PatchTableV2: invalid t_unit_recalibration_status '" +
                      t_status_str + "'");
  }
  defaults.t_unit_recalibration_status = *t_status;

  require_true(
      require_field(obj, "prophage_inducible_hazard_decoupled_from_sos",
                    "colicin_and_prophage_binding")
          .as_bool("prophage_inducible_hazard_decoupled_from_sos"),
      "prophage_inducible_hazard_decoupled_from_sos");
  const std::string& p_status_str =
      require_field(obj, "prophage_recalibration_status", "colicin_and_prophage_binding")
          .as_string("prophage_recalibration_status");
  const auto p_status =
      interfaces_v2::prophage_recalibration_status_from_string(p_status_str);
  if (!p_status.has_value()) {
    throw ConfigError("PatchTableV2: invalid prophage_recalibration_status '" +
                      p_status_str + "'");
  }
  defaults.prophage_recalibration_status = *p_status;

  const JsonObject& ret =
      require_field(obj, "mucus_retardation_by_region", "colicin_and_prophage_binding")
          .as_object("mucus_retardation_by_region");
  static const KeySet kRetKeys = {
      "cecum", "transverse", "descending", "area_weighted_mean"};
  reject_unknown_keys(ret, kRetKeys, "mucus_retardation_by_region");
  defaults.mucus_retardation_cecum =
      require_field(ret, "cecum", "mucus_retardation_by_region").as_number("cecum");
  defaults.mucus_retardation_transverse =
      require_field(ret, "transverse", "mucus_retardation_by_region")
          .as_number("transverse");
  defaults.mucus_retardation_descending =
      require_field(ret, "descending", "mucus_retardation_by_region")
          .as_number("descending");
  const double ret_mean =
      require_field(ret, "area_weighted_mean", "mucus_retardation_by_region")
          .as_number("area_weighted_mean");
  require_approx_const(defaults.mucus_retardation_cecum, 1.5,
                       "mucus_retardation_by_region.cecum");
  require_approx_const(defaults.mucus_retardation_transverse, 3.5,
                       "mucus_retardation_by_region.transverse");
  require_approx_const(defaults.mucus_retardation_descending, 3.5,
                       "mucus_retardation_by_region.descending");
  if (!std::isfinite(ret_mean) || ret_mean < 2.91 || ret_mean > 2.93) {
    throw ConfigError(
        "PatchTableV2: mucus_retardation_by_region.area_weighted_mean out of [2.91, 2.93]");
  }

  defaults.rho_half_colicin_per_mm2 =
      require_field(obj, "rho_half_colicin_per_mm2", "colicin_and_prophage_binding")
          .as_number("rho_half_colicin_per_mm2");
  require_positive(defaults.rho_half_colicin_per_mm2, "rho_half_colicin_per_mm2");

  defaults.hill_exponent =
      require_field(obj, "hill_exponent", "colicin_and_prophage_binding")
          .as_number("hill_exponent");
  require_non_negative(defaults.hill_exponent, "hill_exponent");

  if (auto it = obj.find("prophage_handoff_provenance"); it != obj.end()) {
    const JsonObject& hp =
        it->second.as_object("colicin_and_prophage_binding.prophage_handoff_provenance");
    static const KeySet kHpKeys = {
        "handoff_artifact",
        "schema_version",
        "status",
        "statistical_tier",
        "upstream_git_sha",
        "ecr_image",
        "h_spont_per_s",
        "h_nuclease_1pM_per_s",
        "h_nuclease_1uM_per_s",
        "h_total_1pM_per_s",
        "h_total_1uM_per_s",
        "b12_shielding_attenuation",
        "n_1pM",
        "n_1uM",
    };
    reject_unknown_keys(
        hp, kHpKeys, "colicin_and_prophage_binding.prophage_handoff_provenance");
    (void)require_field(hp, "handoff_artifact", "prophage_handoff_provenance")
        .as_string("handoff_artifact");
    const std::string& hp_status =
        require_field(hp, "status", "prophage_handoff_provenance").as_string("status");
    if (!interfaces_v2::prophage_recalibration_status_from_string(hp_status).has_value()) {
      throw ConfigError(
          "PatchTableV2: invalid prophage_handoff_provenance.status '" + hp_status + "'");
    }
  }

  if (auto it = obj.find("group_b_fepa_quarantine"); it != obj.end()) {
    const JsonObject& q =
        it->second.as_object("colicin_and_prophage_binding.group_b_fepa_quarantine");
    static const KeySet kQKeys = {
        "status",
        "advisory_id",
        "benchmark_id",
        "parameter",
        "locked_value_mol_m3",
        "literature_kd_range_mol_m3",
        "literature_reference",
        "rationale",
    };
    reject_unknown_keys(
        q, kQKeys, "colicin_and_prophage_binding.group_b_fepa_quarantine");
    (void)require_field(q, "status", "group_b_fepa_quarantine").as_string("status");
    (void)require_field(q, "advisory_id", "group_b_fepa_quarantine").as_string("advisory_id");
    (void)require_field(q, "benchmark_id", "group_b_fepa_quarantine").as_string("benchmark_id");
    (void)require_field(q, "parameter", "group_b_fepa_quarantine").as_string("parameter");
    require_approx_const(
        require_field(q, "locked_value_mol_m3", "group_b_fepa_quarantine")
            .as_number("locked_value_mol_m3"),
        2.0e-6, "group_b_fepa_quarantine.locked_value_mol_m3");
  }

  if (auto it = obj.find("colicin_t_unit_regime_policy"); it != obj.end()) {
    const JsonObject& pol =
        it->second.as_object("colicin_and_prophage_binding.colicin_t_unit_regime_policy");
    static const KeySet kPolKeys = {
        "measured_regimes",
        "measured_supply_knots",
        "boundary_clamping_policy",
        "scalar_fallback_regimes",
        "scalar_fallback_t_unit_mol_m3",
        "disclosure",
    };
    reject_unknown_keys(
        pol, kPolKeys, "colicin_and_prophage_binding.colicin_t_unit_regime_policy");
    (void)require_field(pol, "boundary_clamping_policy", "colicin_t_unit_regime_policy")
        .as_string("boundary_clamping_policy");
    require_positive(
        require_field(pol, "scalar_fallback_t_unit_mol_m3", "colicin_t_unit_regime_policy")
            .as_number("scalar_fallback_t_unit_mol_m3"),
        "colicin_t_unit_regime_policy.scalar_fallback_t_unit_mol_m3");
  }

  return defaults;
}

std::optional<BiosafetyScopeBoundariesV2> parse_v2_biosafety_scope_boundaries(
    const JsonObject& root_obj) {
  auto it = root_obj.find("biosafety_scope_boundaries");
  if (it == root_obj.end()) {
    return std::nullopt;
  }
  const JsonObject& obj = it->second.as_object("biosafety_scope_boundaries");
  static const KeySet kAllowedKeys = {
      "conjugation_modeled",
      "transduction_modeled",
      "orthogonal_kill_switch_required",
  };
  reject_unknown_keys(obj, kAllowedKeys, "biosafety_scope_boundaries");
  BiosafetyScopeBoundariesV2 bounds;
  bounds.conjugation_modeled =
      require_field(obj, "conjugation_modeled", "biosafety_scope_boundaries")
          .as_int("conjugation_modeled");
  if (bounds.conjugation_modeled != 0) {
    throw ConfigError(
        "PatchTableV2: biosafety_scope_boundaries.conjugation_modeled must be 0");
  }
  bounds.transduction_modeled =
      require_field(obj, "transduction_modeled", "biosafety_scope_boundaries")
          .as_bool("transduction_modeled");
  if (bounds.transduction_modeled) {
    throw ConfigError(
        "PatchTableV2: biosafety_scope_boundaries.transduction_modeled must be false");
  }
  bounds.orthogonal_kill_switch_required =
      require_field(obj, "orthogonal_kill_switch_required", "biosafety_scope_boundaries")
          .as_bool("orthogonal_kill_switch_required");
  if (!bounds.orthogonal_kill_switch_required) {
    throw ConfigError(
        "PatchTableV2: biosafety_scope_boundaries.orthogonal_kill_switch_required must be true");
  }
  return bounds;
}

UncertaintyPropagationV2 parse_v2_uncertainty_propagation(
    const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "uncertainty_propagation", "root")
          .as_object("uncertainty_propagation");
  static const KeySet kAllowedKeys = {
      "mode",
      "sampling_distribution",
      "adaptive_escalation",
      "min_layer3_mc_replicates",
      "require_per_knot_mean_sd_n",
  };
  reject_unknown_keys(obj, kAllowedKeys, "uncertainty_propagation");

  UncertaintyPropagationV2 u;
  u.mode = require_field(obj, "mode", "uncertainty_propagation").as_string("mode");
  if (u.mode != "layer3_monte_carlo_knot_sampling") {
    throw ConfigError(
        "PatchTableV2: uncertainty_propagation.mode must be 'layer3_monte_carlo_knot_sampling'");
  }
  u.sampling_distribution =
      require_field(obj, "sampling_distribution", "uncertainty_propagation")
          .as_string("sampling_distribution");
  if (u.sampling_distribution != "lognormal_moment_matched" &&
      u.sampling_distribution != "truncated_normal_positive") {
    throw ConfigError(
        "PatchTableV2: unsupported uncertainty_propagation.sampling_distribution '" +
        u.sampling_distribution + "'");
  }

  const JsonObject& esc =
      require_field(obj, "adaptive_escalation", "uncertainty_propagation")
          .as_object("adaptive_escalation");
  static const KeySet kEscKeys = {
      "base_seeds_per_knot",
      "cv_escalation_threshold",
      "target_ci95_rel_half_width_pct",
      "escalated_seeds_min",
      "escalated_seeds_cv25_recommended",
  };
  reject_unknown_keys(esc, kEscKeys, "adaptive_escalation");
  u.base_seeds_per_knot =
      require_field(esc, "base_seeds_per_knot", "adaptive_escalation")
          .as_int("base_seeds_per_knot");
  if (u.base_seeds_per_knot < PatchTableV2::kMinSeedsPerKnotV2) {
    throw ConfigError("PatchTableV2: adaptive_escalation.base_seeds_per_knot must be >= 10");
  }
  u.cv_escalation_threshold =
      require_field(esc, "cv_escalation_threshold", "adaptive_escalation")
          .as_number("cv_escalation_threshold");
  require_approx_const(u.cv_escalation_threshold, 0.21, "cv_escalation_threshold");
  u.target_ci95_rel_half_width_pct =
      require_field(esc, "target_ci95_rel_half_width_pct", "adaptive_escalation")
          .as_number("target_ci95_rel_half_width_pct");
  require_approx_const(u.target_ci95_rel_half_width_pct, 15.0,
                       "target_ci95_rel_half_width_pct");
  u.escalated_seeds_min =
      require_field(esc, "escalated_seeds_min", "adaptive_escalation")
          .as_int("escalated_seeds_min");
  if (u.escalated_seeds_min < 14) {
    throw ConfigError("PatchTableV2: adaptive_escalation.escalated_seeds_min must be >= 14");
  }
  u.escalated_seeds_cv25_recommended =
      require_field(esc, "escalated_seeds_cv25_recommended", "adaptive_escalation")
          .as_int("escalated_seeds_cv25_recommended");
  if (u.escalated_seeds_cv25_recommended < u.escalated_seeds_min) {
    throw ConfigError(
        "PatchTableV2: adaptive_escalation.escalated_seeds_cv25_recommended must be >= escalated_seeds_min");
  }

  u.min_layer3_mc_replicates =
      require_field(obj, "min_layer3_mc_replicates", "uncertainty_propagation")
          .as_int("min_layer3_mc_replicates");
  if (u.min_layer3_mc_replicates < 10) {
    throw ConfigError("PatchTableV2: min_layer3_mc_replicates must be >= 10");
  }
  u.require_per_knot_mean_sd_n =
      require_field(obj, "require_per_knot_mean_sd_n", "uncertainty_propagation")
          .as_bool("require_per_knot_mean_sd_n");
  require_true(u.require_per_knot_mean_sd_n, "require_per_knot_mean_sd_n");
  return u;
}

struct ParsedCalibrationGridV2 {
  std::vector<double> supply_knots;
  std::vector<double> heldout_midpoints;
  std::set<OxygenRegime> oxygen_regimes;
  std::set<GeometryStratum> patch_strata;
};

ParsedCalibrationGridV2 parse_v2_calibration_grid(const JsonObject& root_obj) {
  const JsonObject& obj =
      require_field(root_obj, "calibration_grid", "root").as_object("calibration_grid");
  static const KeySet kAllowedKeys = {
      "supply_mult_knots",
      "heldout_midpoint_knots",
      "oxygen_regimes",
      "patch_strata",
  };
  reject_unknown_keys(obj, kAllowedKeys, "calibration_grid");

  static constexpr std::array<double, 5> kExpectedSupply = {
      0.25, 0.5, 1.0, 2.0, 4.0};
  static constexpr std::array<double, 4> kExpectedMidpoints = {
      0.35, 0.71, 1.41, 2.83};

  ParsedCalibrationGridV2 grid;
  const JsonArray& s_arr =
      require_field(obj, "supply_mult_knots", "calibration_grid")
          .as_array("supply_mult_knots");
  if (s_arr.size() != kExpectedSupply.size()) {
    throw ConfigError("PatchTableV2: calibration_grid.supply_mult_knots must have 5 items");
  }
  for (std::size_t i = 0; i < kExpectedSupply.size(); ++i) {
    const double v = s_arr[i].as_number("supply_mult_knots[]");
    require_approx_const(v, kExpectedSupply[i], "supply_mult_knots[]");
    grid.supply_knots.push_back(v);
  }

  const JsonArray& m_arr =
      require_field(obj, "heldout_midpoint_knots", "calibration_grid")
          .as_array("heldout_midpoint_knots");
  if (m_arr.size() != kExpectedMidpoints.size()) {
    throw ConfigError(
        "PatchTableV2: calibration_grid.heldout_midpoint_knots must have 4 items");
  }
  for (std::size_t i = 0; i < kExpectedMidpoints.size(); ++i) {
    const double v = m_arr[i].as_number("heldout_midpoint_knots[]");
    require_approx_const(v, kExpectedMidpoints[i], "heldout_midpoint_knots[]");
    grid.heldout_midpoints.push_back(v);
  }

  const JsonArray& o2_arr =
      require_field(obj, "oxygen_regimes", "calibration_grid")
          .as_array("oxygen_regimes");
  if (o2_arr.size() < 2) {
    throw ConfigError("PatchTableV2: calibration_grid.oxygen_regimes must have >= 2 items");
  }
  for (const auto& item : o2_arr) {
    const std::string& name = item.as_string("oxygen_regimes[]");
    if (name != "anoxic" && name != "tissue_robin_healthy_dtn" &&
        name != "tissue_robin_antibiotic_dtn" &&
        name != "tissue_robin_inflamed_dtn") {
      throw ConfigError("PatchTableV2: invalid DtN oxygen regime '" + name +
                        "' in calibration_grid");
    }
    const auto regime = oxygen_regime_from_string(name);
    if (!regime.has_value() || !grid.oxygen_regimes.insert(*regime).second) {
      throw ConfigError("PatchTableV2: duplicate or invalid oxygen_regime in calibration_grid");
    }
  }

  const JsonArray& st_arr =
      require_field(obj, "patch_strata", "calibration_grid").as_array("patch_strata");
  if (st_arr.size() != 3) {
    throw ConfigError("PatchTableV2: calibration_grid.patch_strata must contain all 3 strata");
  }
  for (const auto& item : st_arr) {
    const std::string& name = item.as_string("patch_strata[]");
    if (name != "Crypt" && name != "ExposedProximal" && name != "ExposedDistal") {
      throw ConfigError("PatchTableV2: invalid stratum '" + name + "' in calibration_grid");
    }
    const auto st = geometry_stratum_from_string(name);
    if (!st.has_value() || !grid.patch_strata.insert(*st).second) {
      throw ConfigError("PatchTableV2: duplicate stratum in calibration_grid.patch_strata");
    }
  }
  return grid;
}

double log_linear_interp_supply(const std::vector<double>& axis,
                                const std::vector<double>& vals,
                                double target) {
  if (target <= axis.front()) return vals.front();
  if (target >= axis.back()) return vals.back();
  std::size_t hi = 1;
  while (hi < axis.size() && axis[hi] < target) ++hi;
  const std::size_t lo = hi - 1;
  const double w = std::clamp(
      (std::log(target) - std::log(axis[lo])) /
          (std::log(axis[hi]) - std::log(axis[lo])),
      0.0, 1.0);
  return std::lerp(vals[lo], vals[hi], w);
}

// ── Legacy v1 parser helpers (guarded behind allow_legacy_v1_schema) ──────

PatchTableProvenance parse_legacy_v1_provenance(const JsonObject& root_obj) {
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
  prov.format_version = 1;
  prov.contract_id = "LEGACY_V1";
  prov.is_legacy_v1 = true;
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
  prov.has_acid_inhibition_enabled = true;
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

std::vector<double> parse_legacy_v1_axes(const JsonObject& root_obj,
                                         std::set<OxygenRegime>& o2_set,
                                         std::set<GeometryStratum>& geom_set) {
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
  o2_set.clear();
  for (const auto& item : o2_arr) {
    const auto regime = oxygen_regime_from_string(item.as_string("axes.oxygen_regime[]"));
    if (!regime.has_value()) {
      throw ConfigError("PatchTableV2: unknown oxygen_regime in axes");
    }
    o2_set.insert(*regime);
  }
  if (o2_set.size() < 3) {
    throw ConfigError("PatchTableV2: axes.oxygen_regime must contain at least 3 regimes");
  }

  const JsonArray& geom_arr =
      require_field(axes_obj, "geometry_stratum", "axes")
          .as_array("axes.geometry_stratum");
  geom_set.clear();
  for (const auto& item : geom_arr) {
    const auto stratum =
        geometry_stratum_from_string(item.as_string("axes.geometry_stratum[]"));
    if (!stratum.has_value()) {
      throw ConfigError("PatchTableV2: unknown geometry_stratum in axes");
    }
    geom_set.insert(*stratum);
  }
  if (geom_set.size() < 2) {
    throw ConfigError("PatchTableV2: axes.geometry_stratum must contain at least 2 strata");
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

ColicinKernelDefaultsV2 parse_legacy_v1_colicin_defaults(
    const JsonObject& root_obj) {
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
  defaults.t_unit_recalibration_status =
      interfaces_v2::TUnitRecalibrationStatus::PendingPostTrackDRecalibration;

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
  require_positive(defaults.hill_exponent, "hill_exponent");

  const JsonObject& rec_map =
      require_field(col_obj, "receptors", "colicin_kernel_defaults")
          .as_object("colicin_kernel_defaults.receptors");
  static const KeySet kAllowedReceptors = {"BtuB", "FepA", "CirA", "FhuA"};
  reject_unknown_keys(rec_map, kAllowedReceptors, "colicin_kernel_defaults.receptors");

  static constexpr std::array<ReceptorType, 4> kOrder = {
      ReceptorType::BtuB, ReceptorType::FepA, ReceptorType::CirA, ReceptorType::FhuA};
  for (const auto rec : kOrder) {
    const std::string_view name = to_string(rec);
    const JsonObject& rec_obj =
        require_field(rec_map, name, "colicin_kernel_defaults.receptors").as_object(name);
    defaults.receptors[to_underlying(rec)] = parse_receptor_params(rec_obj, name);
  }
  return defaults;
}

PatchTableEntryV2 parse_legacy_v1_entry(const JsonObject& obj) {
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
  require_positive(entry.supply_mult, "supply_mult");

  const auto o2 = oxygen_regime_from_string(
      require_field(obj, "oxygen_regime", "entry").as_string("oxygen_regime"));
  if (!o2.has_value()) {
    throw ConfigError("PatchTableV2: invalid entry oxygen_regime");
  }
  entry.oxygen_regime = *o2;

  const auto geom = geometry_stratum_from_string(
      require_field(obj, "geometry_stratum", "entry").as_string("geometry_stratum"));
  if (!geom.has_value()) {
    throw ConfigError("PatchTableV2: invalid entry geometry_stratum");
  }
  entry.geometry_stratum = *geom;

  entry.patch_area_mm2_ref =
      require_field(obj, "patch_area_mm2_ref", "entry").as_number("patch_area_mm2_ref");
  require_positive(entry.patch_area_mm2_ref, "patch_area_mm2_ref");

  entry.inner_thickness_um =
      require_field(obj, "inner_thickness_um", "entry").as_number("inner_thickness_um");
  require_non_negative(entry.inner_thickness_um, "inner_thickness_um");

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
      require_field(obj, "o2_apical_mmHg_mean", "entry").as_number("o2_apical_mmHg_mean");
  require_non_negative(entry.o2_apical_mmHg_mean, "o2_apical_mmHg_mean");

  entry.o2_top_mmHg_mean =
      require_field(obj, "o2_top_mmHg_mean", "entry").as_number("o2_top_mmHg_mean");
  require_non_negative(entry.o2_top_mmHg_mean, "o2_top_mmHg_mean");

  entry.T_unit_patch_mol_m3 =
      require_field(obj, "T_unit_patch_mol_m3", "entry").as_number("T_unit_patch_mol_m3");
  require_positive(entry.T_unit_patch_mol_m3, "T_unit_patch_mol_m3");

  entry.k_clear_mucus_per_s =
      require_field(obj, "k_clear_mucus_per_s", "entry").as_number("k_clear_mucus_per_s");
  require_positive(entry.k_clear_mucus_per_s, "k_clear_mucus_per_s");

  entry.rho_half_colicin_per_mm2 =
      require_field(obj, "rho_half_colicin_per_mm2", "entry")
          .as_number("rho_half_colicin_per_mm2");
  require_non_negative(entry.rho_half_colicin_per_mm2, "rho_half_colicin_per_mm2");

  if (auto it = obj.find("K_inner_iqr_per_mm2"); it != obj.end()) {
    entry.K_inner_iqr_per_mm2 = parse_iqr_pair(it->second, "K_inner_iqr_per_mm2");
  }
  if (auto it = obj.find("K_outer_iqr_per_mm2"); it != obj.end()) {
    entry.K_outer_iqr_per_mm2 = parse_iqr_pair(it->second, "K_outer_iqr_per_mm2");
  }

  entry.n_seeds_verified =
      require_field(obj, "n_seeds_verified", "entry").as_int("n_seeds_verified");
  if (entry.n_seeds_verified < 3) {
    throw ConfigError("PatchTableV2: entry n_seeds_verified must be >= 3");
  }
  return entry;
}

// ── Synthetic Schema v2 reference table builder (tests only) ──────────────

double synthetic_o2_mult(OxygenRegime o2) noexcept {
  switch (o2) {
    case OxygenRegime::Anoxic:
      return 0.55;
    case OxygenRegime::TissueRobinHealthy:
      return 1.00;
    case OxygenRegime::TissueRobinAntibiotic:
      return 1.25;
    case OxygenRegime::TissueRobinInflamed:
      return 1.45;
    case OxygenRegime::Count:
      break;
  }
  return 1.00;
}

double synthetic_k_micro_per_mm2(GeometryStratum stratum,
                                 OxygenRegime o2,
                                 double sm) noexcept {
  const double geom_scale = (stratum == GeometryStratum::Crypt)
                                ? 0.90
                                : (stratum == GeometryStratum::ExposedProximal ? 1.05 : 1.00);
  return round_to_decimals(
      2.8e4 * geom_scale * std::pow(sm, 1.15) * synthetic_o2_mult(o2), 2);
}

double synthetic_mu_gross_per_s(GeometryStratum stratum,
                                OxygenRegime o2,
                                double sm) noexcept {
  const double geom_scale = (stratum == GeometryStratum::Crypt)
                                ? 0.92
                                : (stratum == GeometryStratum::ExposedProximal ? 1.04 : 1.00);
  const double o2m = synthetic_o2_mult(o2);
  return round_to_decimals(
      1.6e-4 * geom_scale * (sm / (0.6 + sm)) * (0.7 + 0.3 * o2m), 8);
}

void write_knot_stat_json(std::ostringstream& out,
                          double mean,
                          double cv,
                          int n) {
  const double sd = round_to_decimals(mean * cv, 9);
  const double ci95_pct = round_to_decimals(
      100.0 * 1.96 * cv / std::sqrt(static_cast<double>(n)), 4);
  out << R"({"mean": )" << mean
      << R"(, "sd": )" << sd
      << R"(, "n": )" << n
      << R"(, "cv": )" << cv
      << R"(, "ci95_rel_half_width_pct": )" << ci95_pct << "}";
}

// ── Synthetic legacy v1 JSON builder (solely for adapter/rejection tests) ─

void append_legacy_v1_entry(std::ostringstream& out,
                            GeometryStratum geom,
                            OxygenRegime o2,
                            double sm,
                            double t_unit_patch_mol_m3,
                            const ColicinKernelDefaultsV2& defaults,
                            bool& first_entry) {
  const bool is_cecal = (geom == GeometryStratum::Crypt);
  const double inner_um = is_cecal ? 30.0 : 100.0;
  const double outer_um = is_cecal ? 30.0 : 50.0;
  const double retard = is_cecal ? 1.5 : 3.5;
  const double area_mm2 = 0.0036;
  const double o2m = synthetic_o2_mult(o2);
  const double base_k = 2.8e4 * std::pow(sm, 1.15) * o2m;
  const double k_in = round_to_decimals((is_cecal ? 0.45 : 0.032) * base_k, 1);
  const double k_out = round_to_decimals((is_cecal ? 0.55 : 0.968) * base_k, 1);
  const double mu_base = 1.6e-4 * (sm / (0.6 + sm)) * (0.7 + 0.3 * o2m);
  const double k_clear = round_to_decimals(defaults.k_clear_ref_per_s / retard, 7);
  const double rho_half = round_to_decimals(250.0 / area_mm2, 1);
  const char* geom_str = is_cecal ? "cecal_crypt_60um" : "distal_dualzone_150um";
  const char* o2_str = (o2 == OxygenRegime::Anoxic)
                           ? "anoxic"
                           : (o2 == OxygenRegime::TissueRobinInflamed
                                  ? "tissue_robin_inflamed"
                                  : "tissue_robin_healthy");

  if (!first_entry) out << ",\n";
  first_entry = false;
  out << "    {\n";
  out << R"(      "supply_mult": )" << sm << ",\n";
  out << R"(      "oxygen_regime": ")" << o2_str << R"(",)" << "\n";
  out << R"(      "geometry_stratum": ")" << geom_str << R"(",)" << "\n";
  out << R"(      "patch_area_mm2_ref": )" << area_mm2 << ",\n";
  out << R"(      "inner_thickness_um": )" << inner_um << ",\n";
  out << R"(      "outer_thickness_um": )" << outer_um << ",\n";
  out << R"(      "K_inner_per_mm2": )" << k_in << ",\n";
  out << R"(      "K_outer_per_mm2": )" << k_out << ",\n";
  out << R"(      "mu_eff_inner_per_s": )" << round_to_decimals(mu_base, 7) << ",\n";
  out << R"(      "mu_eff_outer_per_s": )" << round_to_decimals(mu_base * 0.92, 7) << ",\n";
  out << R"(      "f_ferment_mean": 0.62,)" << "\n";
  out << R"(      "o2_apical_mmHg_mean": 14.61,)" << "\n";
  out << R"(      "o2_top_mmHg_mean": 0.91,)" << "\n";
  out << R"(      "T_unit_patch_mol_m3": )" << t_unit_patch_mol_m3 << ",\n";
  out << R"(      "k_clear_mucus_per_s": )" << k_clear << ",\n";
  out << R"(      "rho_half_colicin_per_mm2": )" << rho_half << ",\n";
  out << R"(      "K_inner_iqr_per_mm2": [)" << round_to_decimals(0.85 * k_in, 1)
      << ", " << round_to_decimals(1.15 * k_in, 1) << "],\n";
  out << R"(      "K_outer_iqr_per_mm2": [)" << round_to_decimals(0.85 * k_out, 1)
      << ", " << round_to_decimals(1.15 * k_out, 1) << "],\n";
  out << R"(      "n_seeds_verified": 5)" << "\n";
  out << "    }";
}

double heldout_rel_err_pct(double observed_mean, double predicted_mean) {
  if (!std::isfinite(observed_mean) || !std::isfinite(predicted_mean)) {
    throw ConfigError(
        "PatchTableV2: held-out observation and prediction must be finite");
  }
  if (observed_mean > 0.0) {
    return 100.0 * std::abs(predicted_mean - observed_mean) / observed_mean;
  }
  if (std::abs(observed_mean) <= PatchTableV2::kHeldoutZeroAbsTol &&
      std::abs(predicted_mean) <= PatchTableV2::kHeldoutZeroAbsTol) {
    return 0.0;
  }
  const double denom =
      std::max(std::abs(predicted_mean), PatchTableV2::kHeldoutZeroAbsTol);
  return 100.0 * std::abs(predicted_mean - observed_mean) / denom;
}

}  // namespace

// ── Enum string conversions ───────────────────────────────────────────────

std::optional<OxygenRegime> oxygen_regime_from_string(
    std::string_view name) noexcept {
  using enum OxygenRegime;
  if (name == "anoxic" || name == "o2_off") return Anoxic;
  if (name == "tissue_robin_healthy" ||
      name == "tissue_robin_healthy_dtn" ||
      name == "tissue_robin_healthy_150um" ||
      name == "tissue_robin_healthy_legacy_neumann") {
    return TissueRobinHealthy;
  }
  if (name == "tissue_robin_antibiotic" ||
      name == "tissue_robin_antibiotic_dtn") {
    return TissueRobinAntibiotic;
  }
  if (name == "tissue_robin_inflamed" ||
      name == "tissue_robin_inflamed_dtn") {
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
      return "tissue_robin_healthy_dtn";
    case TissueRobinAntibiotic:
      return "tissue_robin_antibiotic_dtn";
    case TissueRobinInflamed:
      return "tissue_robin_inflamed_dtn";
    case Count:
      break;
  }
  return "unknown";
}

std::optional<GeometryStratum> geometry_stratum_from_string(
    std::string_view name) noexcept {
  using enum GeometryStratum;
  if (name == "Crypt" || name == "cecal_crypt_60um") return Crypt;
  if (name == "ExposedProximal") return ExposedProximal;
  if (name == "ExposedDistal" || name == "distal_dualzone_150um") {
    return ExposedDistal;
  }
  return std::nullopt;
}

std::string_view to_string(GeometryStratum stratum) noexcept {
  using enum GeometryStratum;
  switch (stratum) {
    case Crypt:
      return "Crypt";
    case ExposedProximal:
      return "ExposedProximal";
    case ExposedDistal:
      return "ExposedDistal";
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

bool PatchTableV2::has_stratum_regime(GeometryStratum geometry_stratum,
                                      OxygenRegime oxygen_regime) const noexcept {
  if (supply_axis_.empty() || populated_.empty()) return false;
  if (to_underlying(geometry_stratum) >= kNumGeometryStrata ||
      to_underlying(oxygen_regime) >= kNumOxygenRegimes) {
    return false;
  }
  return populated_[flat_index(geometry_stratum, oxygen_regime, 0)];
}

bool PatchTableV2::has_measured_colicin_t_unit(
    GeometryStratum geometry_stratum,
    OxygenRegime oxygen_regime) const noexcept {
  if (entries_.empty() || supply_axis_.empty()) {
    return false;
  }
  if (to_underlying(oxygen_regime) >= kNumOxygenRegimes ||
      to_underlying(geometry_stratum) >= kNumGeometryStrata) {
    return false;
  }
  GeometryStratum effective_stratum = geometry_stratum;
  if (!has_stratum_regime(effective_stratum, oxygen_regime)) {
    if (provenance_.is_legacy_v1 &&
        effective_stratum == GeometryStratum::ExposedProximal &&
        has_stratum_regime(GeometryStratum::ExposedDistal, oxygen_regime)) {
      effective_stratum = GeometryStratum::ExposedDistal;
    } else {
      return false;
    }
  }
  for (std::size_t s = 0; s < supply_axis_.size(); ++s) {
    const std::size_t slot = flat_index(effective_stratum, oxygen_regime, s);
    if (slot < populated_.size() && populated_[slot] &&
        entries_[slot].colicin_t_unit_stat.has_value() &&
        entries_[slot].colicin_t_unit_stat->mean > 0.0) {
      return true;
    }
  }
  return false;
}

void PatchTableV2::verify_loaded_inv_a2() const {
  for (std::size_t o_idx = 0; o_idx < kNumOxygenRegimes; ++o_idx) {
    const auto o2 = static_cast<OxygenRegime>(o_idx);
    for (std::size_t s_idx = 0; s_idx < supply_axis_.size(); ++s_idx) {
      const std::size_t crypt_slot =
          flat_index(GeometryStratum::Crypt, o2, s_idx);
      if (!populated_[crypt_slot]) {
        continue;
      }
      const double crypt_k = entries_[crypt_slot].k_micro_per_mm2_stat.mean;
      for (const auto exposed : {GeometryStratum::ExposedProximal,
                                 GeometryStratum::ExposedDistal}) {
        const std::size_t exposed_slot = flat_index(exposed, o2, s_idx);
        if (!populated_[exposed_slot]) {
          continue;
        }
        if (entries_[exposed_slot].k_micro_per_mm2_stat.mean < crypt_k) {
          throw ConfigError(
              "PatchTableV2: INV-A2 violation (exposed K_micro < Crypt K_micro)");
        }
      }
    }
  }
}

PatchTableV2 PatchTableV2::load_and_verify(
    const std::string& json_path,
    double runtime_yield_carbon,
    bool runtime_acid_inhibition_enabled,
    std::string_view runtime_oxygen_preset_hash,
    bool allow_unverified_legacy,
    bool allow_legacy_v1_schema) {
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
                               allow_unverified_legacy,
                               allow_legacy_v1_schema);
}

PatchTableV2 PatchTableV2::load_from_json_string(
    std::string_view json_content,
    double runtime_yield_carbon,
    bool runtime_acid_inhibition_enabled,
    std::string_view runtime_oxygen_preset_hash,
    bool allow_unverified_legacy,
    bool allow_legacy_v1_schema) {
  StrictJsonParser parser(json_content);
  const JsonValue root = parser.parse_document();
  const JsonObject& root_obj = root.as_object("root");

  const bool looks_legacy_v1 =
      !root_obj.contains("format_version") &&
      !root_obj.contains("contract_id") &&
      root_obj.contains("axes") &&
      root_obj.contains("entries");

  if (looks_legacy_v1) {
    if (!allow_legacy_v1_schema) {
      throw ConfigError(
          "PatchTableV2: legacy v1 schema rejected (requires format_version=4 / "
          "contract_id='INTERFACES_V2' unless allow_legacy_v1_schema=true)");
    }
    static const KeySet kAllowedLegacyRootKeys = {
        "schema_version",
        "provenance",
        "axes",
        "colicin_kernel_defaults",
        "entries",
    };
    reject_unknown_keys(root_obj, kAllowedLegacyRootKeys, "root");

    PatchTableV2 table;
    table.provenance_ = parse_legacy_v1_provenance(root_obj);
    // Legacy tables keep the historical 3-regime pin even when the caller
    // supplies the Schema v2 four-regime runtime hash.
    verify_runtime_provenance(table.provenance_,
                              runtime_yield_carbon,
                              runtime_acid_inhibition_enabled,
                              PatchTableV2::kLegacyV1OxygenPresetHash,
                              allow_unverified_legacy);
    std::set<OxygenRegime> o2_set;
    std::set<GeometryStratum> geom_set;
    table.supply_axis_ = parse_legacy_v1_axes(root_obj, o2_set, geom_set);
    table.colicin_defaults_ = parse_legacy_v1_colicin_defaults(root_obj);
    table.mucus_weights_ = interfaces_v2::kLockedC1MucusWeights;

    const JsonArray& entries_arr =
        require_field(root_obj, "entries", "root").as_array("entries");
    const std::size_t expected_declared =
        geom_set.size() * o2_set.size() * table.supply_axis_.size();
    if (entries_arr.size() < kMinGridEntries ||
        entries_arr.size() != expected_declared) {
      throw ConfigError(format_grid_count_error(expected_declared, entries_arr.size()));
    }

    const std::size_t full_slots =
        kNumGeometryStrata * kNumOxygenRegimes * table.supply_axis_.size();
    table.entries_.resize(full_slots);
    table.populated_.assign(full_slots, false);
    table.populated_count_ = 0;

    for (const auto& entry_val : entries_arr) {
      PatchTableEntryV2 parsed =
          parse_legacy_v1_entry(entry_val.as_object("entries[]"));
      const auto s_idx = find_supply_index(table.supply_axis_, parsed.supply_mult);
      if (!s_idx.has_value()) {
        throw ConfigError("PatchTableV2: entry supply_mult not found in axes.supply_mult");
      }
      const std::size_t idx =
          table.flat_index(parsed.geometry_stratum, parsed.oxygen_regime, *s_idx);
      if (table.populated_[idx]) {
        throw ConfigError("PatchTableV2: duplicate grid point in entries");
      }
      table.populated_[idx] = true;
      table.entries_[idx] = parsed;
      ++table.populated_count_;
    }

    for (const auto g : geom_set) {
      for (const auto o2 : o2_set) {
        for (std::size_t s = 0; s < table.supply_axis_.size(); ++s) {
          if (!table.populated_[table.flat_index(g, o2, s)]) {
            throw ConfigError("PatchTableV2: incomplete legacy v1 surrogate grid");
          }
        }
      }
    }
    return table;
  }

  // ── Schema v2 (format_version=4 / INTERFACES_V2) strict path ─────────────
  static const KeySet kAllowedV2RootKeys = {
      "schema_version",
      "format_version",
      "contract_id",
      "provenance",
      "stage0_oxygen_contract",
      "microcolony_coupling_law",
      "mucus_barrier_contract",
      "acid_inhibition_contract",
      "colicin_and_prophage_binding",
      "uncertainty_propagation",
      "calibration_grid",
      "strata",
      "validation_knots",
      "validation_summary",
      "biosafety_scope_boundaries",
  };
  reject_unknown_keys(root_obj, kAllowedV2RootKeys, "root");

  PatchTableV2 table;
  table.provenance_ = parse_v2_provenance(root_obj);
  parse_v2_stage0_oxygen_contract(root_obj);
  parse_v2_microcolony_coupling_law(root_obj);
  table.mucus_weights_ = parse_v2_mucus_barrier_contract(root_obj);
  parse_v2_acid_inhibition_contract(root_obj, table.provenance_);
  table.colicin_defaults_ = parse_v2_colicin_and_prophage_binding(root_obj);
  table.uncertainty_ = parse_v2_uncertainty_propagation(root_obj);
  table.biosafety_scope_boundaries_ = parse_v2_biosafety_scope_boundaries(root_obj);

  verify_runtime_provenance(table.provenance_,
                            runtime_yield_carbon,
                            runtime_acid_inhibition_enabled,
                            runtime_oxygen_preset_hash,
                            allow_unverified_legacy);

  const ParsedCalibrationGridV2 grid = parse_v2_calibration_grid(root_obj);
  table.supply_axis_ = grid.supply_knots;

  const JsonArray& strata_arr =
      require_field(root_obj, "strata", "root").as_array("strata");
  const std::size_t expected_strata_blocks =
      grid.patch_strata.size() * grid.oxygen_regimes.size();
  if (strata_arr.size() < 6 || strata_arr.size() != expected_strata_blocks) {
    throw ConfigError(
        "PatchTableV2: strata count does not match calibration_grid Cartesian product");
  }

  const std::size_t full_slots =
      kNumGeometryStrata * kNumOxygenRegimes * table.supply_axis_.size();
  table.entries_.resize(full_slots);
  table.populated_.assign(full_slots, false);
  table.populated_count_ = 0;

  std::set<std::pair<GeometryStratum, OxygenRegime>> seen_pairs;
  static const KeySet kAllowedStratumKeys = {
      "stratum", "oxygen_regime", "domain_depth_um", "patch_area_mm2", "knots"};
  static const KeySet kAllowedKnotKeys = {
      "supply_mult",
      "n_seeds",
      "mu_gross_per_s",
      "k_micro_per_mm2",
      "k_micro_cells",
      "shed_rate_per_s",
      "b_peak_cells",
      "colicin_t_unit_mol_m3",
      "colicin_kills_per_sos",
      "max_reaction_clip_ratio",
      "negative_o2_excursions",
  };

  for (const auto& s_val : strata_arr) {
    const JsonObject& s_obj = s_val.as_object("strata[]");
    reject_unknown_keys(s_obj, kAllowedStratumKeys, "strata[]");

    const std::string& st_name =
        require_field(s_obj, "stratum", "strata[]").as_string("stratum");
    if (st_name != "Crypt" && st_name != "ExposedProximal" &&
        st_name != "ExposedDistal") {
      throw ConfigError("PatchTableV2: invalid stratum '" + st_name + "'");
    }
    const GeometryStratum stratum = *geometry_stratum_from_string(st_name);

    const std::string& o2_name =
        require_field(s_obj, "oxygen_regime", "strata[]").as_string("oxygen_regime");
    if (o2_name != "anoxic" && o2_name != "tissue_robin_healthy_dtn" &&
        o2_name != "tissue_robin_antibiotic_dtn" &&
        o2_name != "tissue_robin_inflamed_dtn") {
      throw ConfigError("PatchTableV2: invalid oxygen_regime '" + o2_name + "'");
    }
    const OxygenRegime o2_regime = *oxygen_regime_from_string(o2_name);

    if (!grid.oxygen_regimes.contains(o2_regime) ||
        !grid.patch_strata.contains(stratum)) {
      throw ConfigError(
          "PatchTableV2: stratum/oxygen_regime pair not declared in calibration_grid");
    }
    if (!seen_pairs.emplace(stratum, o2_regime).second) {
      throw ConfigError("PatchTableV2: duplicate (stratum, oxygen_regime) in strata");
    }

    const double domain_depth_um =
        require_field(s_obj, "domain_depth_um", "strata[]").as_number("domain_depth_um");
    require_positive(domain_depth_um, "domain_depth_um");
    const double patch_area_mm2 =
        require_field(s_obj, "patch_area_mm2", "strata[]").as_number("patch_area_mm2");
    require_positive(patch_area_mm2, "patch_area_mm2");

    const JsonArray& knots_arr =
        require_field(s_obj, "knots", "strata[]").as_array("knots");
    if (knots_arr.size() != table.supply_axis_.size()) {
      throw ConfigError("PatchTableV2: each stratum must contain exactly 5 supply knots");
    }

    const bool is_crypt_shallow =
        (stratum == GeometryStratum::Crypt && domain_depth_um <= 80.0);
    const double inner_um =
        is_crypt_shallow ? (0.5 * domain_depth_um) : ((2.0 / 3.0) * domain_depth_um);
    const double outer_um = domain_depth_um - inner_um;
    const double retard = (stratum == GeometryStratum::Crypt)
                              ? table.colicin_defaults_.mucus_retardation_cecum
                              : table.colicin_defaults_.mucus_retardation_descending;
    const double k_clear = table.colicin_defaults_.k_clear_ref_per_s / retard;
    // INV-A2 strictly enforced: outer capacity fraction >= inner capacity fraction.
    const double inner_cap_frac = (stratum == GeometryStratum::Crypt) ? 0.45 : 0.032;
    const double outer_cap_frac = 1.0 - inner_cap_frac;

    for (const auto& k_val : knots_arr) {
      const JsonObject& k_obj = k_val.as_object("knots[]");
      reject_unknown_keys(k_obj, kAllowedKnotKeys, "knots[]");

      const double sm =
          require_field(k_obj, "supply_mult", "knots[]").as_number("supply_mult");
      const auto s_idx = find_supply_index(table.supply_axis_, sm);
      if (!s_idx.has_value()) {
        throw ConfigError("PatchTableV2: knot supply_mult not in calibration_grid");
      }
      const std::size_t slot = table.flat_index(stratum, o2_regime, *s_idx);
      if (table.populated_[slot]) {
        throw ConfigError("PatchTableV2: duplicate supply_mult knot within stratum");
      }

      const int n_seeds =
          require_field(k_obj, "n_seeds", "knots[]").as_int("n_seeds");
      if (n_seeds < PatchTableV2::kMinSeedsPerKnotV2) {
        throw ConfigError("PatchTableV2: knot n_seeds must be >= 10");
      }

      if (auto it = k_obj.find("max_reaction_clip_ratio"); it != k_obj.end()) {
        const double clip = it->second.as_number("max_reaction_clip_ratio");
        require_non_negative(clip, "max_reaction_clip_ratio");
        if (clip > PatchTableV2::kMaxClipToFluxRatio) {
          throw ConfigError("PatchTableV2: knot max_reaction_clip_ratio exceeds 1e-4");
        }
      }
      if (auto it = k_obj.find("negative_o2_excursions"); it != k_obj.end()) {
        const int neg_o2 = it->second.as_int("negative_o2_excursions");
        if (neg_o2 < 0) {
          throw ConfigError(
              "PatchTableV2: knot negative_o2_excursions must be nonnegative");
        }
      }

      PatchTableEntryV2 entry;
      entry.supply_mult = sm;
      entry.oxygen_regime = o2_regime;
      entry.geometry_stratum = stratum;
      entry.patch_area_mm2_ref = patch_area_mm2;
      entry.inner_thickness_um = inner_um;
      entry.outer_thickness_um = outer_um;
      entry.mu_gross_stat = parse_knot_stat(
          require_field(k_obj, "mu_gross_per_s", "knots[]").as_object("mu_gross_per_s"),
          "knots[].mu_gross_per_s");
      entry.k_micro_per_mm2_stat = parse_knot_stat(
          require_field(k_obj, "k_micro_per_mm2", "knots[]").as_object("k_micro_per_mm2"),
          "knots[].k_micro_per_mm2");
      entry.k_micro_cells_stat = parse_knot_stat(
          require_field(k_obj, "k_micro_cells", "knots[]").as_object("k_micro_cells"),
          "knots[].k_micro_cells");
      entry.shed_rate_per_s_stat = parse_knot_stat(
          require_field(k_obj, "shed_rate_per_s", "knots[]").as_object("shed_rate_per_s"),
          "knots[].shed_rate_per_s");
      entry.b_peak_cells_stat = parse_knot_stat(
          require_field(k_obj, "b_peak_cells", "knots[]").as_object("b_peak_cells"),
          "knots[].b_peak_cells");

      if (auto it = k_obj.find("colicin_t_unit_mol_m3"); it != k_obj.end()) {
        entry.colicin_t_unit_stat = parse_knot_stat(
            it->second.as_object("colicin_t_unit_mol_m3"),
            "knots[].colicin_t_unit_mol_m3");
      }
      if (auto it = k_obj.find("colicin_kills_per_sos"); it != k_obj.end()) {
        entry.colicin_kills_per_sos_stat = parse_knot_stat(
            it->second.as_object("colicin_kills_per_sos"),
            "knots[].colicin_kills_per_sos");
      }

      entry.K_inner_per_mm2 = inner_cap_frac * entry.k_micro_per_mm2_stat.mean;
      entry.K_outer_per_mm2 = outer_cap_frac * entry.k_micro_per_mm2_stat.mean;
      if (entry.K_outer_per_mm2 < entry.K_inner_per_mm2) {
        throw ConfigError("PatchTableV2: INV-A2 violation (K_outer < K_inner)");
      }
      entry.mu_eff_inner_per_s = entry.mu_gross_stat.mean;
      entry.mu_eff_outer_per_s = entry.mu_gross_stat.mean * 0.92;
      entry.T_unit_patch_mol_m3 =
          entry.colicin_t_unit_stat.has_value()
              ? entry.colicin_t_unit_stat->mean
              : table.colicin_defaults_.T_unit_patch_mol_m3;
      entry.k_clear_mucus_per_s = k_clear;
      entry.rho_half_colicin_per_mm2 =
          table.colicin_defaults_.rho_half_colicin_per_mm2;
      const double half_iqr = 0.67448975 * entry.k_micro_per_mm2_stat.sd;
      entry.K_inner_iqr_per_mm2 = {
          std::max(0.0, entry.K_inner_per_mm2 - inner_cap_frac * half_iqr),
          entry.K_inner_per_mm2 + inner_cap_frac * half_iqr};
      entry.K_outer_iqr_per_mm2 = {
          std::max(0.0, entry.K_outer_per_mm2 - outer_cap_frac * half_iqr),
          entry.K_outer_per_mm2 + outer_cap_frac * half_iqr};
      entry.n_seeds_verified = n_seeds;

      table.populated_[slot] = true;
      table.entries_[slot] = entry;
      ++table.populated_count_;
    }
  }

  for (const auto st : grid.patch_strata) {
    for (const auto o2 : grid.oxygen_regimes) {
      if (!seen_pairs.contains({st, o2})) {
        throw ConfigError(
            "PatchTableV2: missing declared (stratum, oxygen_regime) block in strata");
      }
    }
  }

  // Monotonically clamp unmeasured boundary supply knots within any
  // (stratum, oxygen_regime) that has measured colicin_t_unit_mol_m3 knots,
  // eliminating discontinuous jumps back to the scalar fallback (ADV-051).
  table.clamp_unmeasured_colicin_t_unit_knots();

  // ── Parse & independently verify held-out midpoint validation_knots ──────
  const JsonArray& val_arr =
      require_field(root_obj, "validation_knots", "root").as_array("validation_knots");
  if (val_arr.size() < 4) {
    throw ConfigError("PatchTableV2: validation_knots must contain at least 4 held-out midpoints");
  }
  static const KeySet kAllowedValKnotKeys = {
      "stratum",
      "oxygen_regime",
      "supply_mult",
      "n_seeds",
      "observed_k_micro_per_mm2",
      "interpolated_k_micro_per_mm2",
      "k_rel_err_pct",
      "observed_mu_gross_per_s",
      "interpolated_mu_gross_per_s",
      "mu_rel_err_pct",
      "pass_interpolation_gate",
  };
  std::set<std::size_t> covered_midpoints;
  for (const auto& vk_val : val_arr) {
    const JsonObject& vk_obj = vk_val.as_object("validation_knots[]");
    reject_unknown_keys(vk_obj, kAllowedValKnotKeys, "validation_knots[]");

    ValidationKnotV2 vk;
    const std::string& st_name =
        require_field(vk_obj, "stratum", "validation_knots[]").as_string("stratum");
    const auto st = geometry_stratum_from_string(st_name);
    if (!st.has_value() ||
        (st_name != "Crypt" && st_name != "ExposedProximal" &&
         st_name != "ExposedDistal")) {
      throw ConfigError("PatchTableV2: invalid stratum in validation_knots");
    }
    vk.stratum = *st;

    const std::string& o2_name =
        require_field(vk_obj, "oxygen_regime", "validation_knots[]")
            .as_string("oxygen_regime");
    const auto o2 = oxygen_regime_from_string(o2_name);
    if (!o2.has_value() || !table.has_stratum_regime(*st, *o2)) {
      throw ConfigError(
          "PatchTableV2: validation_knot references unpopulated (stratum, oxygen_regime)");
    }
    vk.oxygen_regime = *o2;

    vk.supply_mult =
        require_field(vk_obj, "supply_mult", "validation_knots[]")
            .as_number("supply_mult");
    const auto mid_idx = find_supply_index(grid.heldout_midpoints, vk.supply_mult);
    if (!mid_idx.has_value()) {
      throw ConfigError(
          "PatchTableV2: validation_knot supply_mult not in heldout_midpoint_knots");
    }
    covered_midpoints.insert(*mid_idx);

    vk.n_seeds =
        require_field(vk_obj, "n_seeds", "validation_knots[]").as_int("n_seeds");
    if (vk.n_seeds < PatchTableV2::kMinSeedsPerKnotV2) {
      throw ConfigError("PatchTableV2: validation_knot n_seeds must be >= 10");
    }

    vk.observed_k_micro_per_mm2 = parse_knot_stat(
        require_field(vk_obj, "observed_k_micro_per_mm2", "validation_knots[]")
            .as_object("observed_k_micro_per_mm2"),
        "validation_knots[].observed_k_micro_per_mm2");
    vk.interpolated_k_micro_per_mm2 =
        require_field(vk_obj, "interpolated_k_micro_per_mm2", "validation_knots[]")
            .as_number("interpolated_k_micro_per_mm2");
    require_non_negative(vk.interpolated_k_micro_per_mm2,
                         "interpolated_k_micro_per_mm2");
    vk.k_rel_err_pct =
        require_field(vk_obj, "k_rel_err_pct", "validation_knots[]")
            .as_number("k_rel_err_pct");
    require_non_negative(vk.k_rel_err_pct, "k_rel_err_pct");
    if (vk.k_rel_err_pct > PatchTableV2::kMaxHeldoutRelErrPct) {
      throw ConfigError("PatchTableV2: validation_knot k_rel_err_pct exceeds 15.0%");
    }

    vk.observed_mu_gross_per_s = parse_knot_stat(
        require_field(vk_obj, "observed_mu_gross_per_s", "validation_knots[]")
            .as_object("observed_mu_gross_per_s"),
        "validation_knots[].observed_mu_gross_per_s");
    vk.interpolated_mu_gross_per_s =
        require_field(vk_obj, "interpolated_mu_gross_per_s", "validation_knots[]")
            .as_number("interpolated_mu_gross_per_s");
    require_non_negative(vk.interpolated_mu_gross_per_s,
                         "interpolated_mu_gross_per_s");
    vk.mu_rel_err_pct =
        require_field(vk_obj, "mu_rel_err_pct", "validation_knots[]")
            .as_number("mu_rel_err_pct");
    require_non_negative(vk.mu_rel_err_pct, "mu_rel_err_pct");
    if (vk.mu_rel_err_pct > PatchTableV2::kMaxHeldoutRelErrPct) {
      throw ConfigError("PatchTableV2: validation_knot mu_rel_err_pct exceeds 15.0%");
    }

    vk.pass_interpolation_gate =
        require_field(vk_obj, "pass_interpolation_gate", "validation_knots[]")
            .as_bool("pass_interpolation_gate");
    require_true(vk.pass_interpolation_gate,
                 "validation_knots[].pass_interpolation_gate");

    // Independent fail-closed recomputation of log-linear interpolation error
    // against loaded knots so falsified validation_knots cannot pass.
    const PatchTableEntryV2 interp_entry =
        table.lookup(vk.supply_mult, vk.oxygen_regime, vk.stratum);
    const double recomputed_k = interp_entry.k_micro_per_mm2_stat.mean;
    const double recomputed_mu = interp_entry.mu_gross_stat.mean;
    const double err_k =
        heldout_rel_err_pct(vk.observed_k_micro_per_mm2.mean, recomputed_k);
    if (err_k > PatchTableV2::kMaxHeldoutRelErrPct) {
      throw ConfigError(
          "PatchTableV2: recomputed held-out K_micro interpolation error exceeds 15.0%");
    }
    const double err_mu =
        heldout_rel_err_pct(vk.observed_mu_gross_per_s.mean, recomputed_mu);
    if (err_mu > PatchTableV2::kMaxHeldoutRelErrPct) {
      throw ConfigError(
          "PatchTableV2: recomputed held-out mu_gross interpolation error exceeds 15.0%");
    }
    table.validation_knots_.push_back(vk);
  }
  if (covered_midpoints.size() != grid.heldout_midpoints.size()) {
    throw ConfigError(
        "PatchTableV2: validation_knots must cover all 4 held-out midpoints "
        "{0.35, 0.71, 1.41, 2.83}");
  }

  // ── Validate validation_summary ──────────────────────────────────────────
  const JsonObject& vs_obj =
      require_field(root_obj, "validation_summary", "root")
          .as_object("validation_summary");
  static const KeySet kAllowedVsKeys = {
      "heldout_supply_knots_verified",
      "max_interpolation_rel_err_pct",
      "interpolation_gate_threshold_pct",
      "all_knots_n_ge_10",
      "inv_a2_outer_ge_inner_pass",
      "validation_passed",
  };
  reject_unknown_keys(vs_obj, kAllowedVsKeys, "validation_summary");
  const JsonArray& vs_mids =
      require_field(vs_obj, "heldout_supply_knots_verified", "validation_summary")
          .as_array("heldout_supply_knots_verified");
  if (vs_mids.size() != grid.heldout_midpoints.size()) {
    throw ConfigError("PatchTableV2: heldout_supply_knots_verified length mismatch");
  }
  for (std::size_t i = 0; i < grid.heldout_midpoints.size(); ++i) {
    require_approx_const(vs_mids[i].as_number("heldout_supply_knots_verified[]"),
                         grid.heldout_midpoints[i],
                         "heldout_supply_knots_verified[]");
  }
  const double max_err =
      require_field(vs_obj, "max_interpolation_rel_err_pct", "validation_summary")
          .as_number("max_interpolation_rel_err_pct");
  require_non_negative(max_err, "max_interpolation_rel_err_pct");
  if (max_err > PatchTableV2::kMaxHeldoutRelErrPct) {
    throw ConfigError("PatchTableV2: validation_summary max_interpolation_rel_err_pct > 15%");
  }
  require_approx_const(
      require_field(vs_obj, "interpolation_gate_threshold_pct", "validation_summary")
          .as_number("interpolation_gate_threshold_pct"),
      15.0, "interpolation_gate_threshold_pct");
  require_true(
      require_field(vs_obj, "all_knots_n_ge_10", "validation_summary")
          .as_bool("all_knots_n_ge_10"),
      "validation_summary.all_knots_n_ge_10");
  require_true(
      require_field(vs_obj, "inv_a2_outer_ge_inner_pass", "validation_summary")
          .as_bool("inv_a2_outer_ge_inner_pass"),
      "validation_summary.inv_a2_outer_ge_inner_pass");
  require_true(
      require_field(vs_obj, "validation_passed", "validation_summary")
          .as_bool("validation_passed"),
      "validation_summary.validation_passed");

  table.verify_loaded_inv_a2();
  return table;
}

std::string PatchTableV2::make_reference_json_for_tests(
    double t_unit_patch_mol_m3) {
  if (!std::isfinite(t_unit_patch_mol_m3) || t_unit_patch_mol_m3 <= 0.0) {
    throw ConfigError(
        "PatchTableV2::make_reference_json_for_tests requires finite positive t_unit_patch_mol_m3");
  }

  static constexpr std::array<double, 5> kSupply = {0.25, 0.5, 1.0, 2.0, 4.0};
  static constexpr std::array<double, 4> kMidpoints = {0.35, 0.71, 1.41, 2.83};
  static constexpr std::array<GeometryStratum, 3> kStrata = {
      GeometryStratum::Crypt,
      GeometryStratum::ExposedProximal,
      GeometryStratum::ExposedDistal,
  };
  static constexpr std::array<OxygenRegime, 4> kRegimes = {
      OxygenRegime::Anoxic,
      OxygenRegime::TissueRobinHealthy,
      OxygenRegime::TissueRobinAntibiotic,
      OxygenRegime::TissueRobinInflamed,
  };
  const double area_mm2 = 0.0036;
  const double rho_half = round_to_decimals(250.0 / area_mm2, 1);

  std::ostringstream out;
  out << std::setprecision(12);
  out << "{\n";
  out << R"(  "schema_version": "2.0.0",)" << "\n";
  out << R"(  "format_version": 4,)" << "\n";
  out << R"(  "contract_id": "INTERFACES_V2",)" << "\n";
  out << R"(  "provenance": {)" << "\n";
  out << R"(    "gutibm_git_sha": "2abbf8d3",)" << "\n";
  out << R"(    "generated_utc": "2026-12-20T00:00:00Z",)" << "\n";
  out << R"(    "binary_platform": "linux_x86_64_cpu",)" << "\n";
  out << R"(    "ecr_archival_tag": "campaign-stage1-prb1-2abbf8d3-20261220",)" << "\n";
  out << R"(    "oxygen_preset_name": "tissue_robin_healthy_dtn",)" << "\n";
  out << R"(    "oxygen_preset_hash": ")" << kReferenceOxygenPresetHash << R"(",)" << "\n";
  out << R"(    "bio_dt_s": 60.0,)" << "\n";
  out << R"(    "calibration_horizon_h": 96.0,)" << "\n";
  out << R"(    "evaluation_horizon_h": 92.0,)" << "\n";
  out << R"(    "terminal_window_start_h": 86.0,)" << "\n";
  out << R"(    "mucosal_adhesion_site_density_per_m3": 1.7e13,)" << "\n";
  out << R"(    "space_limited_growth_arrest_areal_fraction": 0.045,)" << "\n";
  out << R"(    "motility_swim_speed_m_per_s": 0.776e-6,)" << "\n";
  out << R"(    "motility_surface_sensing_enabled": false,)" << "\n";
  out << R"(    "seeds_per_point": 10,)" << "\n";
  out << R"(    "max_negative_o2_excursions": 0,)" << "\n";
  out << R"(    "o2_closure_semantics": ")" << kAmendedO2ClosureSemantics << R"(",)" << "\n";
  out << R"(    "max_terminal_o2_negative_cells": 0,)" << "\n";
  out << R"(    "max_delivery_infeasible_steps": 0,)" << "\n";
  out << R"(    "strict_zero_reaction_clip_violations": 0,)" << "\n";
  out << R"(    "max_all_species_clip_to_flux_ratio": 1.0e-6,)" << "\n";
  out << R"(    "wave_f0_signed_pass": true,)" << "\n";
  out << R"(    "acid_inhibition_enabled": false)" << "\n";
  out << "  },\n";

  out << R"(  "stage0_oxygen_contract": {)" << "\n";
  out << R"(    "stage0_lock_status": "LOCKED_WITH_SUBAGENT_6A_PR_S0_2",)" << "\n";
  out << R"(    "d_o2_ref_m2_s": 2.1e-9,)" << "\n";
  out << R"(    "c_tissue_mol_m3": 0.055,)" << "\n";
  out << R"(    "po2_tissue_mmhg": 42.0,)" << "\n";
  out << R"(    "henry_mmhg_per_mol_m3": 763.636364,)" << "\n";
  out << R"(    "robin_face_extrapolated_default": true,)" << "\n";
  out << R"(    "presets": {)" << "\n";
  out << R"(      "anoxic": {"luminal_robin_enabled": false, "k_transfer_m_s": 0.0, "vbf_sink_per_s": 0.0, "k_out_m_s": 0.0, "luminal_boundary_conc_mol_m3": 0.0, "lambda_um": 0.0, "bi_lambda": 0.0, "po2_z0_mmhg": 0.0, "po2_z150_mmhg": 0.0, "outer_100_150_mean_mmhg": 0.0, "outer_ratio_vs_healthy": 0.0},)" << "\n";
  out << R"(      "tissue_robin_healthy_dtn": {"luminal_robin_enabled": true, "k_transfer_m_s": 6.0e-6, "vbf_sink_per_s": 0.40, "k_out_m_s": 2.898275349237888e-5, "luminal_boundary_conc_mol_m3": 0.0, "lambda_um": 72.4569, "bi_lambda": 0.2070, "po2_z0_mmhg": 7.007, "po2_z150_mmhg": 0.909, "outer_100_150_mean_mmhg": 1.309, "outer_ratio_vs_healthy": 1.0},)" << "\n";
  out << R"(      "tissue_robin_antibiotic_dtn": {"luminal_robin_enabled": true, "k_transfer_m_s": 6.0e-6, "vbf_sink_per_s": 0.04, "k_out_m_s": 9.165151389911680e-6, "luminal_boundary_conc_mol_m3": 0.0, "lambda_um": 229.1288, "bi_lambda": 0.6547, "po2_z0_mmhg": 16.578, "po2_z150_mmhg": 8.635, "outer_100_150_mean_mmhg": 9.647, "outer_ratio_vs_healthy": 7.37},)" << "\n";
  out << R"(      "tissue_robin_inflamed_dtn": {"luminal_robin_enabled": true, "k_transfer_m_s": 3.6e-6, "vbf_sink_per_s": 2.0e-4, "k_out_m_s": 6.480740698407860e-7, "luminal_boundary_conc_mol_m3": 0.0, "lambda_um": 3240.3703, "bi_lambda": 5.5549, "po2_z0_mmhg": 35.593, "po2_z150_mmhg": 33.983, "outer_100_150_mean_mmhg": 34.248, "outer_ratio_vs_healthy": 26.16})" << "\n";
  out << "    }\n";
  out << "  },\n";

  out << R"(  "microcolony_coupling_law": {)" << "\n";
  out << R"(    "mode": "sparse_microcolony_occupancy",)" << "\n";
  out << R"(    "forbid_uniform_k_dilution_for_colicins": true,)" << "\n";
  out << R"(    "f_ecoli_default_human": 0.003,)" << "\n";
  out << R"(    "f_ecoli_bounds": {"min": 0.001, "max": 1.0},)" << "\n";
  out << R"(    "k_macro_formula": "K_macro = f_ecoli * K_micro",)" << "\n";
  out << R"(    "k_micro_areal_normalization": {"units": "cells_per_mm2", "k_micro_cells_formula": "K_micro_cells = K_micro_per_mm2 * A_patch_mm2", "reference_patch_area_mm2": 0.09},)" << "\n";
  out << R"(    "inv_a2_outer_ge_inner_enforced": true,)" << "\n";
  out << R"JSON(    "exit_scaling_law": {"scale_pool_exit_by_area_fraction": true, "regime_large_host_formula": "if A_sim <= f_ecoli * A_region: S_exit = f_ecoli / area_frac, n_active = n_patches", "regime_small_host_formula": "if f_ecoli * A_region < A_sim: S_exit = 1.0, n_active = max(1, round(f_ecoli * A_region / A_patch))", "arbitrary_cap_prohibited": true},)JSON" << "\n";
  out << R"(    "regional_monod_carbon_coupling": {"c_mucin_baseline_mol_m3": 0.002, "km_carbon_mol_m3": 0.005, "c_ref_mol_m3": 0.010})" << "\n";
  out << "  },\n";

  out << R"(  "mucus_barrier_contract": {)" << "\n";
  out << R"(    "legacy_mucus_accessibility_deprecated": true,)" << "\n";
  out << R"(    "c1_smooth_guaranteed": true,)" << "\n";
  out << R"(    "weights": {"w_disrupt": 0.80, "w_entrainment": 0.85, "w_wash": 0.75, "w_pool_exit": 0.85, "c_reattach_amp": 8.0, "c_establish_amp": 2.0},)" << "\n";
  out << R"(    "human_mri_v2_defaults": {"cecum": {"inner_penetration": 0.90, "outer_retention": 0.50}, "transverse": {"inner_penetration": 0.40, "outer_retention": 0.50}, "descending": {"inner_penetration": 0.05, "outer_retention": 0.50}})" << "\n";
  out << "  },\n";

  out << R"(  "acid_inhibition_contract": {)" << "\n";
  out << R"(    "symmetric_layers_1_to_3": true,)" << "\n";
  out << R"(    "legacy_lumen_only_bug_prohibited": true,)" << "\n";
  out << R"(    "scfa_background_mM": {"cecum": 125.0, "transverse": 100.0, "descending": 80.0},)" << "\n";
  out << R"(    "acetate_pka": 4.76,)" << "\n";
  out << R"(    "acid_inhibition_ki_mM": 2.0,)" << "\n";
  out << R"(    "acid_inhibition_max": 0.8,)" << "\n";
  out << R"(    "mucosal_ph_policy": {"default_mode": "juxtamucosal_hco3_buffered", "juxtamucosal_buffered_ph": 7.05, "bulk_luminal_ph": {"cecum": 6.25, "transverse": 6.60, "descending": 6.80}, "pro04_sensitivity_documented": true})" << "\n";
  out << "  },\n";

  out << R"(  "colicin_and_prophage_binding": {)" << "\n";
  out << R"(    "receptor_source_of_truth": "cpp_head_fix_receptor_0438578_read_only",)" << "\n";
  out << R"(    "plasmid_cost_default": 0.006,)" << "\n";
  out << R"(    "resistance_cost_default": 0.003,)" << "\n";
  out << R"(    "per_benchmark_cost_override_prohibited": true,)" << "\n";
  out << R"(    "btub_kd_cole_mol_m3": 5.0e-7,)" << "\n";
  out << R"(    "btub_kd_b12_mol_m3": 1.0e-6,)" << "\n";
  out << R"(    "fepa_kd_colb_mol_m3": 2.0e-6,)" << "\n";
  out << R"(    "fepa_kd_feent_mol_m3": 1.0e-6,)" << "\n";
  out << R"(    "cira_kd_colia_mol_m3": 3.0e-6,)" << "\n";
  out << R"(    "cira_kd_lin_feent_mol_m3": 7.3e-3,)" << "\n";
  out << R"(    "cira_linearized_fraction": 0.30,)" << "\n";
  out << R"(    "t_unit_patch_mol_m3": )" << t_unit_patch_mol_m3 << ",\n";
  out << R"(    "t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION",)" << "\n";
  out << R"(    "prophage_inducible_hazard_decoupled_from_sos": true,)" << "\n";
  out << R"(    "prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION",)" << "\n";
  out << R"(    "mucus_retardation_by_region": {"cecum": 1.5, "transverse": 3.5, "descending": 3.5, "area_weighted_mean": 2.92},)" << "\n";
  out << R"(    "rho_half_colicin_per_mm2": )" << rho_half << ",\n";
  out << R"(    "hill_exponent": 2.0)" << "\n";
  out << "  },\n";

  out << R"(  "uncertainty_propagation": {)" << "\n";
  out << R"(    "mode": "layer3_monte_carlo_knot_sampling",)" << "\n";
  out << R"(    "sampling_distribution": "lognormal_moment_matched",)" << "\n";
  out << R"(    "adaptive_escalation": {"base_seeds_per_knot": 10, "cv_escalation_threshold": 0.21, "target_ci95_rel_half_width_pct": 15.0, "escalated_seeds_min": 14, "escalated_seeds_cv25_recommended": 15},)" << "\n";
  out << R"(    "min_layer3_mc_replicates": 50,)" << "\n";
  out << R"(    "require_per_knot_mean_sd_n": true)" << "\n";
  out << "  },\n";

  out << R"(  "calibration_grid": {)" << "\n";
  out << R"(    "supply_mult_knots": [0.25, 0.5, 1.0, 2.0, 4.0],)" << "\n";
  out << R"(    "heldout_midpoint_knots": [0.35, 0.71, 1.41, 2.83],)" << "\n";
  out << R"(    "oxygen_regimes": ["anoxic", "tissue_robin_healthy_dtn", "tissue_robin_antibiotic_dtn", "tissue_robin_inflamed_dtn"],)" << "\n";
  out << R"(    "patch_strata": ["Crypt", "ExposedProximal", "ExposedDistal"])" << "\n";
  out << "  },\n";

  out << R"(  "strata": [)" << "\n";
  bool first_stratum = true;
  for (const auto o2 : kRegimes) {
    for (const auto st : kStrata) {
      if (!first_stratum) out << ",\n";
      first_stratum = false;
      const double depth_um = (st == GeometryStratum::Crypt) ? 60.0 : 150.0;
      out << "    {\n";
      out << R"(      "stratum": ")" << to_string(st) << R"(",)" << "\n";
      out << R"(      "oxygen_regime": ")" << to_string(o2) << R"(",)" << "\n";
      out << R"(      "domain_depth_um": )" << depth_um << ",\n";
      out << R"(      "patch_area_mm2": )" << area_mm2 << ",\n";
      out << R"(      "knots": [)" << "\n";
      for (std::size_t si = 0; si < kSupply.size(); ++si) {
        const double sm = kSupply[si];
        const double k_mm2 = synthetic_k_micro_per_mm2(st, o2, sm);
        const double k_cells = round_to_decimals(k_mm2 * area_mm2, 4);
        const double mu = synthetic_mu_gross_per_s(st, o2, sm);
        const double shed = round_to_decimals(2.5e-5 * sm, 8);
        const double b_peak = round_to_decimals(k_cells * 1.05, 4);
        out << "        {\n";
        out << R"(          "supply_mult": )" << sm << ",\n";
        out << R"(          "n_seeds": 10,)" << "\n";
        out << R"(          "mu_gross_per_s": )";
        write_knot_stat_json(out, mu, 0.08, 10);
        out << ",\n";
        out << R"(          "k_micro_per_mm2": )";
        write_knot_stat_json(out, k_mm2, 0.10, 10);
        out << ",\n";
        out << R"(          "k_micro_cells": )";
        write_knot_stat_json(out, k_cells, 0.10, 10);
        out << ",\n";
        out << R"(          "shed_rate_per_s": )";
        write_knot_stat_json(out, shed, 0.10, 10);
        out << ",\n";
        out << R"(          "b_peak_cells": )";
        write_knot_stat_json(out, b_peak, 0.10, 10);
        out << ",\n";
        out << R"(          "max_reaction_clip_ratio": 1.0e-6,)" << "\n";
        out << R"(          "negative_o2_excursions": 0)" << "\n";
        out << "        }" << (si + 1 < kSupply.size() ? ",\n" : "\n");
      }
      out << "      ]\n";
      out << "    }";
    }
  }
  out << "\n  ],\n";

  // Held-out midpoint validation knots computed directly from the same curve.
  const std::vector<double> axis_vec(kSupply.begin(), kSupply.end());
  std::vector<double> k_ref_vals;
  std::vector<double> mu_ref_vals;
  for (const double sm : kSupply) {
    k_ref_vals.push_back(synthetic_k_micro_per_mm2(
        GeometryStratum::ExposedProximal, OxygenRegime::TissueRobinHealthy, sm));
    mu_ref_vals.push_back(synthetic_mu_gross_per_s(
        GeometryStratum::ExposedProximal, OxygenRegime::TissueRobinHealthy, sm));
  }

  double max_err_pct = 0.0;
  out << R"(  "validation_knots": [)" << "\n";
  for (std::size_t mi = 0; mi < kMidpoints.size(); ++mi) {
    const double m = kMidpoints[mi];
    const double obs_k = synthetic_k_micro_per_mm2(
        GeometryStratum::ExposedProximal, OxygenRegime::TissueRobinHealthy, m);
    const double interp_k =
        round_to_decimals(log_linear_interp_supply(axis_vec, k_ref_vals, m), 4);
    const double k_err = round_to_decimals(
        100.0 * std::abs(interp_k - obs_k) / obs_k, 4);
    const double obs_mu = synthetic_mu_gross_per_s(
        GeometryStratum::ExposedProximal, OxygenRegime::TissueRobinHealthy, m);
    const double interp_mu =
        round_to_decimals(log_linear_interp_supply(axis_vec, mu_ref_vals, m), 8);
    const double mu_err = round_to_decimals(
        100.0 * std::abs(interp_mu - obs_mu) / obs_mu, 4);
    max_err_pct = std::max({max_err_pct, k_err, mu_err});

    out << "    {\n";
    out << R"(      "stratum": "ExposedProximal",)" << "\n";
    out << R"(      "oxygen_regime": "tissue_robin_healthy_dtn",)" << "\n";
    out << R"(      "supply_mult": )" << m << ",\n";
    out << R"(      "n_seeds": 10,)" << "\n";
    out << R"(      "observed_k_micro_per_mm2": )";
    write_knot_stat_json(out, obs_k, 0.08, 10);
    out << ",\n";
    out << R"(      "interpolated_k_micro_per_mm2": )" << interp_k << ",\n";
    out << R"(      "k_rel_err_pct": )" << k_err << ",\n";
    out << R"(      "observed_mu_gross_per_s": )";
    write_knot_stat_json(out, obs_mu, 0.08, 10);
    out << ",\n";
    out << R"(      "interpolated_mu_gross_per_s": )" << interp_mu << ",\n";
    out << R"(      "mu_rel_err_pct": )" << mu_err << ",\n";
    out << R"(      "pass_interpolation_gate": true)" << "\n";
    out << "    }" << (mi + 1 < kMidpoints.size() ? ",\n" : "\n");
  }
  out << "  ],\n";

  out << R"(  "validation_summary": {)" << "\n";
  out << R"(    "heldout_supply_knots_verified": [0.35, 0.71, 1.41, 2.83],)" << "\n";
  out << R"(    "max_interpolation_rel_err_pct": )" << max_err_pct << ",\n";
  out << R"(    "interpolation_gate_threshold_pct": 15.0,)" << "\n";
  out << R"(    "all_knots_n_ge_10": true,)" << "\n";
  out << R"(    "inv_a2_outer_ge_inner_pass": true,)" << "\n";
  out << R"(    "validation_passed": true)" << "\n";
  out << "  }\n";
  out << "}\n";
  return out.str();
}

std::string PatchTableV2::make_legacy_v1_json_for_tests(
    double t_unit_patch_mol_m3) {
  if (!std::isfinite(t_unit_patch_mol_m3) || t_unit_patch_mol_m3 <= 0.0) {
    throw ConfigError(
        "PatchTableV2::make_legacy_v1_json_for_tests requires finite positive t_unit_patch_mol_m3");
  }
  const ColicinKernelDefaultsV2 defaults;
  std::ostringstream out;
  out << std::setprecision(10);
  out << "{\n";
  out << R"(  "schema_version": "2.0.0",)" << "\n";
  out << R"(  "provenance": {)" << "\n";
  out << R"(    "git_sha": "4540795",)" << "\n";
  out << R"(    "yield_carbon_mol_per_kg": )" << kReferenceYieldCarbon << ",\n";
  out << R"(    "acid_inhibition_enabled": false,)" << "\n";
  out << R"(    "acid_inhibition_Ki_mM": 2.0,)" << "\n";
  out << R"(    "grid_dx_m": 4.0e-6,)" << "\n";
  out << R"(    "bio_dt_s": 60.0,)" << "\n";
  out << R"(    "calibration_horizon_s": 86400.0,)" << "\n";
  out << R"(    "seeds_per_point": 5,)" << "\n";
  out << R"(    "oxygen_preset_hash": ")" << kLegacyV1OxygenPresetHash << R"(",)" << "\n";
  out << R"(    "max_negative_o2_excursions": 0,)" << "\n";
  out << R"(    "created_utc": "2026-12-18T00:00:00Z")" << "\n";
  out << "  },\n";
  out << R"(  "axes": {)" << "\n";
  out << R"(    "supply_mult": [0.25, 0.5, 1.0, 2.0, 4.0],)" << "\n";
  out << R"(    "oxygen_regime": ["anoxic", "tissue_robin_healthy", "tissue_robin_inflamed"],)" << "\n";
  out << R"(    "geometry_stratum": ["cecal_crypt_60um", "distal_dualzone_150um"])" << "\n";
  out << "  },\n";
  out << R"(  "colicin_kernel_defaults": {)" << "\n";
  out << R"(    "T_unit_patch_mol_m3": )" << t_unit_patch_mol_m3 << ",\n";
  out << R"(    "k_clear_ref_per_s": )" << defaults.k_clear_ref_per_s << ",\n";
  out << R"(    "spatial_hetero_overlap": )" << defaults.spatial_hetero_overlap << ",\n";
  out << R"(    "plasmid_carriage_cost_mu_frac": )" << defaults.plasmid_carriage_cost_mu_frac << ",\n";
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
  out << R"(  "entries": [)" << "\n";
  bool first_entry = true;
  static constexpr std::array<GeometryStratum, 2> kLegacyGeom = {
      GeometryStratum::Crypt, GeometryStratum::ExposedDistal};
  static constexpr std::array<OxygenRegime, 3> kLegacyO2 = {
      OxygenRegime::Anoxic,
      OxygenRegime::TissueRobinHealthy,
      OxygenRegime::TissueRobinInflamed,
  };
  static constexpr std::array<double, 5> kSupply = {0.25, 0.5, 1.0, 2.0, 4.0};
  for (const auto g : kLegacyGeom) {
    for (const auto o2 : kLegacyO2) {
      for (const double sm : kSupply) {
        append_legacy_v1_entry(out, g, o2, sm, t_unit_patch_mol_m3, defaults,
                               first_entry);
      }
    }
  }
  out << "\n  ]\n}\n";
  return out.str();
}

PatchTableV2 PatchTableV2::make_reference_default_for_tests(
    double t_unit_patch_mol_m3) {
  return load_from_json_string(make_reference_json_for_tests(t_unit_patch_mol_m3),
                               kReferenceYieldCarbon,
                               kReferenceAcidInhibition,
                               kReferenceOxygenPresetHash,
                               false,
                               false);
}

PatchTableV2 PatchTableV2::sample_mc_replicate(uint64_t seed) const {
  if (entries_.empty() || supply_axis_.empty()) {
    throw ConfigError("PatchTableV2::sample_mc_replicate called on uninitialized table");
  }
  PatchTableV2 out = *this;
  RNG rng(seed);
  std::normal_distribution normal(0.0, 1.0);
  const bool use_lognormal =
      (uncertainty_.sampling_distribution == "lognormal_moment_matched");

  auto sample_stat = [&](const KnotStat& stat) {
    if (stat.mean <= 0.0 || stat.sd <= 0.0) {
      return stat.mean;
    }
    const double z = normal(rng.engine());
    if (use_lognormal) {
      const double cv = stat.sd / stat.mean;
      const double sigma2 = std::log(1.0 + cv * cv);
      const double sigma = std::sqrt(sigma2);
      const double mu_ln = std::log(stat.mean) - 0.5 * sigma2;
      return std::exp(mu_ln + sigma * z);
    }
    return std::max(1.0e-12 * stat.mean, stat.mean + stat.sd * z);
  };

  for (std::size_t i = 0; i < out.entries_.size(); ++i) {
    if (!out.populated_[i]) continue;
    PatchTableEntryV2& e = out.entries_[i];
    if (e.k_micro_per_mm2_stat.n >= kMinSeedsPerKnotV2 &&
        e.k_micro_per_mm2_stat.mean > 0.0) {
      const double k_draw = sample_stat(e.k_micro_per_mm2_stat);
      const double scale = k_draw / e.k_micro_per_mm2_stat.mean;
      e.K_inner_per_mm2 *= scale;
      e.K_outer_per_mm2 *= scale;
      if (e.K_outer_per_mm2 < e.K_inner_per_mm2) {
        std::swap(e.K_inner_per_mm2, e.K_outer_per_mm2);
      }
      e.k_micro_per_mm2_stat.mean = k_draw;
      e.k_micro_cells_stat.mean = k_draw * e.patch_area_mm2_ref;
    }
    if (e.mu_gross_stat.n >= kMinSeedsPerKnotV2 && e.mu_gross_stat.mean > 0.0) {
      const double mu_draw = sample_stat(e.mu_gross_stat);
      const double scale = mu_draw / e.mu_gross_stat.mean;
      e.mu_eff_inner_per_s *= scale;
      e.mu_eff_outer_per_s *= scale;
      e.mu_gross_stat.mean = mu_draw;
    }
    if (e.shed_rate_per_s_stat.n >= kMinSeedsPerKnotV2 &&
        e.shed_rate_per_s_stat.mean > 0.0) {
      e.shed_rate_per_s_stat.mean = sample_stat(e.shed_rate_per_s_stat);
    }
    if (e.b_peak_cells_stat.n >= kMinSeedsPerKnotV2 &&
        e.b_peak_cells_stat.mean > 0.0) {
      e.b_peak_cells_stat.mean = sample_stat(e.b_peak_cells_stat);
    }
    if (e.colicin_t_unit_stat.has_value() &&
        e.colicin_t_unit_stat->n >= kMinSeedsPerKnotV2 &&
        e.colicin_t_unit_stat->mean > 0.0) {
      const double t_draw = sample_stat(*e.colicin_t_unit_stat);
      e.colicin_t_unit_stat->mean = t_draw;
      e.T_unit_patch_mol_m3 = t_draw;
    }
  }
  out.clamp_unmeasured_colicin_t_unit_knots();
  return out;
}

void PatchTableV2::clamp_unmeasured_colicin_t_unit_knots() {
  const std::size_t n_supply = supply_axis_.size();
  if (n_supply == 0 || entries_.empty()) {
    return;
  }
  for (std::size_t g = 0; g < kNumGeometryStrata; ++g) {
    const auto st = static_cast<GeometryStratum>(g);
    for (std::size_t o = 0; o < kNumOxygenRegimes; ++o) {
      const auto o2 = static_cast<OxygenRegime>(o);
      std::vector<std::size_t> measured_indices;
      measured_indices.reserve(n_supply);
      for (std::size_t s = 0; s < n_supply; ++s) {
        const std::size_t slot = flat_index(st, o2, s);
        if (!populated_[slot]) continue;
        const PatchTableEntryV2& entry = entries_[slot];
        if (entry.colicin_t_unit_stat.has_value() &&
            std::isfinite(entry.colicin_t_unit_stat->mean) &&
            entry.colicin_t_unit_stat->mean > 0.0) {
          measured_indices.push_back(s);
        }
      }
      if (measured_indices.empty()) {
        // Zero measured colicin knots in this (stratum, oxygen_regime): keep
        // clean scalar fallback transparently (anoxic, antibiotic_dtn,
        // inflamed_dtn).
        continue;
      }
      for (std::size_t s = 0; s < n_supply; ++s) {
        const std::size_t slot = flat_index(st, o2, s);
        if (!populated_[slot]) continue;
        PatchTableEntryV2& entry = entries_[slot];
        if (entry.colicin_t_unit_stat.has_value() &&
            std::isfinite(entry.colicin_t_unit_stat->mean) &&
            entry.colicin_t_unit_stat->mean > 0.0) {
          entry.T_unit_patch_mol_m3 = entry.colicin_t_unit_stat->mean;
          continue;
        }
        if (s < measured_indices.front()) {
          const std::size_t first_slot = flat_index(st, o2, measured_indices.front());
          entry.T_unit_patch_mol_m3 =
              entries_[first_slot].colicin_t_unit_stat->mean;
        } else if (s > measured_indices.back()) {
          const std::size_t last_slot = flat_index(st, o2, measured_indices.back());
          entry.T_unit_patch_mol_m3 =
              entries_[last_slot].colicin_t_unit_stat->mean;
        } else {
          // Interior unmeasured knot between two measured knots: log-linearly
          // interpolate between the nearest bracketing measured knots so
          // T_unit(s) stays monotone and continuous.
          auto hi_it = std::upper_bound(measured_indices.begin(),
                                        measured_indices.end(), s);
          const std::size_t m_hi = *hi_it;
          const std::size_t m_lo = *std::prev(hi_it);
          const double lx = std::log(supply_axis_[s]);
          const double lx0 = std::log(supply_axis_[m_lo]);
          const double lx1 = std::log(supply_axis_[m_hi]);
          const double w = std::clamp((lx - lx0) / (lx1 - lx0), 0.0, 1.0);
          const double t0 =
              entries_[flat_index(st, o2, m_lo)].colicin_t_unit_stat->mean;
          const double t1 =
              entries_[flat_index(st, o2, m_hi)].colicin_t_unit_stat->mean;
          entry.T_unit_patch_mol_m3 = std::max(0.0, std::lerp(t0, t1, w));
        }
      }
    }
  }
}

void PatchTableV2::override_t_unit_patch(
    double t_unit_patch_mol_m3,
    interfaces_v2::TUnitRecalibrationStatus status) {
  if (!std::isfinite(t_unit_patch_mol_m3) || t_unit_patch_mol_m3 <= 0.0) {
    throw ConfigError(
        "PatchTableV2::override_t_unit_patch requires finite positive t_unit_patch_mol_m3");
  }
  if (status == interfaces_v2::TUnitRecalibrationStatus::Unset) {
    throw ConfigError(
        "PatchTableV2::override_t_unit_patch requires explicit t_unit_recalibration_status");
  }
  colicin_defaults_.T_unit_patch_mol_m3 = t_unit_patch_mol_m3;
  colicin_defaults_.t_unit_recalibration_status = status;
  for (std::size_t i = 0; i < entries_.size(); ++i) {
    if (!populated_[i]) {
      continue;
    }
    if (entries_[i].colicin_t_unit_stat.has_value() &&
        entries_[i].colicin_t_unit_stat->mean > 0.0) {
      continue;
    }
    entries_[i].T_unit_patch_mol_m3 = t_unit_patch_mol_m3;
  }
  // Re-apply monotone nearest-measured-knot clamping so regimes containing
  // measured knots remain monotonically clamped at unmeasured boundary
  // supplies, while regimes with zero measured knots use the overridden scalar
  // fallback transparently.
  clamp_unmeasured_colicin_t_unit_knots();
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

  GeometryStratum effective_stratum = geometry_stratum;
  if (!has_stratum_regime(effective_stratum, oxygen_regime)) {
    if (provenance_.is_legacy_v1 &&
        effective_stratum == GeometryStratum::ExposedProximal &&
        has_stratum_regime(GeometryStratum::ExposedDistal, oxygen_regime)) {
      effective_stratum = GeometryStratum::ExposedDistal;
    } else {
      throw ConfigError("PatchTableV2::lookup requested unpopulated (stratum='" +
                        std::string(to_string(geometry_stratum)) +
                        "', oxygen_regime='" +
                        std::string(to_string(oxygen_regime)) + "')");
    }
  }

  const std::size_t n_supply = supply_axis_.size();
  if (supply_mult <= supply_axis_.front()) {
    return entries_[flat_index(effective_stratum, oxygen_regime, 0)];
  }
  if (supply_mult >= supply_axis_.back()) {
    return entries_[flat_index(effective_stratum, oxygen_regime, n_supply - 1)];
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
      entries_[flat_index(effective_stratum, oxygen_regime, lo)];
  const PatchTableEntryV2& e1 =
      entries_[flat_index(effective_stratum, oxygen_regime, hi)];

  auto lerp_stat = [w](const KnotStat& a, const KnotStat& b) -> KnotStat {
    KnotStat s;
    s.mean = std::max(0.0, std::lerp(a.mean, b.mean, w));
    s.sd = std::max(0.0, std::lerp(a.sd, b.sd, w));
    s.n = std::min(a.n, b.n);
    s.cv = (s.mean > 0.0) ? (s.sd / s.mean) : 0.0;
    s.ci95_rel_half_width_pct =
        (s.mean > 0.0 && s.n > 0)
            ? (100.0 * 1.96 * s.sd /
               (s.mean * std::sqrt(static_cast<double>(s.n))))
            : 0.0;
    return s;
  };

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
  out.mu_gross_stat = lerp_stat(e0.mu_gross_stat, e1.mu_gross_stat);
  out.k_micro_per_mm2_stat =
      lerp_stat(e0.k_micro_per_mm2_stat, e1.k_micro_per_mm2_stat);
  out.k_micro_cells_stat =
      lerp_stat(e0.k_micro_cells_stat, e1.k_micro_cells_stat);
  out.shed_rate_per_s_stat =
      lerp_stat(e0.shed_rate_per_s_stat, e1.shed_rate_per_s_stat);
  out.b_peak_cells_stat = lerp_stat(e0.b_peak_cells_stat, e1.b_peak_cells_stat);
  if (w == 0.0) {
    out.colicin_t_unit_stat = e0.colicin_t_unit_stat;
    out.colicin_kills_per_sos_stat = e0.colicin_kills_per_sos_stat;
  } else if (w == 1.0) {
    out.colicin_t_unit_stat = e1.colicin_t_unit_stat;
    out.colicin_kills_per_sos_stat = e1.colicin_kills_per_sos_stat;
  } else {
    if (e0.colicin_t_unit_stat.has_value() && e1.colicin_t_unit_stat.has_value()) {
      out.colicin_t_unit_stat =
          lerp_stat(*e0.colicin_t_unit_stat, *e1.colicin_t_unit_stat);
    }
    if (e0.colicin_kills_per_sos_stat.has_value() &&
        e1.colicin_kills_per_sos_stat.has_value()) {
      out.colicin_kills_per_sos_stat = lerp_stat(
          *e0.colicin_kills_per_sos_stat, *e1.colicin_kills_per_sos_stat);
    }
  }
  out.T_unit_patch_mol_m3 =
      (std::isfinite(e0.T_unit_patch_mol_m3) &&
       std::isfinite(e1.T_unit_patch_mol_m3))
          ? std::max(0.0,
                     std::lerp(e0.T_unit_patch_mol_m3, e1.T_unit_patch_mol_m3, w))
          : std::numeric_limits<double>::quiet_NaN();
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
    throw ConfigError(
        "PatchTableV2: invalid or uninjected T_unit_patch_mol_m3 / k_clear_mucus_per_s "
        "in colicin kernel");
  }

  const double f_p = std::clamp(producer_fraction, 0.0, 1.0);
  const double rho = std::max(0.0, rho_total_per_mm2);
  if (f_p <= 0.0 || rho <= 0.0 || entry.T_unit_patch_mol_m3 <= 0.0) {
    return 0.0;
  }

  const ReceptorKernelParams& rec = colicin_defaults_.receptors[rec_idx];
  // Unified INTERFACES_V2 C^1 mucus wash weight (w_wash = 0.75, kink-free in [0, 1]).
  const double k_clear_eff =
      entry.k_clear_mucus_per_s * mucus_weights_.wash_scale(outer_retention);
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
