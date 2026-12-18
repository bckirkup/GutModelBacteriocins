/* -----------------------------------------------------------------------
   GutIBM – Shared JSON config-file helpers for parser unit tests
   ----------------------------------------------------------------------- */

#pragma once

#include <cassert>
#include <filesystem>
#include <fstream>
#include <string>
#include <system_error>

namespace gutibm::test {

class ScopedConfigFile {
 public:
  ScopedConfigFile(const std::string& filename, const std::string& contents)
      : path_(std::filesystem::current_path() / filename) {
    std::ofstream out(path_);
    assert(out.is_open());
    out << contents;
    assert(out.good());
  }

  ScopedConfigFile(const ScopedConfigFile&) = delete;
  ScopedConfigFile& operator=(const ScopedConfigFile&) = delete;

  ~ScopedConfigFile() {
    std::error_code ec;
    std::filesystem::remove(path_, ec);
  }

  [[nodiscard]] std::string path() const { return path_.string(); }
  [[nodiscard]] std::string string_path() const { return path(); }

 private:
  std::filesystem::path path_;
};

}  // namespace gutibm::test
