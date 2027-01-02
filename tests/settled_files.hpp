// Copyright (c) d-SEAMS developers
#pragma once

#include <kept_files.hpp>

#include <chrono>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace dseams_test {

// These files with their stamps, once the last change of each is old enough for
// a reader to wait with it. That takes 20 ms, or 2 s where files have the time
// of whole seconds.
inline std::vector<seams::files::Source> settledFiles(const std::vector<std::string> &paths) {
  const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(10);
  while (std::chrono::steady_clock::now() < until) {
    if (std::optional<std::vector<seams::files::Source>> sources = seams::files::settled(paths)) {
      return *std::move(sources);
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  throw std::runtime_error("no stamp for " + paths.front());
}

} // namespace dseams_test
