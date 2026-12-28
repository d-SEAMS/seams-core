//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#ifndef DSEAMS_FILE_STAMP_HPP
#define DSEAMS_FILE_STAMP_HPP

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <sys/stat.h>
#include <system_error>

namespace seams::files {

/** @brief What one look at a regular file tells about its state.
 *  @details `device` and `number` name the file, so a path that names
 *  another file now shows, whatever the size and the times of that file.
 *  A writer can set `modified` back and cannot set `changed`. Times count
 *  nanoseconds. Windows has neither the numbers nor `changed` here, and the
 *  three stay 0.
 */
struct Stamp {
  std::uint64_t device{0};
  std::uint64_t number{0};
  std::int64_t size{0};
  std::int64_t modified{0};
  std::int64_t changed{0};

  bool operator==(const Stamp &) const = default;
};

#ifndef _WIN32
inline Stamp stampOf(const struct stat &st) {
  const auto nanoseconds = [](const struct timespec &at) {
    return static_cast<std::int64_t>(at.tv_sec) * 1000000000 + at.tv_nsec;
  };
  Stamp at;
  at.device = static_cast<std::uint64_t>(st.st_dev);
  at.number = static_cast<std::uint64_t>(st.st_ino);
  at.size = static_cast<std::int64_t>(st.st_size);
#ifdef __APPLE__
  at.modified = nanoseconds(st.st_mtimespec);
  at.changed = nanoseconds(st.st_ctimespec);
#else
  at.modified = nanoseconds(st.st_mtim);
  at.changed = nanoseconds(st.st_ctim);
#endif
  return at;
}
#endif

/** @brief The stamp of the regular file a path names now, or nothing. */
inline std::optional<Stamp> stampOf(const std::string &path) {
#ifdef _WIN32
  std::error_code ec;
  Stamp at;
  at.size = static_cast<std::int64_t>(std::filesystem::file_size(path, ec));
  if (ec) {
    return std::nullopt;
  }
  at.modified = static_cast<std::int64_t>(
      std::filesystem::last_write_time(path, ec).time_since_epoch().count());
  if (ec) {
    return std::nullopt;
  }
  return at;
#else
  struct stat st {};
  if (::stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) {
    return std::nullopt;
  }
  return stampOf(st);
#endif
}

/** @brief The same file with the same text, as far as size and time of the
 *  last write tell. A new mode or a new link moves `changed` and leaves the
 *  text, so that time is not asked.
 */
inline bool sameText(const Stamp &a, const Stamp &b) {
  return a.device == b.device && a.number == b.number && a.size == b.size &&
         a.modified == b.modified;
}

} // namespace seams::files

#endif // DSEAMS_FILE_STAMP_HPP
