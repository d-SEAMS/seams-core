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

#ifndef DSEAMS_KEPT_FILES_HPP
#define DSEAMS_KEPT_FILES_HPP

#include "file_stamp.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iterator>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <fcntl.h>
#include <pthread.h>
#include <unistd.h>
#endif

namespace seams::files {

/** @brief A file a reader stands on, with its state before the reader was
 *  opened.
 */
struct Source {
  std::string path;
  Stamp stamp;

  bool operator==(const Source &) const = default;
};

/** @brief Whether one more change of the file would show in its stamp.
 *  @details A file gets the time of the last kernel tick, up to 10 ms old, or a
 *  whole second. One that changed a moment ago can change again under the same
 *  stamp, so a stamp counts from 20 ms after the change, or from 2 s after it
 *  when the time has no fraction. A change that lies ahead does not count.
 *  @param at The stamp
 *  @param now Nanoseconds of the system clock since the epoch
 */
inline bool settledAt(const Stamp &at, std::int64_t now) {
  if (at.changed == 0) {
    return true;
  }
  const std::int64_t wait = at.changed % 1000000000 == 0 ? 2000000000 : 20000000;
  return now - at.changed >= wait;
}

/** @brief The stamp of a regular file, taken from an open descriptor, or
 *  nothing.
 *  @details An open asks a network file system for the state of the file, and
 *  `stat` may answer from a cache. The path is looked at before that, because
 *  the open of a pipe waits for a writer.
 */
inline std::optional<Stamp> openedStamp(const std::string &path) {
  std::optional<Stamp> at = stampOf(path);
#ifndef _WIN32
  if (at) {
    const int descriptor = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
    if (descriptor < 0) {
      return std::nullopt;
    }
    struct stat st {};
    at.reset();
    if (::fstat(descriptor, &st) == 0 && S_ISREG(st.st_mode)) {
      at = stampOf(st);
    }
    ::close(descriptor);
  }
#endif
  return at;
}

/** @brief These files with their stamps, or nothing when one of them is no
 *  regular file or changed too short a time ago for its stamp to count.
 *  @details Take it before the files are opened: a change behind it shows.
 */
inline std::optional<std::vector<Source>> settled(const std::vector<std::string> &paths) {
  std::vector<Source> sources;
  sources.reserve(paths.size());
  for (const std::string &path : paths) {
    const std::optional<Stamp> at = openedStamp(path);
    const std::int64_t now = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                 std::chrono::system_clock::now().time_since_epoch())
                                 .count();
    if (!at || !settledAt(*at, now)) {
      return std::nullopt;
    }
    sources.push_back({path, *at});
  }
  return sources;
}

/** @brief Whether a file holds gzip, bzip2, xz or zstd data, by its first
 *  bytes.
 *  @details A reader that unpacks its file has the whole text in memory, so it
 *  does not wait for another read.
 */
inline bool packed(const std::string &path) {
  std::array<char, 4> head{};
  std::ifstream(path, std::ios::binary).read(head.data(), std::ssize(head));
  const std::string_view first(head.data(), head.size());
  return first.starts_with("\x1f\x8b") || first.starts_with("BZh") ||
         first == "\xfd" "7zX" || first == "\x28\xb5\x2f\xfd" ||
         first.ends_with("\x2a\x4d\x18");
}

/** @brief Open readers that wait for the next read of the same files.
 *  @details Opening a trajectory can cost a pass over the whole file. A reader
 *  that is given back here is found again by the files it stands on, as long as
 *  none of them changed. One caller has a reader at a time.
 *
 *  No reader waits across a `fork`. Parent and child would share the position of
 *  its stream, and a child that ends moves it. None waits on Windows, where an
 *  open file can be neither replaced nor removed.
 *  @tparam Handle Owner of an open reader. Its move does not throw, and its
 *  destructor closes the reader.
 */
template <class Handle> class Kept {
  static_assert(std::is_nothrow_move_constructible_v<Handle>);

public:
  /** @brief How many readers wait at most. A team of threads that read the same
   *  files finds one for each of them.
   */
  static std::size_t most() {
    static const std::size_t count =
        std::max<std::size_t>(16, std::thread::hardware_concurrency());
    return count;
  }

  /** @brief The reader of these files that came back last, or nothing.
   *  @details A search in vain closes the readers whose files changed or are
   *  gone. A search without a stamp is always one: the file it is made for is
   *  gone itself or changed a moment ago.
   *  @param sources What `settled` returned
   */
  static std::optional<Handle> take(const std::optional<std::vector<Source>> &sources) {
    std::vector<Entry> outdated; // closes after the lock is free
    Shelf &all = shelf();
    const std::lock_guard<std::mutex> lock(all.held);
    for (std::size_t at = all.waiting.size(); at-- > 0;) {
      if (all.waiting[at].sources == sources) {
        std::optional<Handle> found(std::move(all.waiting[at].handle));
        all.remove(at);
        return found;
      }
    }
    for (std::size_t at = all.waiting.size(); at-- > 0;) {
      if (!current(all.waiting[at].sources)) {
        outdated.push_back(std::move(all.waiting[at]));
        all.remove(at);
      }
    }
    return std::nullopt;
  }

  /** @brief Keep a reader for the next call. Above `most()` the one that has
   *  waited longest closes. A reader without a stamp closes at once.
   *  @param sources What `settled` returned before the reader was opened
   *  @param handle The reader
   */
  static void give(std::optional<std::vector<Source>> sources, Handle handle) noexcept {
#ifdef _WIN32
    (void)sources;
    (void)handle;
#else
    if (!sources || !watched) {
      return;
    }
    std::optional<Entry> longest; // closes after the lock is free
    try {
      Shelf &all = shelf();
      const std::lock_guard<std::mutex> lock(all.held);
      if (all.waiting.size() >= most()) {
        longest.emplace(std::move(all.waiting.front()));
        all.remove(0);
      }
      all.waiting.push_back({*std::move(sources), std::move(handle)});
    } catch (const std::exception &) {
      // Without memory for the entry the reader closes.
    }
#endif
  }

private:
  struct Entry {
    std::vector<Source> sources;
    Handle handle;
  };

  struct Shelf {
    std::mutex held;
    std::vector<Entry> waiting;

    void remove(std::size_t at) {
      waiting.erase(waiting.begin() + static_cast<std::ptrdiff_t>(at));
    }
  };

  // Never destroyed, because a thread may still read and an exit handler may
  // fork while the process ends.
  static Shelf &shelf() {
    static Shelf *const only = new Shelf;
    return *only;
  }

  static bool current(const std::vector<Source> &sources) {
    return std::all_of(sources.begin(), sources.end(), [](const Source &source) {
      return stampOf(source.path) == source.stamp;
    });
  }

  // The lock is held over the fork, so that nothing comes back in between.
  static void closeAll() {
    shelf().held.lock();
    shelf().waiting.clear();
  }
  static void goOn() { shelf().held.unlock(); }

#ifndef _WIN32
  // Set while the library loads. A fork in the middle of a registration by the
  // first read would leave a child that waits for its end.
  static inline const bool watched = ::pthread_atfork(&closeAll, &goOn, &goOn) == 0;
#endif
};

} // namespace seams::files

#endif // DSEAMS_KEPT_FILES_HPP
