// Copyright (c) d-SEAMS developers
#pragma once

#include <atomic>
#include <filesystem>
#include <string>
#include <system_error>

#if defined(_WIN32)
#include <process.h>
#else
#include <unistd.h>
#endif

namespace dseams_test {

// The directory of this process below the shared temporary directory. It
// goes with everything in it when the process ends, also after a failed
// check, so a run of the suite leaves the shared directory as it found it.
// Only a process that a signal ends leaves its directory behind.
class ProcessTemp {
public:
  ProcessTemp() : owner_(processId()) {
    const auto shared = std::filesystem::temp_directory_path();
    const auto stem = "dseams-" + std::to_string(owner_) + "-";
    // The number of a process that was killed comes back, and its directory
    // is still there: take the first name that is new.
    unsigned k = 0;
    do {
      path_ = shared / (stem + std::to_string(k++));
    } while (!std::filesystem::create_directory(path_));
  }

  // A forked child holds a copy and leaves the directory to its parent.
  ~ProcessTemp() {
    if (processId() == owner_) {
      std::error_code ec;
      std::filesystem::remove_all(path_, ec);
    }
  }

  ProcessTemp(const ProcessTemp &) = delete;
  ProcessTemp &operator=(const ProcessTemp &) = delete;

  const std::filesystem::path &path() const { return path_; }

private:
  static long processId() {
#if defined(_WIN32)
    return static_cast<long>(_getpid());
#else
    return static_cast<long>(::getpid());
#endif
  }

  long owner_;
  std::filesystem::path path_;
};

// One directory per call. A fixed name under the shared temporary
// directory is a second process's file, and a mapped dump of that
// file faults when the other process replaces it.
inline std::filesystem::path freshDir() {
  static const ProcessTemp process;
  static std::atomic<unsigned> seq{0};
  std::filesystem::path dir;
  do {
    dir = process.path() / std::to_string(seq.fetch_add(1, std::memory_order_relaxed));
  } while (!std::filesystem::create_directory(dir));
  return dir;
}

inline std::filesystem::path freshFile(const std::string &name) {
  return freshDir() / name;
}

// Writers that use the process working directory share cij.txt, q3.txt
// and q6.txt across parallel copies. A fresh child makes that directory
// private to this process.
class PrivateCwd {
public:
  PrivateCwd()
      : root_(freshDir()), previous_(std::filesystem::current_path()) {
    const auto cwd = root_ / "cwd";
    std::filesystem::create_directories(cwd);
    std::filesystem::current_path(cwd);
  }

  ~PrivateCwd() {
    std::error_code ec;
    std::filesystem::current_path(previous_, ec);
    std::filesystem::remove_all(root_, ec);
  }

  PrivateCwd(const PrivateCwd &) = delete;
  PrivateCwd &operator=(const PrivateCwd &) = delete;

private:
  std::filesystem::path root_;
  std::filesystem::path previous_;
};

} // namespace dseams_test
