// Copyright (c) d-SEAMS developers
#pragma once

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#ifdef __APPLE__
#include <fcntl.h>
#include <libproc.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace dseams_test {

// The bytes this process has read so far, or -1 where the system keeps no
// such count.
inline long long bytesRead() {
  std::ifstream io("/proc/self/io");
  std::string key;
  for (long long bytes = 0; io >> key >> bytes;) {
    if (key == "rchar:") {
      return bytes;
    }
  }
  return -1;
}

// How many maps of a file this process has that begin at its first byte, or -1
// where the system keeps no such list.
inline int mapsOf(const std::string &path) {
  std::ifstream maps("/proc/self/maps");
  if (!maps) {
    return -1;
  }
  const std::string name = " " + std::filesystem::weakly_canonical(path).string();
  int count = 0;
  for (std::string line; std::getline(maps, line);) {
    // The addresses, the rights and the offset, then the device and the path
    std::string skipped, offset;
    std::istringstream(line) >> skipped >> skipped >> offset;
    const bool begins = offset.find_first_not_of('0') == std::string::npos;
    count += begins && line.find(name) != std::string::npos ? 1 : 0;
  }
  return count;
}

// The descriptors this process holds on a file.
inline std::vector<int> fdsForPath(const std::string &path) {
  std::vector<int> ids;
#if defined(__APPLE__)
  // There is no /proc/self/fd. directory_iterator throws filesystem_error,
  // and that exception leaving the unlinker thread calls std::terminate.
  // proc_pidinfo lists the same open vnodes and fcntl(F_GETPATH) reads
  // each one's path. /var is a symlink of
  // /private/var, so the path dyld records may not be a string prefix of
  // the path passed to open; the inode is.
  const int pid = ::getpid();
  int bytes = ::proc_pidinfo(pid, PROC_PIDLISTFDS, 0, nullptr, 0);
  if (bytes <= 0) {
    return ids;
  }
  std::vector<proc_fdinfo> fds(
      static_cast<std::size_t>(bytes / static_cast<int>(sizeof(proc_fdinfo))) + 8);
  bytes = ::proc_pidinfo(pid, PROC_PIDLISTFDS, 0, fds.data(),
                         static_cast<int>(fds.size() * sizeof(proc_fdinfo)));
  if (bytes <= 0) {
    return ids;
  }
  const int count = bytes / static_cast<int>(sizeof(proc_fdinfo));
  struct stat want {};
  const bool haveWant = ::stat(path.c_str(), &want) == 0;
  for (int i = 0; i < count; ++i) {
    if (fds[static_cast<std::size_t>(i)].proc_fdtype != PROX_FDTYPE_VNODE) {
      continue;
    }
    char got[PROC_PIDPATHINFO_MAXSIZE];
    const int fd = fds[static_cast<std::size_t>(i)].proc_fd;
    if (::fcntl(fd, F_GETPATH, got) == -1) {
      continue;
    }
    const std::string link(got);
    bool match = link.rfind(path, 0) == 0;
    if (!match && haveWant) {
      struct stat st {};
      match = ::stat(link.c_str(), &st) == 0 && st.st_dev == want.st_dev && st.st_ino == want.st_ino;
    }
    if (match) {
      ids.push_back(fd);
    }
  }
#else
  for (const auto &ent : std::filesystem::directory_iterator("/proc/self/fd")) {
    std::error_code ec;
    const auto link = std::filesystem::read_symlink(ent.path(), ec);
    if (ec) {
      continue;
    }
    if (link.string().rfind(path, 0) == 0) {
      ids.push_back(std::stoi(ent.path().filename().string()));
    }
  }
#endif
  std::sort(ids.begin(), ids.end());
  return ids;
}

} // namespace dseams_test
