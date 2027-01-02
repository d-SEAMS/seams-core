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

#ifndef DSEAMS_DESCRIPTOR_HPP
#define DSEAMS_DESCRIPTOR_HPP

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fcntl.h>
#include <string>
#include <utility>

#ifdef _WIN32
#include <io.h>
#endif
#if !defined(_WIN32) || defined(__MINGW32__)
#include <unistd.h>
#endif

// The descriptor of an open file, as the readers of long trajectories use it.
// This header is not installed.

namespace seams::files {

/** @brief Open a file for reading. Below 0 when it does not open. */
inline int openForRead(const std::string &path) {
#if defined(_WIN32) && !defined(__MINGW32__)
  return _open(path.c_str(), _O_RDONLY | _O_BINARY);
#elif defined(O_BINARY)
  return ::open(path.c_str(), O_RDONLY | O_BINARY);
#else
  return ::open(path.c_str(), O_RDONLY);
#endif
}

/** @brief Close a descriptor. */
inline void closeFd(int fd) {
#if defined(_WIN32) && !defined(__MINGW32__)
  _close(fd);
#else
  ::close(fd);
#endif
}

/** @brief Move the position of a descriptor, and give its new place. */
inline std::int64_t seekFd(int fd, std::int64_t off, int whence) {
#ifdef _WIN32
  return ::_lseeki64(fd, off, whence);
#else
  return static_cast<std::int64_t>(::lseek(fd, static_cast<off_t>(off), whence));
#endif
}

/** @brief Read up to `n` bytes from the place `off` of a file.
 *  @details pread where there is one. It leaves the position of the
 *  descriptor alone, which a forked process shares. A Windows descriptor has
 *  one user at a time here, so a seek and a read do the same.
 */
inline std::int64_t readAt(int fd, char *buf, std::size_t n, std::uint64_t off) {
#ifdef _WIN32
  if (seekFd(fd, static_cast<std::int64_t>(off), SEEK_SET) < 0) {
    return -1;
  }
  const unsigned int chunk =
      static_cast<unsigned int>(std::min<std::size_t>(n, 1u << 30));
  return ::_read(fd, buf, chunk);
#else
  return ::pread(fd, buf, n, static_cast<off_t>(off));
#endif
}

/** @brief A file that is open for reading, and closes with this object. */
class Descriptor {
public:
  explicit Descriptor(const std::string &path) : fd_(openForRead(path)) {}
  Descriptor(Descriptor &&other) noexcept : fd_(std::exchange(other.fd_, -1)) {}
  Descriptor &operator=(Descriptor &&other) noexcept {
    std::swap(fd_, other.fd_);
    return *this;
  }
  Descriptor(const Descriptor &) = delete;
  Descriptor &operator=(const Descriptor &) = delete;
  ~Descriptor() {
    if (fd_ >= 0) {
      closeFd(fd_);
    }
  }

  bool open() const { return fd_ >= 0; }

  /** @brief Read up to `n` bytes from the place `off`.
   *  @return How many bytes, fewer than `n` only at the end of the file, or -1
   *  after an error
   */
  std::int64_t read(char *buf, std::size_t n, std::uint64_t off) const {
    std::size_t done = 0;
    while (done < n) {
      const std::int64_t got = readAt(fd_, buf + done, n - done, off + done);
      if (got < 0 && errno == EINTR) {
        continue;
      }
      if (got < 0) {
        return -1;
      }
      if (got == 0) {
        break;
      }
      done += static_cast<std::size_t>(got);
    }
    return static_cast<std::int64_t>(done);
  }

private:
  int fd_;
};

} // namespace seams::files

#endif // DSEAMS_DESCRIPTOR_HPP
