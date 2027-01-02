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

#ifndef DSEAMS_RESULT_FILE_HPP
#define DSEAMS_RESULT_FILE_HPP

#include <cerrno>
#include <filesystem>
#include <fstream>
#include <ios>
#include <ostream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

namespace seams {

/** @brief The message for a result that did not reach its place.
 *  @param[in] what What was written, with its path when it has one.
 *  @param[in] error The errno of the call that failed, or 0 when there is none.
 */
inline std::string cannotWrite(const std::string &what, int error) {
  std::string said = "cannot write " + what;
  if (error != 0) {
    said += ": " + std::generic_category().message(error);
  }
  return said;
}

/** @brief Hands what a stream still holds to the system.
 *  @details A stream buffers, so a full disk can show no sooner than here. A
 *  stream that has failed before keeps the errno of the write that failed.
 *  @return An empty text when everything was taken, else the message.
 */
[[nodiscard]] inline std::string unwritten(std::ostream &out, const std::string &what) {
  if (out) {
    errno = 0;
    out.flush();
  }
  return out ? std::string() : cannotWrite(what, errno);
}

/** @brief Makes a directory for results, with its parents.
 *  @details An empty path is the working directory. Throws std::runtime_error
 *  with the path and the reason when there is no such directory afterwards.
 */
inline void makeResultDirectory(const std::string &path) {
  if (path.empty()) {
    return;
  }
  std::error_code failed;
  std::filesystem::create_directories(path, failed);
  std::error_code unseen;
  if (std::filesystem::is_directory(path, unseen)) {
    return;
  }
  const std::error_code why = failed ? failed : unseen;
  throw std::runtime_error("cannot make directory " + path +
                           (why ? ": " + why.message() : std::string()));
}

/** @brief An output file that tells its caller when it is not complete.
 *  @details open() throws std::runtime_error when the file cannot be opened, and
 *  close() when a part of it could not be written, both with the path and the
 *  reason. Every file has to be closed by close(): the destructor of a file that
 *  an exception leaves open closes it without a word.
 */
class ResultFile : public std::ofstream {
public:
  /// @param[in] kind Words that stand before the path in the messages.
  explicit ResultFile(std::string kind = std::string()) : kind_(std::move(kind)) {}

  void open(const std::string &path, std::ios_base::openmode mode = std::ios_base::out) {
    name_ = kind_ + path;
    errno = 0;
    std::ofstream::open(path, mode);
    if (!*this) {
      throw std::runtime_error(cannotWrite(name_, errno));
    }
  }

  void close() {
    std::string lost = unwritten(*this, name_);
    errno = 0;
    std::ofstream::close();
    if (lost.empty() && !*this) {
      lost = cannotWrite(name_, errno);
    }
    if (!lost.empty()) {
      throw std::runtime_error(lost);
    }
  }

private:
  std::string kind_;
  std::string name_;
};

} // namespace seams

#endif // DSEAMS_RESULT_FILE_HPP
