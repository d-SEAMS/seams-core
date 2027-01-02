// Copyright (c) d-SEAMS developers
// A process that takes its directories from fresh_temp.hpp leaves the shared
// temporary directory empty when it ends. Its forked children leave the
// directory alone while it runs, and what a killed process left stays apart.
#include "fresh_temp.hpp"

#include <sys/wait.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

namespace {

namespace fs = std::filesystem;

// The exit code of a child that runs the body and then ends as a program
// that returns from main does, with its static objects destroyed.
template <typename Body> int inChild(Body body) {
  std::fflush(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    std::exit(body());
  }
  int status = 0;
  if (child < 0 || ::waitpid(child, &status, 0) != child || !WIFEXITED(status)) {
    return -1;
  }
  return WEXITSTATUS(status);
}

long entries(const fs::path &dir) {
  return static_cast<long>(std::distance(fs::directory_iterator(dir), fs::directory_iterator()));
}

int writesFiles() {
  const auto one = dseams_test::freshDir();
  const auto two = dseams_test::freshDir();
  fs::create_directories(one / "deep" / "er");
  std::ofstream(one / "deep" / "er" / "frame.txt") << "1\n";
  const auto file = dseams_test::freshFile("frame.txt");
  std::ofstream(file) << "2\n";
  const bool apart = one != two && file.parent_path() != one && file.parent_path() != two;
  return apart && fs::is_directory(two) && fs::is_regular_file(file) ? 0 : 1;
}

int hasChildren() {
  const auto dir = dseams_test::freshDir();
  if (inChild([] { return 0; }) != 0 || inChild(writesFiles) != 0) {
    return 1;
  }
  // The children counted on from the same number.
  return fs::is_directory(dir) && entries(dseams_test::freshDir()) == 0 ? 0 : 1;
}

int followsAKilledProcess() {
  const auto left = fs::temp_directory_path() / ("dseams-" + std::to_string(::getpid()) + "-0");
  fs::create_directory(left);
  std::ofstream(left / "left.txt") << "left\n";
  dseams_test::freshDir();
  return entries(left) == 1 ? 0 : 1;
}

} // namespace

int main() {
  std::string shared = (fs::temp_directory_path() / "dseams-fresh-temp-XXXXXX").string();
  if (::mkdtemp(shared.data()) == nullptr) {
    std::perror("mkdtemp");
    return 1;
  }
  ::setenv("TMPDIR", shared.c_str(), 1);
  int failed = 0;
  const auto expect = [&](const char *what, int code, long left) {
    const long found = entries(shared);
    if (code != 0 || found != left) {
      std::cerr << what << ": exit code " << code << ", " << found << " entries of " << left << "\n";
      failed = 1;
    }
  };
  expect("a process that writes files", inChild(writesFiles), 0);
  expect("a process with forked children", inChild(hasChildren), 0);
  expect("a process after a killed one", inChild(followsAKilledProcess), 1);
  fs::remove_all(shared);
  return failed;
}
