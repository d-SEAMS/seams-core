// Copyright (c) d-SEAMS developers
// Placement reads the process list of the machine to see who shares the
// cpus. Those readings stay a small share of a run of calls, whatever a call
// takes, for a team that fills the mask, for a narrower one and for siblings
// that split the mask.
#include <thread_team.hpp>

#include <dirent.h>
#include <dlfcn.h>
#include <omp.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Seconds = std::chrono::duration<double>;

// A reading takes at least this long here. A node with a thousand processes
// needs that time for one, a container with five needs next to none.
constexpr Seconds kReading{5.0e-3};
int gReadings = 0;

} // namespace

// The library's calls of opendir resolve to this definition.
extern "C" DIR *opendir(const char *name) {
  static const auto real = reinterpret_cast<DIR *(*)(const char *)>(dlsym(RTLD_NEXT, "opendir"));
  if (std::strcmp(name, "/proc") == 0) {
    ++gReadings;
    std::this_thread::sleep_for(kReading);
  }
  return real(name);
}

namespace {

struct Case {
  const char *name;
  int width;
  Seconds call;
  int copies;
};

// One look may read the list up to four times when other threads run on the
// mask, and the first looks follow each other closely, so the share of one
// second can reach a tenth. A run ends by the clock: on a crowded mask the
// team waits for cpus in every call, however short the call is.
constexpr double kShare = 0.15;
constexpr Seconds kRun{1.0};

bool holds(const Case &run) {
  omp_set_num_threads(run.width);
  int team = run.width;
  int calls = 0;
  Seconds passed{0.0};
  const auto began = Clock::now();
  while (passed < kRun) {
    const seams::PinSession placed;
    team = std::min(team, omp_get_max_threads());
    const auto from = Clock::now();
    while (Clock::now() - from < run.call) {
    }
    ++calls;
    passed = Clock::now() - began;
  }
  const double share = gReadings * kReading / passed;
  std::printf("%s: %d calls in %.1f s, %d readings, %.1f %% of the time, team of %d\n", run.name,
              calls, passed.count(), gReadings, 100.0 * share, team);
  // Siblings see each other from the first look on and split the mask.
  return gReadings > 0 && share <= kShare && (run.copies == 1 || team < run.width);
}

// Every copy is a fresh process, and copies of one case are siblings. They
// start together once all of them exist.
bool passes(const Case &run) {
  int gate[2];
  if (::pipe(gate) != 0) {
    return false;
  }
  std::fflush(nullptr);
  std::vector<pid_t> children;
  for (int copy = 0; copy < run.copies; ++copy) {
    const pid_t child = ::fork();
    if (child == 0) {
      char none = 0;
      ::close(gate[1]);
      const bool open = ::read(gate[0], &none, 1) == 0;
      std::exit(open && holds(run) ? 0 : 1);
    }
    children.push_back(child);
  }
  ::close(gate[0]);
  ::close(gate[1]);
  bool all = true;
  for (const pid_t child : children) {
    int status = 0;
    all = child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status) &&
          WEXITSTATUS(status) == 0 && all;
  }
  return all;
}

} // namespace

int main() {
  const int cpus = omp_get_num_procs();
  if (cpus < 2) {
    std::puts("one cpu, so there is no team to place");
    return 0;
  }
  const Seconds slow{9.0e-3};
  const Seconds quick{1.0e-4};
  std::vector<Case> cases = {
      {"full team, calls of 9 ms", cpus, slow, 1},
      {"full team, calls of 0.1 ms", cpus, quick, 1},
      {"two siblings, calls of 0.1 ms", cpus, quick, 2},
  };
  if (cpus > 2) {
    cases.push_back({"two threads, calls of 0.1 ms", 2, quick, 1});
  }
  int failed = 0;
  for (const Case &run : cases) {
    if (!passes(run)) {
      std::printf("FAILED: %s\n", run.name);
      ++failed;
    }
  }
  return failed == 0 ? 0 : 1;
}
