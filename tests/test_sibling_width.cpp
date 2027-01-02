// Copyright (c) d-SEAMS developers
// The width of a library call beside other processes. A copy of the program
// that was placed on a slice of the mask takes it from the load on that slice
// alone, and a team that the load narrows does not start threads again in
// every call. The load comes from a /proc/stat that this program writes, so
// the widths do not depend on what else the machine runs.
#include <thread_team.hpp>

#include <dirent.h>
#include <dlfcn.h>
#include <omp.h>
#include <sched.h>
#include <signal.h>
#include <sys/prctl.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <string>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Seconds = std::chrono::duration<double>;

// The machine that the library sees. The cpus outside the slice of this
// process are busy all the time, as its siblings keep them. Other programs
// use as much of the slice as `foreign` cpus give, from its first one on. The
// rest of the slice runs this process alone.
struct Machine {
  cpu_set_t mask{};
  cpu_set_t slice{};
  double foreign = 0.0;
  bool alone = false; // whether the list of processes is empty
  Clock::time_point began = Clock::now();
  std::string stat;
};

Machine gMachine;

void writeStat() {
  const double tick = static_cast<double>(::sysconf(_SC_CLK_TCK));
  std::timespec used{};
  ::clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &used);
  const double own = static_cast<double>(used.tv_sec) + 1.0e-9 * static_cast<double>(used.tv_nsec);
  const double passed = Seconds(Clock::now() - gMachine.began).count();
  gMachine.stat = "cpu 0 0 0 0 0 0 0 0 0 0\n";
  int inSlice = 0;
  for (std::size_t cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
    if (!CPU_ISSET(cpu, &gMachine.mask)) {
      continue;
    }
    double busy = passed;
    if (CPU_ISSET(cpu, &gMachine.slice)) {
      busy = passed * std::clamp(gMachine.foreign - inSlice, 0.0, 1.0) + (inSlice == 0 ? own : 0.0);
      ++inSlice;
    }
    gMachine.stat += "cpu" + std::to_string(cpu) + ' ' +
                     std::to_string(static_cast<long long>(tick * busy)) + " 0 0 0 0 0 0 0 0 0\n";
  }
  gMachine.stat += "procs_running 1\n";
}

std::FILE *openStream(const char *name, const char *mode) {
  static const auto real = reinterpret_cast<std::FILE *(*)(const char *, const char *)>(
      dlsym(RTLD_NEXT, "fopen"));
  if (std::strcmp(name, "/proc/stat") != 0) {
    return real(name, mode);
  }
  writeStat();
  return ::fmemopen(gMachine.stat.data(), gMachine.stat.size(), "r");
}

} // namespace

// The library's calls of these functions resolve to the definitions here. A
// build with 64-bit file offsets calls fopen64.
extern "C" {

std::FILE *plainOpen(const char *name, const char *mode) __asm__("fopen");
std::FILE *plainOpen(const char *name, const char *mode) {
  return openStream(name, mode);
}

std::FILE *largeOpen(const char *name, const char *mode) __asm__("fopen64");
std::FILE *largeOpen(const char *name, const char *mode) {
  return openStream(name, mode);
}

// /proc/sys has no entry that is the number of a process.
DIR *opendir(const char *name) {
  static const auto real = reinterpret_cast<DIR *(*)(const char *)>(dlsym(RTLD_NEXT, "opendir"));
  return real(gMachine.alone && std::strcmp(name, "/proc") == 0 ? "/proc/sys" : name);
}

} // extern "C"

namespace {

struct Case {
  const char *name;
  int copies;
  bool crowded; // whether other programs hold half of the slice
};

// The use of a slice that nobody else holds. The siblings and this much are
// more than half of the mask, and it leaves every cpu of the slice free.
constexpr double kAside = 0.25;

// The first reading of the load counts threads that run now. From the second
// one on, 0.1 s later, it is the time of /proc/stat.
constexpr Seconds kSettled{0.2};
constexpr Seconds kRun{1.0};
// One call can last longer than kRun on a crowded machine.
constexpr int kCalls = 20;

std::vector<int> threads() {
  std::vector<int> ids;
  if (DIR *tasks = ::opendir("/proc/self/task")) {
    while (const dirent *task = ::readdir(tasks)) {
      if (const int id = std::atoi(task->d_name); id > 0) {
        ids.push_back(id);
      }
    }
    ::closedir(tasks);
  }
  std::sort(ids.begin(), ids.end());
  return ids;
}

bool holds(const Case &run) {
  const int all = omp_get_num_procs();
  omp_set_num_threads(all);
  gMachine.alone = run.copies == 1;
  ::sched_getaffinity(0, sizeof(gMachine.mask), &gMachine.mask);
  {
    const seams::PinSession placed;
#pragma omp parallel
    {
      cpu_set_t mine;
      CPU_ZERO(&mine);
      ::sched_getaffinity(0, sizeof(mine), &mine);
#pragma omp critical
      CPU_OR(&gMachine.slice, &gMachine.slice, &mine);
    }
  }
  const int share = CPU_COUNT(&gMachine.slice);
  gMachine.foreign = run.crowded ? (share + 1) / 2 : kAside;

  int calls = 0;
  int full = 0;    // calls as wide as the slice
  int started = 0; // calls after which a thread is there that was not before
  std::atomic<int> workers{0};
  std::vector<int> before = threads();
  const auto began = Clock::now();
  for (Seconds passed{0.0}; passed < kRun || calls < kCalls; passed = Clock::now() - began) {
    int width = 0;
    {
      const seams::FairWidth fair;
      width = omp_get_max_threads();
#pragma omp parallel
      workers.fetch_add(1);
    }
    std::vector<int> after = threads();
    if (passed >= kSettled) {
      ++calls;
      full += width == share ? 1 : 0;
      started += std::includes(before.begin(), before.end(), after.begin(), after.end()) ? 0 : 1;
    }
    before = std::move(after);
  }
  std::printf("%s: %d of %d cpus, %d calls, %d as wide as the slice, %d started threads\n",
              run.name, share, all, calls, full, started);
  if (share != all / run.copies) {
    return false;
  }
  // The width can change with a reading that a time slice fell into, and a
  // wider team starts threads.
  return run.crowded ? 2 * full < calls && 4 * started < calls : 2 * full > calls;
}

// Every copy is a fresh process, and copies of one case are siblings. All but
// the last one only sleep.
bool passes(const Case &run) {
  std::fflush(nullptr);
  std::vector<pid_t> sleepers;
  for (int copy = 1; copy < run.copies; ++copy) {
    const pid_t child = ::fork();
    if (child == 0) {
      ::prctl(PR_SET_PDEATHSIG, SIGKILL);
      while (true) {
        ::pause();
      }
    }
    sleepers.push_back(child);
  }
  const pid_t measured = ::fork();
  if (measured == 0) {
    std::exit(holds(run) ? 0 : 1);
  }
  int status = 0;
  const bool good = measured > 0 && ::waitpid(measured, &status, 0) == measured &&
                    WIFEXITED(status) && WEXITSTATUS(status) == 0;
  for (const pid_t child : sleepers) {
    if (child > 0) {
      ::kill(child, SIGKILL);
      ::waitpid(child, nullptr, 0);
    }
  }
  return good;
}

} // namespace

int main() {
  const int cpus = omp_get_num_procs();
  if (cpus < 4) {
    std::puts("fewer than four cpus, so the slice of a copy has no team to narrow");
    return 77;
  }
  std::vector<Case> cases = {
      {"two siblings, their slices nearly free", 2, false},
      {"one process, others on half of the cpus", 1, true},
  };
  // A region of one thread leaves the workers of the last one alive, so the
  // narrowed team needs two threads.
  if (cpus >= 8) {
    cases.push_back({"two siblings, others on half of the slice", 2, true});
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
