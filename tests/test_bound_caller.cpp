// Copyright (c) d-SEAMS developers
// A host that binds its OpenMP team gives every thread a place of its own.
// The library gives the calling thread the cpus of all places, for the threads
// it starts. During a call the caller has to be on its own place: on the cpu
// of one of its workers the two wait for each other at every barrier. After
// the call it has all places again, and linkcell's workers always do.
//
// The runtime reads the binding when a program starts, so the program sets it
// and starts itself again.
#include <neighbours.hpp>
#include <thread_team.hpp>

#include "slab_frames.hpp"

#include <dirent.h>
#include <omp.h>
#include <sched.h>
#include <sys/syscall.h>
#include <unistd.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <thread>
#include <vector>

namespace {

using Cpus = std::set<int>;

// Thread 0 is the calling one.
Cpus maskOf(pid_t thread) {
  cpu_set_t set;
  CPU_ZERO(&set);
  Cpus cpus;
  if (::sched_getaffinity(thread, sizeof(set), &set) == 0) {
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
      if (CPU_ISSET(static_cast<std::size_t>(cpu), &set)) {
        cpus.insert(cpu);
      }
    }
  }
  return cpus;
}

bool setMask(const Cpus &cpus) {
  cpu_set_t set;
  CPU_ZERO(&set);
  for (const int cpu : cpus) {
    CPU_SET(static_cast<std::size_t>(cpu), &set);
  }
  return ::sched_setaffinity(0, sizeof(set), &set) == 0;
}

Cpus placeCpus(int place) {
  std::vector<int> ids(static_cast<std::size_t>(omp_get_place_num_procs(place)));
  omp_get_place_proc_ids(place, ids.data());
  return {ids.begin(), ids.end()};
}

std::string show(const Cpus &cpus) {
  std::string text;
  for (const int cpu : cpus) {
    text += (text.empty() ? "" : ",") + std::to_string(cpu);
  }
  return text.empty() ? "none" : text;
}

int failed = 0;

void expect(const char *what, const Cpus &found, const Cpus &wanted) {
  const bool same = found == wanted;
  std::printf("%s %s: cpus %s\n", same ? "ok" : "FAILED", what, show(found).c_str());
  if (!same) {
    std::printf("  wanted %s\n", show(wanted).c_str());
    ++failed;
  }
}

struct Team {
  std::set<pid_t> threads;
  std::vector<Cpus> masks;
};

Team team() {
  Team seen;
#pragma omp parallel
#pragma omp critical
  {
    seen.threads.insert(static_cast<pid_t>(::syscall(SYS_gettid)));
    seen.masks.push_back(maskOf(0));
  }
  return seen;
}

// Threads outside the team that may run on every place. A worker of the pool
// sets its mask after it has started, so the count is taken until it is full.
int poolOn(const Cpus &all, const std::set<pid_t> &teamThreads, int full) {
  int count = 0;
  const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(20);
  while (count < full && std::chrono::steady_clock::now() < until) {
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
    count = 0;
    DIR *tasks = ::opendir("/proc/self/task");
    while (const dirent *entry = tasks != nullptr ? ::readdir(tasks) : nullptr) {
      const pid_t thread = std::atoi(entry->d_name);
      if (thread > 0 && teamThreads.count(thread) == 0 && maskOf(thread) == all) {
        ++count;
      }
    }
    if (tasks != nullptr) {
      ::closedir(tasks);
    }
  }
  return count;
}

// Starts the program with a team of two and a place for every cpu it may run
// on. A name such as "threads" for the places needs the topology below /sys,
// which a build sandbox may not have.
int startBound() {
  std::string places;
  for (const int cpu : maskOf(0)) {
    places += (places.empty() ? "{" : ",{") + std::to_string(cpu) + "}";
  }
  ::setenv("OMP_NUM_THREADS", "2", 1);
  ::setenv("OMP_PROC_BIND", "close", 1);
  ::setenv("OMP_PLACES", places.c_str(), 1);
  ::execl("/proc/self/exe", "test_bound_caller", "bound", static_cast<char *>(nullptr));
  std::perror("the program does not start again");
  return 1;
}

} // namespace

int main(int argc, char **) {
  if (argc == 1) {
    return startBound();
  }
  const int place = omp_get_place_num();
  if (place < 0) {
    std::puts("the runtime has not bound this thread");
    return 1;
  }
  const int width = omp_get_max_threads();
  const Cpus own = placeCpus(place);
  Cpus all;
  for (int other = 0; other < omp_get_num_places(); ++other) {
    all.merge(placeCpus(other));
  }
  if (width < 2 || own == all) {
    std::printf("team of %d on cpus %s, so no worker has a place of its own\n", width,
                show(all).c_str());
    return 0;
  }

  Team bound;
  for (int call = 0; call < 3; ++call) {
    {
      const seams::PinSession placed;
      expect("caller during a call", maskOf(0), own);
      bound = team();
      std::size_t cpus = 0;
      Cpus together;
      for (const Cpus &mask : bound.masks) {
        cpus += mask.size();
        together.insert(mask.begin(), mask.end());
      }
      if (cpus != together.size()) {
        std::puts("FAILED two threads of the team share a cpu");
        ++failed;
      }
      { const seams::PinSession inner; }
      expect("caller after an inner call", maskOf(0), own);
    }
    expect("caller after the call", maskOf(0), all);
  }

  const auto cloud = seams::frames::iceLattice(8, 8, 8);
  const auto rows = nneigh::kNearestNeighbourList(cloud, 4, 5.0, 1, true);
  if (rows.size() != cloud.pts.size()) {
    std::puts("FAILED the search returned no rows");
    ++failed;
  }
  const int pool = poolOn(all, bound.threads, width);
  std::printf("%s linkcell's pool: %d of %d workers may run on every place\n",
              pool >= width ? "ok" : "FAILED", pool, width);
  failed += pool >= width ? 0 : 1;
  expect("caller after the search", maskOf(0), all);

  // The host moves the caller off its place after the runtime has bound it.
  Cpus moved = all;
  for (const int cpu : own) {
    moved.erase(cpu);
  }
  if (!setMask(moved)) {
    std::puts("FAILED the mask of the caller cannot be set");
    ++failed;
  }
  {
    const seams::PinSession placed;
    expect("moved caller during a call", maskOf(0), moved);
  }
  expect("moved caller after the call", maskOf(0), moved);
  return failed == 0 ? 0 : 1;
}
