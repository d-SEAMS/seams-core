#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <initializer_list>
#include <mutex>
#include <vector>

// One width for OpenMP and Rayon. OpenMP already follows
// OMP_NUM_THREADS. Linkcell's pool does not, so a process whose
// hardware reports one cpu keeps the neighbour walk on one thread
// even when OpenMP was given several. lc_set_threads is read by the
// next linkcell search.
//
// OMP_PROC_BIND makes the OpenMP runtime pin the calling thread to its
// first place when the library loads, and threads created afterwards, a
// Rayon pool among them, inherit that one cpu. widenAffinity gives the
// caller back the cpus of every place, which the runtime took from the
// launch mask (taskset, numactl, a cgroup cpuset) and OMP_PLACES. It adds
// no cpu outside those places. For the time of a call PinSession puts the
// caller on its own place again, away from its bound workers. A caller the
// runtime did not bind, and a one-thread width, keep their mask. The pool
// is built once and its workers sleep between searches. The OpenMP team is
// not paused: a pause makes the next region pay a wake-up that moves by
// tens of milliseconds.

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif
#ifdef __linux__
#include <sched.h>
#endif
#ifdef __GLIBC__
#include <malloc.h>
#endif

extern "C" void lc_set_threads(int n);
extern "C" int lc_num_threads(void);
extern "C" void lc_set_places(const int *cpus, int n);

namespace seams {

// Once per process, on the first call that may widen. C API callers on
// several threads may arrive here together.
inline void widenAffinity() {
#if defined(__linux__) && defined(SEAMS_HAS_OPENMP)
  static std::mutex lock;
  static bool done = false;
  if (omp_in_parallel() || omp_get_max_threads() < 2 || omp_get_place_num() < 0) {
    return;
  }
  const std::lock_guard<std::mutex> hold(lock);
  if (done) {
    return;
  }
  done = true;
  cpu_set_t mask;
  CPU_ZERO(&mask);
  if (sched_getaffinity(0, sizeof(mask), &mask) != 0) {
    return;
  }
  const int places = omp_get_num_places();
  for (int place = 0; place < places; ++place) {
    const int count = omp_get_place_num_procs(place);
    if (count <= 0) {
      continue;
    }
    std::vector<int> ids(static_cast<std::size_t>(count));
    omp_get_place_proc_ids(place, ids.data());
    for (const int cpu : ids) {
      if (cpu >= 0 && cpu < CPU_SETSIZE) {
        CPU_SET(static_cast<std::size_t>(cpu), &mask);
      }
    }
  }
  sched_setaffinity(0, sizeof(mask), &mask);
#endif
}

// glibc hands the top of the heap back to the kernel past M_TRIM_THRESHOLD
// and serves blocks above M_MMAP_THRESHOLD with fresh mappings. Both start
// low and move with the allocation pattern, so the buffers one call freed
// were faulted in again by the next call, by an amount that changed from
// run to run. glibc has no per-library heap and these settings hold for
// the whole process. SEAMS_MALLOC_TUNE=0 leaves them alone, and so does a
// malloc setting the caller already made through MALLOC_*_ or
// GLIBC_TUNABLES.
inline void tuneHeap() {
#ifdef __GLIBC__
  static const bool tuned = [] {
    const char *opt = std::getenv("SEAMS_MALLOC_TUNE");
    if (opt != nullptr && (std::strcmp(opt, "0") == 0 || std::strcmp(opt, "off") == 0 ||
                           std::strcmp(opt, "no") == 0)) {
      return false;
    }
    for (const char *key : {"MALLOC_TRIM_THRESHOLD_", "MALLOC_MMAP_THRESHOLD_",
                            "MALLOC_TOP_PAD_", "MALLOC_MMAP_MAX_"}) {
      if (std::getenv(key) != nullptr) {
        return false;
      }
    }
    const char *tunables = std::getenv("GLIBC_TUNABLES");
    if (tunables != nullptr && std::strstr(tunables, "glibc.malloc.") != nullptr) {
      return false;
    }
    // 32 MiB is the largest mmap threshold glibc accepts on a 64-bit target.
    const int mmapAt = sizeof(void *) >= 8 ? 32 << 20 : 4 << 20;
    mallopt(M_MMAP_THRESHOLD, mmapAt);
    mallopt(M_TRIM_THRESHOLD, 256 << 20);
    return true;
  }();
  (void)tuned;
#endif
}

inline int teamWidth() {
#ifdef SEAMS_HAS_OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

// The OpenMP width the caller asked for, while a busy machine has
// narrowed the team for this call (FairWidth, or PinSession beside a few
// busy threads); zero otherwise. Defined in one library: an inline copy
// would give libseams and libyodaLib a variable each.
int &askedWidth();

// Rayon width for a team of `team`. Linkcell's pool steals work, so a
// worker the scheduler parks holds up only the job it is on. Narrowed
// with the OpenMP team beside an 8-thread spinner, the 110592-molecule
// k-nearest search ran on two to four workers at half a cpu each and
// took 16 to 36 ms instead of 8 to 18. The
// pool keeps the width asked for; a slice PinSession took for another
// copy of the program is not a narrowing and still applies.
inline int poolWidth(int team) {
#ifdef SEAMS_HAS_OPENMP
  const int asked = askedWidth();
  if (asked > team && team == omp_get_max_threads()) {
    return asked;
  }
#endif
  return team;
}

// Runs `search` on the calling thread while the other OpenMP threads of
// the team sleep on an atomic wait. After a parallel region the
// workers spin in the default wait policy, for milliseconds on cores
// with a slow pause instruction, and a Rayon search started then shares
// every core with a spinning worker. Inside the region they sleep in the
// kernel and the pool has the cores. The team stays alive, so the next
// region does not pay the wake-up of a paused team. A mutex or condition
// variable would throw std::system_error on failure, inside the region.
template <class Search> void withTeamAsleep(int width, Search &&search) {
#ifdef SEAMS_HAS_OPENMP
  if (width < 2 || omp_in_parallel()) {
    search();
    return;
  }
  std::atomic<bool> done{false};
  std::exception_ptr failure;
#pragma omp parallel num_threads(width)
  {
    if (omp_get_thread_num() == 0) {
      try {
        search();
      } catch (...) {
        failure = std::current_exception();
      }
      done.store(true, std::memory_order_release);
      done.notify_all();
    } else {
      done.wait(false, std::memory_order_acquire);
    }
  }
  if (failure) {
    std::rethrow_exception(failure);
  }
#else
  (void)width;
  search();
#endif
}

inline void releaseTeam() {
#ifdef SEAMS_HAS_OPENMP
  omp_pause_resource_all(omp_pause_soft);
#endif
}

// OpenMP work that does not hand the cores to Rayon. Pausing the team
// here parks every worker and the next parallel region pays a wake-up
// that moves by several milliseconds from call to call. Widen the mask
// and freeze the team size, and leave the workers asleep only under
// the passive wait policy.

// True while this thread's outermost PinSession has pinned its team. A
// narrowed team must not pin those workers again onto the caller's cpu.
bool placementHeld();

// Team width for a request of `base` threads from the load other
// processes put on the caller's cpus, or 0 where that load cannot be
// read. For a sibling that a PinSession placed on a slice of the mask,
// those are the cpus of the slice.
// The first look counts their runnable threads. Later looks
// average the cpu time they took over at least 0.1 s, from /proc/stat
// less this process's own cpu time, and reuse the width in between.
// Half the cpus busy or more gives half of base; fewer busy cpus give
// the free ones, never below half of base; none gives base. A width
// probe cannot tell this: workers still spinning from the last region
// answer at once on a contended machine, and the call then waits.
int loadWidth(int base);

// For the caller of a run on its team: how many seconds it took without the waits
// that were far longer than the caller's own work, and how many those took. In such a
// wait two of the threads were on one cpu, beside another process or by themselves:
// one spins at a barrier until its time slice ends, 3 to 4 ms, and the other, for
// which it waits, has no cpu meanwhile. stalled() is true for a quarter of a second
// once these waits have added more than a half to the time of the runs lately. It is
// true twice as long, up to 8 s, when that happens again within such a time. With
// SEAMS_FAIR_WIDTH=0 it stays false.
void noteRun(double worked, double lost);
bool stalled();

// Keeps a call on the calling thread while `small` holds: the OpenMP width
// is one until the scope ends, so no PinSession, FairWidth or region inside
// it starts, places or wakes a team, and poolFor gives linkcell's search one
// thread. For a frame that one thread is done with before a team would be at
// work. Its answer does not depend on the width; its time does: a worker that
// shares a cpu with another process holds the call up for a time slice, 3 to
// 45 ms. Goes before the PinSession or FairWidth of the call. The end of the
// scope gives both runtimes the caller's width back, so a search that sets
// none of its own does not inherit the one thread.
class CallerOnly {
public:
  explicit CallerOnly(bool small) {
#ifdef SEAMS_HAS_OPENMP
    if (small && !omp_in_parallel() && omp_get_max_threads() > 1) {
      width_ = omp_get_max_threads();
      narrowed_ = askedWidth();
      askedWidth() = 0;
      omp_set_num_threads(1);
    }
#else
    (void)small;
#endif
  }
  ~CallerOnly() {
#ifdef SEAMS_HAS_OPENMP
    if (width_ > 1) {
      omp_set_num_threads(width_);
      askedWidth() = narrowed_;
      lc_set_threads(poolWidth(width_));
    }
#endif
  }
  CallerOnly(const CallerOnly &) = delete;
  CallerOnly &operator=(const CallerOnly &) = delete;

private:
#ifdef SEAMS_HAS_OPENMP
  int width_ = 1;
  int narrowed_ = 0;
#endif
};

// Pins the OpenMP team for the enclosing call, then puts every worker's
// affinity back. A host that already chose places (OMP_PROC_BIND,
// OMP_PLACES, GOMP_CPU_AFFINITY, KMP_AFFINITY) keeps its team as bound:
// linkcell's pool gets the cpus of that team, and the caller stays on the
// place the runtime gave it until the call ends. SEAMS_PIN=0 turns every
// other placement off. A caller whose mask is a single cpu is left alone. A
// lone team narrower than the mask is not pinned. When several processes
// share the mask, each keeps a disjoint slice and the team is narrowed to
// that slice. Beside a few busy threads the team narrows to the free cpus
// and is not pinned; when other threads hold half the mask it is left to
// the scheduler and FairWidth. The outermost session calls
// widenAffinity before a load-narrowed width can make it skip, so the
// masks it saves and restores are the widened ones. Placement adds no cpu
// outside the host mask. FairWidth reads the load before the team is
// pinned, and then pins the workers that its regions use. One host thread
// holds the placement at a time;
// a call from another thread meanwhile runs unplaced. With team false only
// linkcell's pool is placed: the plan and its width apply, and no OpenMP
// region runs to pin or restore the workers, for a call that starts no
// OpenMP team.
class PinSession {
public:
  explicit PinSession(bool team = true);
  ~PinSession();
  PinSession(const PinSession &) = delete;
  PinSession &operator=(const PinSession &) = delete;

private:
  friend class FairWidth;
  // The plan and its width apply at once and the workers are pinned by pin(),
  // for a team FairWidth narrows in between.
  struct Later {};
  PinSession(bool team, Later);
  void pin();
  bool outer_ = false;
};

inline void prepareCompute() {
  // Linkcell's pool sleeps on a condvar between searches. Forcing OpenMP
  // passive as well made the next region wake on a spread of tens of
  // milliseconds, which is the slow 8-thread sample. Do not switch the
  // wait policy to active: with another runnable thread that spin sits in
  // the barrier for the whole stall. PinSession places the workers.
  widenAffinity();
  tuneHeap();
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
#endif
}

inline void adoptThreads() {
  // Record the Rayon width and leave the OpenMP team running. Pausing
  // it, or forcing a passive wait, made the next region late by tens of
  // milliseconds. The pool sleeps on its own condvar between searches.
  prepareCompute();
#ifdef SEAMS_HAS_OPENMP
  if (omp_in_parallel()) {
    lc_set_threads(1);
    return;
  }
  int n = omp_get_max_threads();
#else
  int n = 1;
#endif
  if (n < 1) {
    n = 1;
  }
  lc_set_threads(poolWidth(n));
}

// Width the caller asked for. The neighbour and q_l walks are one
// OpenMP team; shrinking that team by the atom count left eight
// requested threads idle on the sizes where the search does scale.
inline int teamFor(int n) {
#ifdef SEAMS_HAS_OPENMP
  (void)n;
  return std::max(1, omp_get_max_threads());
#else
  (void)n;
  return 1;
#endif
}

// teamFor for linkcell's pool, on the width before any narrowing.
inline int poolFor(int n) {
#ifdef SEAMS_HAS_OPENMP
  (void)n;
  return std::max(1, poolWidth(omp_get_max_threads()));
#else
  (void)n;
  return 1;
#endif
}

// Sets the OpenMP width from teamFor for the rest of the scope, then
// puts the caller's width back. An OpenMP-only kernel uses this instead
// of adoptThreads, which would also start the Rayon pool.
struct TeamWidth {
  int saved = 1;
  bool on = false;
#ifdef __linux__
  cpu_set_t oldMask;
#endif
  explicit TeamWidth(int n) {
#ifdef SEAMS_HAS_OPENMP
    if (!omp_in_parallel()) {
      saved = std::max(1, omp_get_max_threads());
      const int want = teamFor(n);
      if (want != saved) {
        omp_set_num_threads(want);
        on = true;
      }
#ifdef __linux__
      // A four-thread team on an eight-core mask still migrates across
      // all eight. Bind it to the first cores the process is allowed,
      // before the workers are created, so they inherit that mask.
      if (want > 0 && want < saved &&
          sched_getaffinity(0, sizeof(oldMask), &oldMask) == 0) {
        // CPU_ISSET and CPU_SET take the cpu number as a size_t.
        std::size_t cpus[256];
        int ncpu = 0;
        for (std::size_t cpu = 0; cpu < CPU_SETSIZE && ncpu < want && ncpu < 256; ++cpu) {
          if (CPU_ISSET(cpu, &oldMask)) {
            cpus[ncpu++] = cpu;
          }
        }
        if (ncpu > 0 && !placementHeld()) {
          // Once per process. Repeating the bind on a call of a few
          // hundred microseconds was the whole gap between four threads
          // requested directly and eight narrowed to four. OpenMP's own
          // bind would put the workers back on the whole allowed set,
          // so it is turned off before the team is created.
          // Thread 0 is the caller and stays on its own mask: a pinned
          // caller hands its one cpu to every OpenMP worker and Rayon
          // thread it creates later, and the next eight-thread region
          // then runs five threads on that cpu. A live PinSession already
          // placed the team; binding again would stack that narrower
          // team on the caller's cpu.
          static int bound = 0;
          static std::mutex boundMu;
          const std::lock_guard<std::mutex> lock(boundMu);
          if (bound != want) {
            setenv("OMP_PROC_BIND", "false", 1);
#pragma omp parallel num_threads(want)
            {
              const int tid = omp_get_thread_num();
              if (tid != 0) {
                cpu_set_t mask;
                CPU_ZERO(&mask);
                CPU_SET(cpus[tid < ncpu ? tid : 0], &mask);
                sched_setaffinity(0, sizeof(mask), &mask);
              }
            }
            bound = want;
          }
        }
      }
#endif
    }
#else
    (void)n;
#endif
  }
  ~TeamWidth() {
#ifdef SEAMS_HAS_OPENMP
    if (on) {
      omp_set_num_threads(saved);
    }
#endif
  }
  TeamWidth(const TeamWidth &) = delete;
  TeamWidth &operator=(const TeamWidth &) = delete;
};

// Team width for one library call on a machine other processes share.
// When their threads hold the cores, a full-width team waits at each fork
// that follows serial work for workers the scheduler has parked, a slice
// at a time, and a call of a few milliseconds grows tenfold. A narrower
// team leaves cores free and does not wait. On Linux the width follows
// the load other processes put on the caller's cpus (loadWidth). Where
// that load cannot be read, one small region at entry, after the
// caller's own gap, takes at most a few hundred microseconds on an idle
// machine, where sleeping workers wake, and milliseconds on a contended
// one. Two slow entries in a row halve the team, down to a quarter of
// the requested width; at most once a second a narrowed team tries
// twice its width again. Results do not depend on the width.
// SEAMS_FAIR_WIDTH=0 keeps the requested width. With `small` the call stays
// on the calling thread (CallerOnly), whatever the load.
struct FairState {
  std::mutex lock;
  int base = 0;
  int granted = 0;
  int slow = 0;
  double tried = 0.0;
};

// One state and one nesting depth per process, defined in one library:
// inline copies gave libseams and libyodaLib one each, and a FairWidth
// nested across the two narrowed the team twice.
FairState &fairState();
int &fairDepth();

// Whether a FairWidth or a PinSession of this thread has prepared the team for
// the regions that follow.
inline bool teamPrepared() { return fairDepth() > 0 || placementHeld(); }

inline bool fairEnabled() {
  static const bool on = [] {
    const char *flag = std::getenv("SEAMS_FAIR_WIDTH");
    return flag == nullptr || std::strcmp(flag, "0") != 0;
  }();
  return on;
}

class FairWidth {
public:
  explicit FairWidth(bool adopt = false, bool small = false)
      : alone_(small), placed_(true, PinSession::Later{}) {
    tuneHeap();
#ifdef SEAMS_HAS_OPENMP
    if (depth()++ == 0 && !omp_in_parallel() && fairEnabled()) {
      choose();
    }
#endif
    placed_.pin();
    if (adopt) {
      adoptThreads();
    }
  }
  ~FairWidth() {
#ifdef SEAMS_HAS_OPENMP
    if (set_) {
      omp_set_num_threads(asked_);
    }
    if (marked_) {
      askedWidth() = 0;
    }
    --depth();
#endif
  }
  FairWidth(const FairWidth &) = delete;
  FairWidth &operator=(const FairWidth &) = delete;

private:
  CallerOnly alone_;
  // Constructed before the constructor body, so the load is read on the cpus
  // of the plan and the workers are pinned at the width the load leaves.
  PinSession placed_;
#ifdef SEAMS_HAS_OPENMP
  static constexpr double kSlowFork = 1.0e-3;
  // A full-width fork that waits out a time slice is a busy machine, not
  // jitter, and halves the team at once. Beside an 8-thread spinner the
  // bound 8-thread probe came back in microseconds one call in two or three
  // while the call itself took 45 to 85 ms, so waiting for two slow probes
  // in a row left a CHILL run at full width for its whole life; at four
  // threads it took 10 ms. Going below half still takes two slow probes:
  // two threads took 18 ms. An idle fork takes tens of microseconds.
  static constexpr double kSliceFork = 2.0e-3;
  static constexpr double kRetry = 1.0;
  int asked_ = 1;
  bool set_ = false;
  bool marked_ = false;

  static int &depth() { return fairDepth(); }

  static double forkSeconds(int width) {
    const double start = omp_get_wtime();
#pragma omp parallel num_threads(width)
    {
      [[maybe_unused]] volatile int touch = omp_get_thread_num();
    }
    return omp_get_wtime() - start;
  }

  void choose() {
    asked_ = std::max(1, omp_get_max_threads());
    if (asked_ < 2) {
      return;
    }
    FairState &state = fairState();
    const std::lock_guard<std::mutex> hold(state.lock);
    if (state.base != asked_) {
      state.base = asked_;
      state.granted = asked_;
      state.slow = 0;
      state.tried = 0.0;
    }
    const int loaded = loadWidth(state.base);
    if (loaded > 0) {
      state.granted = loaded;
    } else {
      // The probe times a fork of the placed team.
      placed_.pin();
      probe(state);
    }
    if (state.granted != asked_) {
      omp_set_num_threads(state.granted);
      set_ = true;
      if (askedWidth() == 0) {
        askedWidth() = asked_;
        marked_ = true;
      }
    }
  }

  static void probe(FairState &state) {
    const int floor = std::max(1, state.base / 4);
    const double now = omp_get_wtime();
    int width = state.granted;
    if (width < state.base && now - state.tried >= kRetry) {
      width = std::min(state.base, 2 * width);
      state.tried = now;
    }
    const double took = forkSeconds(width);
    if (took <= kSlowFork) {
      state.slow = 0;
      state.granted = width;
    } else if (width == state.granted && width > floor &&
               (++state.slow >= 2 || (took > kSliceFork && width == state.base))) {
      state.granted = std::max(floor, width / 2);
      state.slow = 0;
      state.tried = now;
    }
  }
#endif
};

} // namespace seams
