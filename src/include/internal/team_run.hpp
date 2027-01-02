#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "thread_team.hpp"

extern "C" int lc_team_run(std::size_t nstages, const std::size_t *chunks,
                           void (*fn)(void *, std::size_t, std::size_t, std::size_t),
                           void *ctx);

// Stages of chunks in one parallel region. A run claims each chunk once
// and every chunk of a stage returns before the next stage starts.
//
// On a machine the caller has to itself, the region is one OpenMP team with a loop
// per stage, whose spinning workers start each stage at once. A join or barrier
// waits for every thread of the team: beside an eight-thread spinner on eight cpus
// one join of an empty loop took 3 to 11 ms, and a q6 call of 4 ms took 8 to 19 ms
// in the processes whose team met one. So the caller times its waits, and when they
// cost too much the regions run on linkcell's pool for a while (seams::stalled). The
// caller is one of its workers: a chunk is claimed from a counter and a stage closes
// when its last claimed chunk returns, so neither a stage boundary nor the return
// waits for a worker the scheduler has not run, and a worker without a chunk goes to
// sleep. Workers that have gone to sleep start a stage late, and on an idle machine
// the q6 call took 3.1 ms on them instead of 2.3.
namespace seams::team {

// Workers a run started now may use. The `worker` index a run passes is
// below it, so it sizes per-worker scratch. Linkcell's team is the pool
// run() selects with lc_set_threads(poolFor(0)), so it is never wider
// than poolFor(0); asking lc_team_width would start that pool on a
// machine where the run stays on OpenMP.
inline int width() {
#ifdef SEAMS_HAS_OPENMP
  if (omp_in_parallel()) {
    return 1;
  }
#endif
  return std::max(teamWidth(), poolFor(0));
}

// Whether a run started now goes to linkcell's pool, after a stall of the team.
inline bool pooled() { return width() > 1 && stalled(); }

// The placement of a call whose parallel loops are all runs. It starts no region
// when they go to linkcell's pool.
struct Session : PinSession {
  Session() : PinSession(!pooled()) {}
};

// The caller's time in a run on its team: its own chunks at each stage, and then its
// wait for the team. A wait of more than a millisecond, and more than twice the time
// of the chunks before it, is lost.
class Wait {
public:
  Wait() : from_(Clock::now()), start_(from_), begin_(from_) {}
  ~Wait() { noteRun(seconds(start_ - from_ - lost_), seconds(lost_)); }
  Wait(const Wait &) = delete;
  Wait &operator=(const Wait &) = delete;

  // A wait without a chunk before it.
  void start() { start_ = begin_ = Clock::now(); }
  // The chunks are done.
  void begin() { begin_ = Clock::now(); }
  // The team is there, and the next stage starts.
  void end() {
    const auto now = Clock::now();
    const auto waited = now - begin_;
    if (waited > std::chrono::milliseconds(1) && waited > 2 * (begin_ - start_)) {
      lost_ += waited;
    }
    start_ = now;
  }

private:
  using Clock = std::chrono::steady_clock;
  static double seconds(Clock::duration time) {
    return std::chrono::duration<double>(time).count();
  }

  Clock::time_point from_, start_, begin_;
  Clock::duration lost_{};
};

// Runs a search that has threads of its own between two runs. The workers of an
// OpenMP team would spin on its cores, so they sleep for the time of the search.
// One that wakes up can find its cpu taken.
template <class Search> void search(Search &&fn) {
  if (std::min(width(), teamWidth()) < 2 || stalled()) {
    fn();
    return;
  }
  Wait wait;
  withTeamAsleep(teamWidth(), [&] {
    fn();
    wait.start();
  });
  wait.end();
}

// Chunks per stage for `width` workers: one per OpenMP thread on a
// machine the caller has to itself, so each thread keeps one share as the
// original loops did, and two per worker while other processes crowd the
// cpus, so a worker the scheduler parks holds up a smaller share. The
// OpenMP team can be narrower than `width`, which also covers linkcell's
// pool: eight chunks on a team narrowed to seven gave one thread two, and
// the 110592-molecule cutoff list took 2.8 ms instead of 1.5.
inline int parts(int width) {
  if (width <= 1) {
    return 1;
  }
  return pooled() ? 2 * width : std::max(1, std::min(width, teamWidth()));
}

namespace detail {

// The handler runs inside the region or a pool worker and cannot throw:
// the first failure claims the slot with an atomic exchange, not a lock.
template <class F> struct Call {
  F *fn;
  std::atomic<bool> failed{false};
  std::exception_ptr failure;

  void one(std::size_t stage, std::size_t chunk, std::size_t worker) noexcept {
    if (failed.load(std::memory_order_relaxed)) {
      return;
    }
    try {
      (*fn)(stage, chunk, static_cast<int>(worker));
    } catch (...) {
      if (!failed.exchange(true, std::memory_order_acq_rel)) {
        failure = std::current_exception();
      }
    }
  }

  static void trampoline(void *ctx, std::size_t stage, std::size_t chunk,
                         std::size_t worker) noexcept {
    static_cast<Call *>(ctx)->one(stage, chunk, worker);
  }
};

template <class C> void ompRun(const std::vector<std::size_t> &sizes, C &call) {
  std::size_t most = 0;
  for (const std::size_t n : sizes) {
    most = std::max(most, n);
  }
#ifdef SEAMS_HAS_OPENMP
  // The whole team, also for a stage with fewer chunks than it has threads:
  // GNU's runtime ends the workers that a narrower region does not need, and
  // the next region starts them again with the affinity of the caller, which
  // is one cpu while a PinSession places the team.
  const int threads = omp_in_parallel() || most < 2 ? 1 : omp_get_max_threads();
  if (threads > 1) {
    Wait wait;
#pragma omp parallel num_threads(threads)
    {
      const std::size_t worker = static_cast<std::size_t>(omp_get_thread_num());
      for (std::size_t s = 0; s < sizes.size(); ++s) {
        const long long count = static_cast<long long>(sizes[s]);
        // Each thread takes one contiguous run of chunks. The last stage
        // ends with the region.
#pragma omp for schedule(static) nowait
        for (long long c = 0; c < count; ++c) {
          call.one(s, static_cast<std::size_t>(c), worker);
        }
        if (worker == 0) {
          wait.begin();
        }
        if (s + 1 < sizes.size()) {
#pragma omp barrier
          if (worker == 0) {
            wait.end();
          }
        }
      }
    }
    wait.end();
    return;
  }
#endif
  for (std::size_t s = 0; s < sizes.size(); ++s) {
    for (std::size_t c = 0; c < sizes[s]; ++c) {
      call.one(s, c, 0);
    }
  }
}

} // namespace detail

// Calls fn(stage, chunk, worker) once for every chunk of every stage.
// Every chunk of a stage returns before any chunk of the next starts.
// The first exception is rethrown once the region ends; chunks not yet
// started when it was thrown are skipped.
template <class F> void run(const std::vector<std::size_t> &sizes, F &&fn) {
  if (sizes.empty()) {
    return;
  }
  detail::Call<std::remove_reference_t<F>> call;
  call.fn = &fn;
  // One chunk in each stage needs no worker, and no look at other processes.
  const bool alone = std::all_of(sizes.begin(), sizes.end(), [](std::size_t n) { return n < 2; });
  if (!alone && pooled()) {
    lc_set_threads(poolFor(0));
    if (lc_team_run(sizes.size(), sizes.data(), &decltype(call)::trampoline, &call) != 0) {
      throw std::runtime_error("linkcell team run failed");
    }
  } else {
    detail::ompRun(sizes, call);
  }
  if (call.failure) {
    std::rethrow_exception(call.failure);
  }
}

template <class F> void run(std::initializer_list<std::size_t> chunks, F &&fn) {
  run(std::vector<std::size_t>(chunks), std::forward<F>(fn));
}

// Chunks of `grain` items covering 0..n.
inline std::size_t chunksOf(std::size_t n, std::size_t grain) {
  return grain == 0 ? 0 : (n + grain - 1) / grain;
}

// Items in each chunk, about `grain`, for stages over 0..n. The chunk
// count is rounded up to a multiple of the workers a run starts now, so
// each takes the same number of equal chunks.
inline std::size_t evenChunk(std::size_t n, std::size_t grain) {
  std::size_t count = chunksOf(n, std::max<std::size_t>(1, grain));
  if (count < 2) {
    return n;
  }
  const int most = width();
  const auto workers =
      static_cast<std::size_t>(pooled() ? most : std::max(1, std::min(most, teamWidth())));
  if (workers > 1) {
    count = std::min(n, (count + workers - 1) / workers * workers);
  }
  return chunksOf(n, count);
}

// 0..n in even chunks of about `grain`, for the stages of one run.
struct Chunks {
  std::size_t all, step;

  Chunks(std::size_t n, std::size_t grain) : all(n), step(evenChunk(n, grain)) {}

  // For a frame that is large enough for the team: each worker gets the same
  // number of chunks, one at least, and no chunk is much longer than `most`. A kernel
  // that takes blocks of items side by side wants long ones.
  static Chunks forTeam(std::size_t n, std::size_t most) { return {n, std::min(most, n / 2)}; }

  std::size_t count() const { return chunksOf(all, step); }

  // Where a chunk starts and where it ends.
  std::size_t begin(std::size_t chunk) const { return chunk * step; }
  std::size_t end(std::size_t chunk) const { return std::min(all, begin(chunk) + step); }
};

// One stage over 0..n in even chunks: fn(begin, end, worker).
template <class F> void forRange(std::size_t n, std::size_t grain, F &&fn) {
  const Chunks chunks(n, grain);
  run({chunks.count()}, [&](std::size_t, std::size_t chunk, int worker) {
    fn(chunks.begin(chunk), chunks.end(chunk), worker);
  });
}

// fn(i) for each i below n, in even chunks of about `grain`.
template <class F> void forEach(std::size_t n, std::size_t grain, F &&fn) {
  forRange(n, grain, [&](std::size_t begin, std::size_t end, int) {
    for (std::size_t i = begin; i < end; ++i) {
      fn(i);
    }
  });
}

} // namespace seams::team
