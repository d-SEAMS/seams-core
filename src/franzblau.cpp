//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iterator>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <new>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <franzblau.hpp>
#include <par_team.hpp>
#include <region_errors.hpp>
#include <ring_count.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

void countSourceShell2(const std::size_t *rowFirst, const int *cols, int nVertices,
                       int src, int maxDepth, int maxLvl, int minSize, int cap,
                       std::vector<int> *hist, int epoch);
int countFourShell(const std::vector<int> &L2, const std::uint64_t *shellArms,
                   const std::uint64_t *shellAdj, int lwords);

namespace {

std::atomic<std::uint64_t> gPrimCycles{0};
thread_local bool gTimePrimitive = false;
thread_local double gTscPerMs = 0;

// Ring enumeration wants about 80 sources per thread, and a team is
// not started until those sources fill every worker. A few hundred
// changed vertices are still a serial update: the fork costs more
// than the search. This is not teamFor, which keeps the requested
// width whatever the frame size.
int sourceTeam(int sources) {
#ifdef SEAMS_HAS_OPENMP
  if (omp_in_parallel()) {
    return 1;
  }
  const int team = std::max(1, omp_get_max_threads());
  if (sources < team * seams::solo::ringShare) {
    return 1;
  }
  const int fit = sources / seams::solo::ringShare;
  return fit < team ? fit : team;
#else
  (void)sources;
  return 1;
#endif
}

// Profiling ticks: TSC cycles on x86, steady-clock nanoseconds elsewhere.
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_X64) || defined(_M_IX86))
#include <intrin.h>
#endif
std::uint64_t readTsc() {
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_X64) || defined(_M_IX86))
  return __rdtsc();
#elif defined(__x86_64__) || defined(__i386__)
  unsigned lo = 0;
  unsigned hi = 0;
  __asm__ volatile("rdtsc" : "=a"(lo), "=d"(hi));
  return (static_cast<std::uint64_t>(hi) << 32) | lo;
#else
  return static_cast<std::uint64_t>(
      std::chrono::duration_cast<std::chrono::nanoseconds>(
          std::chrono::steady_clock::now().time_since_epoch())
          .count());
#endif
}

struct RingSplitTimes {
  double balls_ms = 0;
  double enumerate_ms = 0;
  double merge_ms = 0;
  double adj_ms = 0;
  double ball_count_ms = 0;
  double ball_fill_ms = 0;
};

// One search per thread. Concurrent callers (domain shares, the cage
// fuzzer) used to race on these process globals. OpenMP workers copy
// the calling thread's flags at the start of a team; the timing slots
// stay on the thread that lastRingSearchSplit reads.
thread_local RingSplitTimes gRingSplit;
thread_local int gUsedBalls = 0;
thread_local double *gSourceWorkPtr = nullptr;
struct alignas(64) PhaseSlot {
  double levels = 0;
  double paths = 0;
  double pairs = 0;
  double sort = 0;
};
thread_local PhaseSlot gPhase[64];
thread_local bool gProfile = false;
thread_local double gProfLevels = 0;
thread_local double gProfPaths = 0;
thread_local double gProfPairs = 0;
thread_local double gProfTestMs = 0;
thread_local double gProfOdd = 0;
thread_local long long gProfPathPairs = 0;
thread_local long long gProfTestN = 0;
thread_local long long gProfOddPairs = 0;
thread_local long long gProfSumP = 0;
thread_local int gProfMaxP = 0;
thread_local long long gProfLp3 = 0;
thread_local long long gProfLp4 = 0;
thread_local long long gOpen2 = 0;

#ifdef SEAMS_HAS_OPENMP
// Workers in a ring-search team read the calling thread's flags. Each
// has its own thread_local copy, so the team copies them on entry.
static void adoptSearchFlags(bool profile, bool timePrimitive, double *sourceWork) {
  gProfile = profile;
  gTimePrimitive = timePrimitive;
  gSourceWorkPtr = sourceWork;
}
#endif

double millisSince(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start)
      .count();
}

/**
 * @brief Graph rows packed back to back: row u is cols[first[u]] up to
 *  cols[first[u + 1]]. Two allocations for the whole graph, where a vector
 *  per row costs one each to build and to free on the calling thread.
 */
struct PackedRows {
  std::vector<std::size_t> first;
  std::vector<int> cols;

  struct Row {
    const int *b;
    const int *e;
    const int *begin() const { return b; }
    const int *end() const { return e; }
  };

  Row operator[](std::size_t u) const {
    return {cols.data() + first[u], cols.data() + first[u + 1]};
  }
  std::size_t size() const { return first.empty() ? 0 : first.size() - 1; }
};

/**
 * @brief Sorted (vertex, distance) pairs within a fixed radius of each vertex.
 * @details One bounded breadth-first sweep per vertex for the whole ring
 *  search, cleared by walking what each sweep touched. Every shortcut question
 *  the primitivity test asks is then a sorted lookup, in place of a fresh
 *  sweep per candidate ring.
 */
struct BoundedBalls {
  // One packed table for every ball. off[v] is the first pair of vertex v
  // and off[v + 1] is the end. A vector per vertex was one allocation each.
  std::vector<int> off;
  std::vector<std::pair<int, int>> cols;

  void clear() {
    off.clear();
    cols.clear();
  }

  template <typename Graph>
  void appendBall(int v, const Graph &adjacency, int radius,
                  std::vector<int> &dist, std::vector<int> &touched,
                  std::vector<int> &frontier, std::vector<int> &next,
                  std::vector<std::pair<int, int>> &out) const {
    const int nVertices = static_cast<int>(adjacency.size());
    for (const int w : touched) {
      dist[static_cast<std::size_t>(w)] = -1;
    }
    touched.clear();
    dist[static_cast<std::size_t>(v)] = 0;
    touched.push_back(v);
    frontier.assign(1, v);
    for (int depth = 1; depth <= radius && !frontier.empty(); depth++) {
      next.clear();
      for (const int u : frontier) {
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w >= 0 && w < nVertices && dist[static_cast<std::size_t>(w)] == -1) {
            dist[static_cast<std::size_t>(w)] = depth;
            touched.push_back(w);
            next.push_back(w);
          }
        }
      }
      frontier.swap(next);
    }
    const auto begin = out.size();
    for (const int w : touched) {
      if (w != v) {
        out.emplace_back(w, dist[static_cast<std::size_t>(w)]);
      }
    }
    std::sort(out.begin() + static_cast<std::ptrdiff_t>(begin), out.end());
  }

  template <typename Graph> void fillAll(const Graph &adjacency, int radius) {
    std::vector<int> all(adjacency.size());
    std::iota(all.begin(), all.end(), 0);
    fillList(adjacency, radius, all);
  }

  // Same sweep as fillList. clear() keeps the column capacity, so a
  // later frame of the same size does not allocate the table again.
  template <typename Graph> void refillAll(const Graph &adjacency, int radius) {
    fillAll(adjacency, radius);
  }

  template <typename Graph>
  void fillList(const Graph &adjacency, int radius,
                const std::vector<int> &which) {
    const int nVertices = static_cast<int>(adjacency.size());
    const int nWhich = static_cast<int>(which.size());
    off.assign(static_cast<std::size_t>(nVertices) + 1, 0);
    cols.clear();
    if (nWhich == 0) {
      return;
    }
#ifdef SEAMS_HAS_OPENMP
    // Below this size the team costs more than the ball. 1000 molecules
    // on eight threads was the cell that lost to a serial ring code.
    const bool parallel = static_cast<int>(adjacency.size()) >= 2048 &&
                          !omp_in_parallel() && omp_get_max_threads() > 1;
#else
    const bool parallel = false;
#endif
    // Cells are contiguous runs of the vertex list. The run length is the
    // widest neighbour row, which is the coordination of the link-cell list.
    const auto countStart = std::chrono::steady_clock::now();
    int cell = 1;
    for (int v = 0; v < nVertices; v++) {
      int degree = 0;
      for (const int neighbour : adjacency[static_cast<std::size_t>(v)]) {
        (void)neighbour;
        ++degree;
      }
      if (degree > cell) {
        cell = degree;
      }
    }
    const int nCells = (nWhich + cell - 1) / cell;
    // One breadth-first walk per source. The previous count pass repeated
    // that walk so the table could be sized, and on one thread per rank
    // the second walk was pure overhead.
    struct Bag {
      std::vector<int> vert;
      std::vector<int> span;
      std::vector<std::pair<int, int>> items;
    };
    int nThreads = 1;
#ifdef SEAMS_HAS_OPENMP
    if (parallel) {
      nThreads = seams::teamFor(nWhich);
    }
#endif
    std::vector<Bag> bags(static_cast<std::size_t>(nThreads));
    seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (parallel && nThreads > 1) num_threads(nThreads)
#endif
    {
      int tid = 0;
#ifdef SEAMS_HAS_OPENMP
      tid = omp_get_thread_num();
#endif
      auto &bag = bags[static_cast<std::size_t>(tid)];
      std::vector<int> dist;
      std::vector<int> touched;
      std::vector<int> frontier;
      std::vector<int> next;
      errors.run([&] { dist.assign(static_cast<std::size_t>(nVertices), -1); });
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
      for (int c = 0; c < nCells; c++) {
        errors.run([&] {
          const int lo = c * cell;
          const int hi = std::min(nWhich, lo + cell);
          for (int k = lo; k < hi; k++) {
            const int v = which[static_cast<std::size_t>(k)];
            bag.span.push_back(static_cast<int>(bag.items.size()));
            appendBall(v, adjacency, radius, dist, touched, frontier, next, bag.items);
            bag.vert.push_back(v);
          }
        });
      }
      errors.run([&] { bag.span.push_back(static_cast<int>(bag.items.size())); });
    }
    errors.rethrow();
    std::vector<int> width(static_cast<std::size_t>(nVertices), 0);
    int total = 0;
    for (const auto &bag : bags) {
      for (std::size_t k = 0; k < bag.vert.size(); k++) {
        const int nItem = bag.span[k + 1] - bag.span[k];
        width[static_cast<std::size_t>(bag.vert[k])] = nItem;
        total += nItem;
      }
    }
    gRingSplit.ball_count_ms = millisSince(countStart);
    const auto fillStart = std::chrono::steady_clock::now();
    std::vector<int> scan(static_cast<std::size_t>(nVertices), 0);
    for (int v = 0; v < nVertices; v++) {
      scan[static_cast<std::size_t>(v)] = width[static_cast<std::size_t>(v)];
    }
    seams::exclusiveScan(scan);
    for (int v = 0; v < nVertices; v++) {
      off[static_cast<std::size_t>(v)] = scan[static_cast<std::size_t>(v)];
    }
    off[static_cast<std::size_t>(nVertices)] = total;
    cols.resize(static_cast<std::size_t>(total));
    for (const auto &bag : bags) {
      for (std::size_t k = 0; k < bag.vert.size(); k++) {
        const int v = bag.vert[k];
        const int nItem = bag.span[k + 1] - bag.span[k];
        if (nItem <= 0) {
          continue;
        }
        std::copy(bag.items.begin() + bag.span[k], bag.items.begin() + bag.span[k] + nItem,
                  cols.begin() + static_cast<std::ptrdiff_t>(off[static_cast<std::size_t>(v)]));
      }
    }
    gRingSplit.ball_fill_ms = millisSince(fillStart);
    gRingSplit.balls_ms = gRingSplit.ball_count_ms + gRingSplit.ball_fill_ms;
  }

  // Balls that can change are those of vertices within `radius` of a
  // changed endpoint, in the union of the two frames' graphs. Unchanged
  // rows are identical, so the union is walked as the new row everywhere
  // and the old row as well on a changed vertex.
  template <typename Graph>
  int refreshNear(const Graph &oldAdj, const Graph &newAdj,
                  const std::vector<int> &changed, int radius) {
    const int nVertices = static_cast<int>(newAdj.size());
    if (static_cast<int>(off.size()) != nVertices + 1) {
      refillAll(newAdj, radius);
      return nVertices;
    }
    std::vector<char> isChanged(static_cast<std::size_t>(nVertices), 0);
    std::vector<int> dist(static_cast<std::size_t>(nVertices), -1);
    std::vector<int> frontier, next, affected;
    for (const int v : changed) {
      if (v >= 0 && v < nVertices && dist[static_cast<std::size_t>(v)] == -1) {
        dist[static_cast<std::size_t>(v)] = 0;
        frontier.push_back(v);
        affected.push_back(v);
        isChanged[static_cast<std::size_t>(v)] = 1;
      }
    }
    for (int depth = 1; depth <= radius && !frontier.empty(); depth++) {
      next.clear();
      for (const int u : frontier) {
        if (isChanged[static_cast<std::size_t>(u)]) {
          for (const int w : oldAdj[static_cast<std::size_t>(u)]) {
            if (w >= 0 && w < nVertices && dist[static_cast<std::size_t>(w)] == -1) {
              dist[static_cast<std::size_t>(w)] = depth;
              affected.push_back(w);
              next.push_back(w);
            }
          }
        }
        for (const int w : newAdj[static_cast<std::size_t>(u)]) {
          if (w >= 0 && w < nVertices && dist[static_cast<std::size_t>(w)] == -1) {
            dist[static_cast<std::size_t>(w)] = depth;
            affected.push_back(w);
            next.push_back(w);
          }
        }
      }
      frontier.swap(next);
    }
    std::vector<int> scratchDist(static_cast<std::size_t>(nVertices), -1);
    std::vector<int> touched, fr, nxt;
    std::vector<std::pair<int, int>> repl;
    std::vector<int> replAt(static_cast<std::size_t>(nVertices), -1);
    std::vector<int> replN(static_cast<std::size_t>(nVertices), 0);
    for (const int v : affected) {
      replAt[static_cast<std::size_t>(v)] = static_cast<int>(repl.size());
      const auto before = repl.size();
      appendBall(v, newAdj, radius, scratchDist, touched, fr, nxt, repl);
      replN[static_cast<std::size_t>(v)] =
          static_cast<int>(repl.size() - before);
    }
    std::vector<std::pair<int, int>> neu;
    neu.reserve(cols.size());
    std::vector<int> newOff(static_cast<std::size_t>(nVertices) + 1, 0);
    for (int v = 0; v < nVertices; v++) {
      newOff[static_cast<std::size_t>(v)] = static_cast<int>(neu.size());
      if (replAt[static_cast<std::size_t>(v)] >= 0) {
        const int b = replAt[static_cast<std::size_t>(v)];
        const int n = replN[static_cast<std::size_t>(v)];
        neu.insert(neu.end(), repl.begin() + b, repl.begin() + b + n);
      } else {
        neu.insert(neu.end(),
                   cols.begin() + off[static_cast<std::size_t>(v)],
                   cols.begin() + off[static_cast<std::size_t>(v + 1)]);
      }
    }
    newOff[static_cast<std::size_t>(nVertices)] = static_cast<int>(neu.size());
    cols.swap(neu);
    off.swap(newOff);
    return static_cast<int>(affected.size());
  }

  //! True when some vertex lies in both radius-2 balls, so dist(u, v) <= 4.
  bool within4(int u, int v) const {
    if (off.empty() || u < 0 || v < 0 || u + 1 >= static_cast<int>(off.size()) ||
        v + 1 >= static_cast<int>(off.size())) {
      return false;
    }
    auto a = cols.begin() + off[static_cast<std::size_t>(u)];
    auto ae = cols.begin() + off[static_cast<std::size_t>(u) + 1];
    auto b = cols.begin() + off[static_cast<std::size_t>(v)];
    auto be = cols.begin() + off[static_cast<std::size_t>(v) + 1];
    while (a != ae && b != be) {
      if (a->first == b->first) {
        return true;
      }
      if (a->first < b->first) {
        ++a;
      } else {
        ++b;
      }
    }
    return false;
  }

  //! Graph distance from v to w when within the radius, else a large sentinel
  int dist(int v, int w) const {
    if (off.empty() || v < 0 || v + 1 >= static_cast<int>(off.size())) {
      return 1 << 20;
    }
    const auto b = cols.begin() + off[static_cast<std::size_t>(v)];
    const auto e = cols.begin() + off[static_cast<std::size_t>(v + 1)];
    const auto it = std::lower_bound(b, e, std::make_pair(w, 0));
    if (it != e && it->first == w) {
      return it->second;
    }
    return 1 << 20;
  }
};

//! Bounded breadth-first levels from src, scratch reused across sources
template <typename Graph>
void levelsFrom(const Graph &adjacency, int src, int maxLvl, int minVertex,
                std::vector<int> &lvl, std::vector<int> &touched,
                std::vector<int> &frontier, std::vector<int> &next) {
  for (const int w : touched) {
    lvl[static_cast<std::size_t>(w)] = -1;
  }
  touched.clear();
  lvl[static_cast<std::size_t>(src)] = 0;
  touched.push_back(src);
  frontier.assign(1, src);
  for (int depth = 1; depth <= maxLvl && !frontier.empty(); depth++) {
    next.clear();
    for (const int u : frontier) {
      for (const int w : adjacency[static_cast<std::size_t>(u)]) {
        // A shortcut may pass through a vertex that is not on the ring,
        // including one whose index is below the source. The walk has to
        // see it. A ring that actually contains such a vertex is dropped
        // later, because its lowest member is not this source.
        if (w >= minVertex && w < static_cast<int>(lvl.size()) && lvl[static_cast<std::size_t>(w)] == -1) {
          lvl[static_cast<std::size_t>(w)] = depth;
          touched.push_back(w);
          next.push_back(w);
        }
      }
    }
    frontier.swap(next);
  }
}

/**
 * @brief Open-addressed ball of radius at most 4, with an occupancy bitset.
 * @details A primitive test on a cycle of length at most 10 asks only
 *  whether the distance is strictly less than the ring distance, and that
 *  distance is at most floor(k/2)-1. Pairs closer than 4 are still answered
 *  from the adjacency rows. Farther pairs probe this table. The occupancy
 *  word is tested before the key, so a miss does not read the slot.
 */
struct BitBalls {
  int radius = 1;
  std::vector<uint32_t> off;
  std::vector<uint32_t> mask;
  std::vector<int> keys;
  std::vector<uint8_t> dists;
  std::vector<uint64_t> occ;
  // Four occupancy words per vertex. A miss is one bit test.
  std::vector<uint64_t> bloom;

  void clear() {
    off.clear();
    mask.clear();
    keys.clear();
    dists.clear();
    occ.clear();
    bloom.clear();
  }

  bool maybe(int u, int v) const {
    const uint32_t h1 = static_cast<uint32_t>(v) * 0x9E3779B1u;
    const uint32_t h2 = static_cast<uint32_t>(v) * 0x85EBCA77u;
    const uint64_t *w = bloom.data() + static_cast<std::size_t>(u) * 4u;
    const bool a = ((w[(h1 >> 6) & 3u] >> (h1 & 63u)) & 1ull) != 0ull;
    const bool b = ((w[(h2 >> 6) & 3u] >> (h2 & 63u)) & 1ull) != 0ull;
    return a && b;
  }

  int lookup(int u, int v) const {
    if (off.empty() || u < 0 || u + 1 >= static_cast<int>(off.size())) {
      return 1 << 20;
    }
    const uint32_t begin = off[static_cast<std::size_t>(u)];
    const uint32_t end = off[static_cast<std::size_t>(u) + 1];
    if (begin == end || !maybe(u, v)) {
      return radius + 1;
    }
    const uint32_t m = mask[static_cast<std::size_t>(u)];
    uint32_t slot = (static_cast<uint32_t>(v) * 0x9E3779B1u) & m;
    for (uint32_t nprobe = 0; nprobe <= m; ++nprobe) {
      const uint32_t at = begin + slot;
      const uint32_t bit = at & 63u;
      if (((occ[at >> 6] >> bit) & 1ull) == 0ull) {
        return radius + 1;
      }
      if (keys[at] == v) {
        return dists[at];
      }
      slot = (slot + 1u) & m;
    }
    return radius + 1;
  }

  template <typename Graph>
  void fill(const Graph &adjacency, int rad, const std::vector<int> &which) {
    radius = rad;
    const int nVertices = static_cast<int>(adjacency.size());
    off.assign(static_cast<std::size_t>(nVertices) + 1, 0);
    mask.assign(static_cast<std::size_t>(nVertices), 0);
    bloom.assign(static_cast<std::size_t>(nVertices) * 4u, 0ull);
    std::vector<uint32_t> slots(static_cast<std::size_t>(nVertices), 0);
    std::vector<char> wanted(static_cast<std::size_t>(nVertices), 0);
    for (const int v : which) {
      if (v >= 0 && v < nVertices) {
        wanted[static_cast<std::size_t>(v)] = 1;
      }
    }
    // One breadth-first walk records every pair. A second walk was the
    // cost that lost to the sorted table at eight threads and depth 8.
    struct Rec {
      int v;
      int w;
      uint8_t d;
    };
#ifdef SEAMS_HAS_OPENMP
    const bool parallel = nVertices >= 2048 && !omp_in_parallel() &&
                          omp_get_max_threads() > 1;
    const int nthreads = parallel ? omp_get_max_threads() : 1;
#else
    const bool parallel = false;
    const int nthreads = 1;
#endif
    std::vector<std::vector<Rec>> bags(static_cast<std::size_t>(nthreads));
    seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (parallel)
#endif
    {
#ifdef SEAMS_HAS_OPENMP
      const int tid = parallel ? omp_get_thread_num() : 0;
#else
      const int tid = 0;
#endif
      auto &bag = bags[static_cast<std::size_t>(tid)];
      std::vector<int> dist;
      std::vector<int> touched, frontier, next;
      errors.run([&] { dist.assign(static_cast<std::size_t>(nVertices), -1); });
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
      for (int v = 0; v < nVertices; v++) {
        errors.run([&] {
          if (!wanted[static_cast<std::size_t>(v)]) {
            return;
          }
          for (const int w : touched) {
            dist[static_cast<std::size_t>(w)] = -1;
          }
          touched.clear();
          dist[static_cast<std::size_t>(v)] = 0;
          touched.push_back(v);
          frontier.assign(1, v);
          for (int depth = 1; depth <= rad && !frontier.empty(); depth++) {
            next.clear();
            for (const int u : frontier) {
              for (const int w : adjacency[u]) {
                if (w >= 0 && w < nVertices && dist[static_cast<std::size_t>(w)] == -1) {
                  dist[static_cast<std::size_t>(w)] = depth;
                  touched.push_back(w);
                  next.push_back(w);
                }
              }
            }
            frontier.swap(next);
          }
          const auto n = static_cast<uint32_t>(touched.size() > 0 ? touched.size() - 1 : 0);
          uint32_t size = 0;
          if (n != 0) {
            size = 64;
            while (size < n * 2u) {
              size <<= 1u;
            }
          }
          slots[static_cast<std::size_t>(v)] = size;
          for (const int w : touched) {
            if (w != v) {
              bag.push_back(Rec{v, w, static_cast<uint8_t>(dist[static_cast<std::size_t>(w)])});
            }
          }
        });
      }
    }
    errors.rethrow();
    off[0] = 0;
    for (int v = 0; v < nVertices; v++) {
      mask[static_cast<std::size_t>(v)] =
          slots[static_cast<std::size_t>(v)] == 0 ? 0u : slots[static_cast<std::size_t>(v)] - 1u;
      off[static_cast<std::size_t>(v) + 1] = off[static_cast<std::size_t>(v)] + slots[static_cast<std::size_t>(v)];
    }
    const uint32_t total = off[static_cast<std::size_t>(nVertices)];
    keys.assign(total, -1);
    dists.assign(total, 0);
    occ.assign((static_cast<std::size_t>(total) + 63u) / 64u, 0ull);
    // Static slices own disjoint vertices, and each table length is a
    // multiple of 64, so occupancy words do not overlap.
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (parallel)
#endif
    for (int t = 0; t < nthreads; t++) {
      for (const Rec &rec : bags[static_cast<std::size_t>(t)]) {
        const uint32_t begin = off[static_cast<std::size_t>(rec.v)];
        const uint32_t m = mask[static_cast<std::size_t>(rec.v)];
        uint64_t *bloomv = bloom.data() + static_cast<std::size_t>(rec.v) * 4u;
        const uint32_t h1 = static_cast<uint32_t>(rec.w) * 0x9E3779B1u;
        const uint32_t h2 = static_cast<uint32_t>(rec.w) * 0x85EBCA77u;
        bloomv[(h1 >> 6) & 3u] |= 1ull << (h1 & 63u);
        bloomv[(h2 >> 6) & 3u] |= 1ull << (h2 & 63u);
        uint32_t slot = h1 & m;
        for (;;) {
          const uint32_t at = begin + slot;
          if (keys[at] < 0) {
            keys[at] = rec.w;
            dists[at] = rec.d;
            occ[at >> 6] |= 1ull << (at & 63u);
            break;
          }
          slot = (slot + 1u) & m;
        }
      }
    }
  }
};

/**
 * @brief Distance questions the primitivity test actually asks.
 * @details The antipodal arcs are shortest, so a failing pair has ring
 *  distance at least 2 and at most floor(k/2). A strict shortcut is then a
 *  walk of length at most floor(k/2)-1. Up to length 2 the adjacency rows
 *  answer it. Up to length 4, which covers rings of size 8, 9 and 10, the
 *  occupancy bitset of the ball answers it. The sorted pair table remains
 *  for larger rings and for the baseline. Pairs incident to the source, and
 *  on an even ring the antipode, are not tested again.
 */
struct DistOracle {
  const PackedRows *adj = nullptr;
  const BoundedBalls *balls = nullptr;
  const BitBalls *bits = nullptr;
  bool hop2 = false;
  // Radius-2 pair table. dist <= 2 is a lookup, dist == 3 is a neighbour
  // of one end sitting at distance 2 from the other, and dist <= 4 is a
  // vertex in both balls.
  bool meet4 = false;

  bool shorter(int u, int v, int ringDist) const {
    if (ringDist <= 1) {
      return false;
    }
    if (hop2 && ringDist <= 3) {
      // A ring distance of 2 is a chord, and a chord is an edge. A row
      // longer than 48 neighbours is cheaper to answer from the ball, when
      // there is one; the hop-only search builds none.
      const auto row = (*adj)[static_cast<std::size_t>(u)];
      int seen = 0;
      bool capped = false;
      for (const int w : row) {
        if (w == v) {
          return true;
        }
        if (++seen == 48 && (balls != nullptr || bits != nullptr)) {
          capped = true;
          break;
        }
      }
      if (!capped) {
        if (ringDist <= 2) {
          return false;
        }
        for (const int w : row) {
          for (const int x : (*adj)[static_cast<std::size_t>(w)]) {
            if (x == v) {
              return true;
            }
          }
        }
        return false;
      }
    }
    if (meet4 && balls != nullptr) {
      const int known = balls->dist(u, v);
      if (known < ringDist) {
        return true;
      }
      if (ringDist <= 3) {
        return false;
      }
      if (ringDist == 4) {
        for (const int w : (*adj)[static_cast<std::size_t>(v)]) {
          if (w != u && balls->dist(u, w) == 2) {
            return true;
          }
        }
        return false;
      }
      return balls->within4(u, v);
    }
    if (bits != nullptr) {
      return bits->lookup(u, v) < ringDist;
    }
    return balls->dist(u, v) < ringDist;
  }
};

bool ringIsPrimitive(const DistOracle &oracle, const std::vector<int> &ring,
                     int skipA, int skipB) {
  const std::uint64_t t0 = gTimePrimitive ? readTsc() : 0;
  const int k = static_cast<int>(ring.size());
  bool ok = true;
  for (int i = 0; i < k && ok; i++) {
    if (i == skipA || i == skipB) {
      continue;
    }
    for (int j = i + 2; j < k; j++) {
      if (j == skipA || j == skipB) {
        continue;
      }
      const int sep = j - i;
      const int ringDist = std::min(sep, k - sep);
      if (ringDist <= 1) {
        continue;
      }
      if (oracle.shorter(ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(j)], ringDist)) {
        ok = false;
        break;
      }
    }
  }
  if (gTimePrimitive) {
    gPrimCycles.fetch_add(readTsc() - t0, std::memory_order_relaxed);
  }
  return ok;
}


/**
 * @brief Reusable scratch for the per-source ring enumeration.
 * @details Vertex v holds pathCount[v] shortest paths from the source, each
 *  of lvl[v] vertices (source excluded, v last), stored back to back in
 *  pathBuf from pathFirst[v].
 */
struct alignas(64) RingScratch {
  std::vector<int> lvl;
  std::vector<int> touched, frontier, next;
  std::vector<int> pathFirst, pathCount, pathBuf;
  std::vector<int> ring;
  std::vector<int> slot;
  std::vector<int> id2;
};

//! Shortest paths from src to every touched vertex, built in breadth-first
//! order as each parent's paths extended by the vertex. Parents are taken in
//! adjacency order, which lists the paths in the order a depth-first walk
//! back along decreasing levels would.
// A dense ball has more shortest paths than this into one vertex. Pairing
// them is quadratic in that count; the level walk below lists the same
// primitive rings.
// One extra shortest path is enough. Above that, pairing is slower than
// the level walk on the frames that reach this cap.
constexpr int kPathCap = 1;

// One search's census and path cap. A null histogram means the rings are
// stored, unless perAtom is set: then each member is counted and the ring
// is not stored. A zero cap is the pairing walk with no count against the cap.
struct RingCall {
  // Parallel search workers receive their own histogram, reduced afterward.
  std::vector<int> *hist = nullptr;
  int cap = 0;
  int *perAtom = nullptr;
  int perStride = 0;
};

inline void tallyRing(const int *ring, int k, std::vector<int> *hist, int *perAtom,
                      int perStride) {
  if (perAtom != nullptr) {
    for (int i = 0; i < k; i++) {
      const int a = ring[i];
      if (a >= 0) {
        primitive::addRingCount(
            perAtom[static_cast<std::size_t>(a) *
                        static_cast<std::size_t>(perStride) +
                    static_cast<std::size_t>(k)]);
      }
    }
  }
  if (hist != nullptr && k >= 0 && k < static_cast<int>(hist->size())) {
    primitive::addRingCount((*hist)[static_cast<std::size_t>(k)]);
  }
}

template <typename Graph>
int capForGraph(const Graph &adjacency) {
  int maxDeg = 0;
  const int nVertices = static_cast<int>(adjacency.size());
  for (int i = 0; i < nVertices; i++) {
    int deg = 0;
    for (const int w : adjacency[static_cast<std::size_t>(i)]) {
      if (w >= 0 && w < nVertices && w != i) {
        ++deg;
      }
    }
    if (deg > maxDeg) {
      maxDeg = deg;
    }
  }
  return maxDeg > seams::solo::ringCrowd ? kPathCap : 0;
}

// Whether the calling thread searches this graph alone. A row has `self`
// entries beside the neighbours.
template <typename Graph> bool ringsAlone(const Graph &adjacency, std::ptrdiff_t self) {
  constexpr int most = 2 * seams::solo::ringShare;
  int atoms = 0;
  for (std::size_t i = 0; i < adjacency.size() && atoms < most; ++i) {
    const auto &row = adjacency[i];
    atoms += row.end() - row.begin() > self ? 1 : 0;
  }
  return atoms < most && capForGraph(adjacency) == 0;
}

// One vector per ring past the store-list limit exhausted memory.
// That allocation happened on a compressed bcc cell.
// Full-list callers keep a list of at most 60 million rings.
// The 432-atom bcc cell at 2.75 A has 51332472 rings.
// That list fits.
// The 3.5 A count is 627824952.
constexpr std::size_t kStoredListLimit = 60000000;

int maxRowDegree(const PackedRows &adjacency) {
  int maxDeg = 0;
  const int nVertices = static_cast<int>(adjacency.size());
  for (int i = 0; i < nVertices; i++) {
    int deg = 0;
    for (const int w : adjacency[static_cast<std::size_t>(i)]) {
      if (w >= 0 && w < nVertices && w != i) {
        ++deg;
      }
    }
    if (deg > maxDeg) {
      maxDeg = deg;
    }
  }
  return maxDeg;
}


template <typename Graph, bool CheckCap = false>
bool shortestPathsFrom(const Graph &adjacency, int src, RingScratch &scr, int minParent,
                       int maxStore, int cap = 0) {
  const int nVertices = static_cast<int>(adjacency.size());
  if (static_cast<int>(scr.pathFirst.size()) != nVertices) {
    scr.pathFirst.assign(static_cast<std::size_t>(nVertices), 0);
    scr.pathCount.assign(static_cast<std::size_t>(nVertices), 0);
  }
  scr.pathBuf.clear();
  scr.pathFirst[static_cast<std::size_t>(src)] = 0;
  scr.pathCount[static_cast<std::size_t>(src)] = 1;
  for (const int v : scr.touched) {
    const int lv = scr.lvl[static_cast<std::size_t>(v)];
    if (lv < 1) {
      continue;
    }
    if (maxStore > 0 && lv > maxStore) {
      scr.pathCount[static_cast<std::size_t>(v)] = 0;
      continue;
    }
    const int first = static_cast<int>(scr.pathBuf.size());
    int count = 0;
    if constexpr (CheckCap) {
      int total = 0;
      for (const int w : adjacency[static_cast<std::size_t>(v)]) {
        if (w < minParent || w >= nVertices ||
            scr.lvl[static_cast<std::size_t>(w)] != lv - 1) {
          continue;
        }
        total += scr.pathCount[static_cast<std::size_t>(w)];
      }
      if (total > cap) {
        return false;
      }
    }
    for (const int w : adjacency[static_cast<std::size_t>(v)]) {
      // Levels below the source are cleared before this walk, so a parent
      // there has level -1 and is not extended. minParent is the same gate
      // for a caller that still passes a floor.
      if (w < minParent || w >= nVertices || scr.lvl[static_cast<std::size_t>(w)] != lv - 1) {
        continue;
      }
      const int plen = lv - 1;
      for (int k = 0; k < scr.pathCount[static_cast<std::size_t>(w)]; k++) {
        const int from = scr.pathFirst[static_cast<std::size_t>(w)] + k * plen;
        const int dest = static_cast<int>(scr.pathBuf.size());
        scr.pathBuf.resize(scr.pathBuf.size() + static_cast<std::size_t>(lv));
        if (plen > 0) {
          std::copy_n(scr.pathBuf.begin() + from, plen,
                      scr.pathBuf.begin() + dest);
        }
        scr.pathBuf[static_cast<std::size_t>(dest + plen)] = v;
        count++;
      }
    }
    scr.pathFirst[static_cast<std::size_t>(v)] = first;
    scr.pathCount[static_cast<std::size_t>(v)] = count;
  }
  return true;
}

// Adjacency and "within two steps", packed as bit rows. They depend only
// on the graph. A dense frame gives each thread one copy for the sources
// it owns, instead of building the rows again for every atom.
struct ChordBits {
  int n = 0;
  int stride = 0;
  std::vector<std::uint64_t> bits;
  std::vector<std::uint64_t> near;
};

// Zero means the caller did not ask for a shared build, so each source
// fills its own rows. A search of a dense frame bumps this once; each
// thread then fills one copy and reuses it for the sources it owns.
std::atomic<int> gChordEpoch{0};

template <typename Graph>
void fillChordBits(const Graph &adjacency, ChordBits &out) {
  const int nVertices = static_cast<int>(adjacency.size());
  const int stride = (nVertices + 63) >> 6;
  out.n = nVertices;
  out.stride = stride;
  out.bits.assign(static_cast<std::size_t>(nVertices) * static_cast<std::size_t>(stride), 0);
  for (int u = 0; u < nVertices; u++) {
    std::uint64_t *row =
        out.bits.data() + static_cast<std::size_t>(u) * static_cast<std::size_t>(stride);
    for (const int v : adjacency[static_cast<std::size_t>(u)]) {
      if (v >= 0 && v < nVertices) {
        row[static_cast<unsigned>(v) >> 6] |= 1ull << (static_cast<unsigned>(v) & 63u);
      }
    }
  }
  out.near.assign(out.bits.size(), 0);
  for (int u = 0; u < nVertices; u++) {
    std::uint64_t *dst =
        out.near.data() + static_cast<std::size_t>(u) * static_cast<std::size_t>(stride);
    const std::uint64_t *self =
        out.bits.data() + static_cast<std::size_t>(u) * static_cast<std::size_t>(stride);
    for (int w = 0; w < stride; w++) {
      dst[w] = self[w];
    }
    for (const int v : adjacency[static_cast<std::size_t>(u)]) {
      if (v < 0 || v >= nVertices) {
        continue;
      }
      const std::uint64_t *row =
          out.bits.data() + static_cast<std::size_t>(v) * static_cast<std::size_t>(stride);
      for (int w = 0; w < stride; w++) {
        dst[w] |= row[w];
      }
    }
  }
}

//! Primitive rings from one source when a vertex has too many shortest paths
//! to pair. Levels are the breadth-first distances (vertices below the source
//! already cleared). A ring is the same one the pairing walk would emit:
//! two shortest arms to an antipode, or an odd edge between one level, in
//! the canonical orientation, kept by the same shortcut test.
template <typename Graph, typename Out, bool PerAtom, int ShellWords = 0>
__attribute__((hot))
void enumerateChordless(const Graph &adjacency, const DistOracle &oracle,
                        int src, int maxDepth, int minSize, bool legacy,
                        const std::vector<int> &lvl, Out &out,
                        std::vector<int> *hist, int *perAtom, int perStride) {
  const int nVertices = static_cast<int>(adjacency.size());
  if (maxDepth < 3 || nVertices <= 0) {
    return;
  }
  thread_local ChordBits store;
  thread_local int storeEpoch = 0;
  const int epoch = gChordEpoch.load(std::memory_order_relaxed);
  if (epoch == 0 || storeEpoch != epoch || store.n != nVertices) {
    fillChordBits(adjacency, store);
    storeEpoch = epoch;
  }
  const int stride = store.stride;
  const std::uint64_t *bitData = store.bits.data();
  const std::uint64_t *nearData = store.near.data();
  auto adjacent = [&](int u, int v) {
    const std::uint64_t *row =
        bitData + static_cast<std::size_t>(u) * static_cast<std::size_t>(stride);
    return ((row[static_cast<unsigned>(v) >> 6] >> (static_cast<unsigned>(v) & 63u)) & 1ull) != 0ull;
  };
  // Distance at most 2: adjacent, or a shared neighbour. One row per vertex,
  // so each later test is a bit read. The row includes the vertex itself
  // when it has a neighbour; no query asks within2 of a vertex with itself.
  auto within2 = [&](int u, int v) {
    const std::uint64_t *row =
        nearData + static_cast<std::size_t>(u) * static_cast<std::size_t>(stride);
    return ((row[static_cast<unsigned>(v) >> 6] >> (static_cast<unsigned>(v) & 63u)) &
            1ull) != 0ull;
  };
  // The hop-2 oracle answers a shortcut of length 1 or 2. Other oracles
  // (and the legacy pair set) go through the shared predicate.
  const bool fast = !legacy && oracle.hop2;
  auto record = [&](const int *r, int k) {
    if constexpr (PerAtom) {
      tallyRing(r, k, hist, perAtom, perStride);
      return;
    }
    if (hist != nullptr) {
      if (k < static_cast<int>(hist->size())) {
        primitive::addRingCount((*hist)[static_cast<std::size_t>(k)]);
      }
      return;
    }
    out.push_back(std::vector<int>(r, r + k));
  };
  auto keep = [&](const int *r, int k, int skipB) {
    if (k < minSize || k > maxDepth) {
      return;
    }
    if (!fast) {
      const std::vector<int> ring(r, r + k);
      if (ringIsPrimitive(oracle, ring, legacy ? -1 : 0, legacy ? -1 : skipB)) {
        record(r, k);
      }
      return;
    }
    for (int i = 0; i < k; i++) {
      if (i == 0 || i == skipB) {
        continue;
      }
      for (int j = i + 2; j < k; j++) {
        if (j == skipB) {
          continue;
        }
        const int sep = j - i;
        const int ringDist = std::min(sep, k - sep);
        if (ringDist <= 1) {
          continue;
        }
        const bool cut = ringDist <= 2 ? adjacent(r[i], r[j]) : within2(r[i], r[j]);
        if (cut) {
          return;
        }
      }
    }
    record(r, k);
  };
  std::vector<int> L1, L2, L3;
  L1.reserve(64);
  L2.reserve(64);
  L3.reserve(64);
  for (int v = 0; v < nVertices; v++) {
    const int d = lvl[static_cast<std::size_t>(v)];
    if (d == 1) {
      L1.push_back(v);
    } else if (d == 2) {
      L2.push_back(v);
    } else if (d == 3 && maxDepth >= 6) {
      L3.push_back(v);
    }
  }
  int ring[7];
  ring[0] = src;
  int c5 = 0;
  // Each ring size has a loop of its own, and the loop of a size below
  // minSize is skipped: it would visit every pair of arms and keep none.
  if (maxDepth >= 3 && minSize <= 3) {
    for (std::size_t i = 0; i < L1.size(); i++) {
      const int a = L1[i];
      for (std::size_t j = i + 1; j < L1.size(); j++) {
        const int b = L1[j];
        if (!adjacent(a, b)) {
          continue;
        }
        ring[1] = a;
        ring[2] = b;
        if (fast) {
          record(ring, 3);
        } else {
          keep(ring, 3, -1);
        }
      }
    }
  }
  if (maxDepth >= 4 && minSize <= 5 && !L2.empty()) {
    // The shell rows answer both censuses. count4 stays on only when those
    // rows will be built, so skipping the pair walk cannot drop a four-ring.
    const bool countShell = !PerAtom && hist != nullptr && fast && !L1.empty();
    const bool count4 = countShell && minSize <= 4;
    const bool count5 = countShell;
    std::vector<std::vector<int>> arms2(static_cast<std::size_t>(nVertices));
    for (const int b : L2) {
      auto &arms = arms2[static_cast<std::size_t>(b)];
      for (const int a : L1) {
        if (adjacent(a, b)) {
          arms.push_back(a);
        }
      }
      if (count4 || minSize > 4) {
        continue;
      }
      for (std::size_t i = 0; i < arms.size(); i++) {
        for (std::size_t j = i + 1; j < arms.size(); j++) {
          const int a = arms[i];
          const int c = arms[j];
          if (fast && adjacent(a, c)) {
            continue;
          }
          if (a > c) {
            ring[1] = c;
            ring[2] = b;
            ring[3] = a;
          } else {
            ring[1] = a;
            ring[2] = b;
            ring[3] = c;
          }
          if (fast) {
            record(ring, 4);
          } else {
            keep(ring, 4, 2);
          }
        }
      }
    }
    std::vector<int> rank1;
    std::vector<std::uint64_t> shellAdj;
    std::vector<std::uint64_t> shellArms;
    std::vector<std::uint64_t> rightBits;
    std::vector<std::uint64_t> leftBits;
    int lwords = 0;
    if (countShell) {
      // Neighbour bits of the first shell only. A full-frame row is several
      // times wider, and every arm sits in this shell.
      const int nL1 = static_cast<int>(L1.size());
      lwords = (nL1 + 63) >> 6;
      rank1.assign(static_cast<std::size_t>(nVertices), -1);
      for (int i = 0; i < nL1; i++) {
        rank1[static_cast<std::size_t>(L1[static_cast<std::size_t>(i)])] = i;
      }
      shellAdj.assign(static_cast<std::size_t>(nL1) * static_cast<std::size_t>(lwords), 0);
      shellArms.assign(static_cast<std::size_t>(nVertices) * static_cast<std::size_t>(lwords), 0);
      rightBits.assign(static_cast<std::size_t>(lwords), 0);
      leftBits.assign(static_cast<std::size_t>(lwords), 0);
      for (int i = 0; i < nL1; i++) {
        const int a = L1[static_cast<std::size_t>(i)];
        std::uint64_t *row =
            shellAdj.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(lwords);
        for (const int b : adjacency[static_cast<std::size_t>(a)]) {
          if (b < 0 || b >= nVertices) {
            continue;
          }
          const int rb = rank1[static_cast<std::size_t>(b)];
          if (rb >= 0) {
            row[static_cast<unsigned>(rb) >> 6] |= 1ull << (static_cast<unsigned>(rb) & 63u);
          }
        }
      }
      for (const int b : L2) {
        std::uint64_t *row =
            shellArms.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(lwords);
        for (const int a : arms2[static_cast<std::size_t>(b)]) {
          const int ra = rank1[static_cast<std::size_t>(a)];
          if (ra >= 0) {
            row[static_cast<unsigned>(ra) >> 6] |= 1ull << (static_cast<unsigned>(ra) & 63u);
          }
        }
      }
    }
    if (count4) {
      // A four-ring is two arms that are not adjacent. The arm bit row
      // already lists those arms.
      const int c4 = countFourShell(L2, shellArms.data(), shellAdj.data(), lwords);
      if (c4 != 0 && 4 < static_cast<int>(hist->size())) {
        primitive::addRingCount((*hist)[4], c4);
      }
    }
    if (maxDepth >= 5 && count5) {
      // |{(a,c)}| with the three shortcut tests, without listing rings.
      // a is an arm of p that is not an arm of q, so the bit row already
      // names those arms. Walking the bits skips the arms both vertices share.
      for (std::size_t pi = 0; pi < L2.size(); pi++) {
        const int p = L2[pi];
        if (arms2[static_cast<std::size_t>(p)].empty()) {
          continue;
        }
        const std::uint64_t *pArms =
            shellArms.data() + static_cast<std::size_t>(p) * static_cast<std::size_t>(lwords);
        for (std::size_t qi = pi + 1; qi < L2.size(); qi++) {
          const int q = L2[qi];
          if (!adjacent(p, q)) {
            continue;
          }
          const std::uint64_t *qArms =
              shellArms.data() + static_cast<std::size_t>(q) * static_cast<std::size_t>(lwords);
          int pc = 0;
          int lc = 0;
          for (int w = 0; w < lwords; w++) {
            rightBits[static_cast<std::size_t>(w)] = qArms[w] & ~pArms[w];
            leftBits[static_cast<std::size_t>(w)] = pArms[w] & ~qArms[w];
            pc += std::popcount(rightBits[static_cast<std::size_t>(w)]);
            lc += std::popcount(leftBits[static_cast<std::size_t>(w)]);
          }
          if (pc == 0 || lc == 0) {
            continue;
          }
          // Each exclusive arm of one side is tested against the other side.
          // The two sides are the same count, so the shorter one is enough.
          const std::uint64_t *walk = lc <= pc ? leftBits.data() : rightBits.data();
          const std::uint64_t *other = lc <= pc ? rightBits.data() : leftBits.data();
          const int otherN = lc <= pc ? pc : lc;
          // ShellWords is chosen once per frame from the widest shell. A
          // narrower frame never instantiates this arm, so its loop is the
          // general one.
          if constexpr (ShellWords == 3) {
            if (lwords == 3) {
              const std::uint64_t o0 = other[0];
              const std::uint64_t o1 = other[1];
              const std::uint64_t o2 = other[2];
              for (int w = 0; w < 3; w++) {
                std::uint64_t word = walk[w];
                const int base = w << 6;
                while (word != 0) {
                  const int ra = base + std::countr_zero(word);
                  word &= word - 1;
                  const std::uint64_t *ba =
                      shellAdj.data() + static_cast<std::size_t>(ra) * 3;
                  const int cut = std::popcount(ba[0] & o0) + std::popcount(ba[1] & o1) +
                                  std::popcount(ba[2] & o2);
                  primitive::addRingCount(c5, otherN - cut);
                }
              }
            } else {
              for (int w = 0; w < lwords; w++) {
                std::uint64_t word = walk[w];
                const int base = w << 6;
                while (word != 0) {
                  const int ra = base + std::countr_zero(word);
                  word &= word - 1;
                  const std::uint64_t *ba = shellAdj.data() +
                                            static_cast<std::size_t>(ra) *
                                                static_cast<std::size_t>(lwords);
                  int cut = 0;
                  for (int k = 0; k < lwords; k++) {
                    cut += std::popcount(ba[k] & other[k]);
                  }
                  primitive::addRingCount(c5, otherN - cut);
                }
              }
            }
          } else {
            for (int w = 0; w < lwords; w++) {
              std::uint64_t word = walk[w];
              const int base = w << 6;
              while (word != 0) {
                const int ra = base + std::countr_zero(word);
                word &= word - 1;
                const std::uint64_t *ba =
                    shellAdj.data() + static_cast<std::size_t>(ra) * static_cast<std::size_t>(lwords);
                int cut = 0;
                for (int k = 0; k < lwords; k++) {
                  cut += std::popcount(ba[k] & other[k]);
                }
                primitive::addRingCount(c5, otherN - cut);
              }
            }
          }
        }
      }
    } else if (maxDepth >= 5) {
      for (std::size_t pi = 0; pi < L2.size(); pi++) {
        const int p = L2[pi];
        const auto &ap = arms2[static_cast<std::size_t>(p)];
        if (ap.empty()) {
          continue;
        }
        for (std::size_t qi = pi + 1; qi < L2.size(); qi++) {
          const int q = L2[qi];
          if (!adjacent(p, q)) {
            continue;
          }
          const auto &aq = arms2[static_cast<std::size_t>(q)];
          for (const int a : ap) {
            for (const int c : aq) {
              if (a == c) {
                continue;
              }
              if (fast &&
                  (adjacent(a, c) || adjacent(a, q) || adjacent(p, c))) {
                continue;
              }
              if (a < c) {
                ring[1] = a;
                ring[2] = p;
                ring[3] = q;
                ring[4] = c;
              } else {
                ring[1] = c;
                ring[2] = q;
                ring[3] = p;
                ring[4] = a;
              }
              if (fast) {
                record(ring, 5);
              } else {
                keep(ring, 5, -1);
              }
            }
          }
        }
      }
    }
    if (hist != nullptr && c5 != 0 && 5 < static_cast<int>(hist->size())) {
      primitive::addRingCount((*hist)[5], c5);
    }
  }
  if (maxDepth >= 6 && !L3.empty()) {
    std::vector<std::vector<std::pair<int, int>>> arms3(static_cast<std::size_t>(nVertices));
    for (const int p : L3) {
      auto &arms = arms3[static_cast<std::size_t>(p)];
      for (const int b : L2) {
        if (!adjacent(b, p)) {
          continue;
        }
        for (const int a : L1) {
          if (adjacent(a, b)) {
            arms.emplace_back(a, b);
          }
        }
      }
    }
    if (minSize <= 6 && !PerAtom && hist != nullptr && fast) {
      // A six-ring fails for every arm pair that leaves the same second-shell
      // vertex, or whose two second-shell vertices are adjacent. Group the
      // arms by that vertex and drop those pairs before walking them.
      thread_local std::vector<std::vector<int>> byB;
      thread_local std::vector<int> usedB;
      if (static_cast<int>(byB.size()) < nVertices) {
        byB.resize(static_cast<std::size_t>(nVertices));
      }
      int c6 = 0;
      for (const int p : L3) {
        const auto &ap = arms3[static_cast<std::size_t>(p)];
        usedB.clear();
        for (const auto &arm : ap) {
          auto &bucket = byB[static_cast<std::size_t>(arm.second)];
          if (bucket.empty()) {
            usedB.push_back(arm.second);
          }
          bucket.push_back(arm.first);
        }
        for (std::size_t i = 0; i < usedB.size(); i++) {
          const int b = usedB[i];
          const auto &as = byB[static_cast<std::size_t>(b)];
          for (std::size_t j = i + 1; j < usedB.size(); j++) {
            const int b2 = usedB[j];
            if (adjacent(b, b2)) {
              continue;
            }
            const auto &as2 = byB[static_cast<std::size_t>(b2)];
            for (const int a : as) {
              if (within2(a, b2)) {
                continue;
              }
              for (const int a2 : as2) {
                if (a == a2 || adjacent(a, a2) || within2(b, a2)) {
                  continue;
                }
                primitive::addRingCount(c6);
              }
            }
          }
        }
        for (const int b : usedB) {
          byB[static_cast<std::size_t>(b)].clear();
        }
      }
      if (c6 != 0 && 6 < static_cast<int>(hist->size())) {
        primitive::addRingCount((*hist)[6], c6);
      }
    } else if (minSize <= 6) {
      for (const int p : L3) {
        const auto &ap = arms3[static_cast<std::size_t>(p)];
        for (std::size_t i = 0; i < ap.size(); i++) {
          for (std::size_t j = i + 1; j < ap.size(); j++) {
            int a = ap[i].first;
            int b = ap[i].second;
            int a2 = ap[j].first;
            int b2 = ap[j].second;
            if (a == a2 || b == b2) {
              continue;
            }
            if (a > a2) {
              std::swap(a, a2);
              std::swap(b, b2);
            }
            ring[1] = a;
            ring[2] = b;
            ring[3] = p;
            ring[4] = b2;
            ring[5] = a2;
            keep(ring, 6, 3);
          }
        }
      }
    }
    if (maxDepth >= 7) {
      // The arms of one level-3 vertex are stored grouped by their near
      // vertex, and the left filter keeps that order. A run shares every
      // test that does not look at the far vertex. The three-word shell
      // keeps the per-arm walk; that instantiation is the dense frame.
      std::vector<std::pair<int, int>> lefts;
      std::vector<std::pair<int, int>> rights;
      std::vector<int> dSlot(static_cast<std::size_t>(nVertices), -1);
      std::vector<int> touchedD;
      std::vector<std::vector<int>> byD;
      int c7 = 0;
      for (std::size_t pi = 0; pi < L3.size(); pi++) {
        const int p = L3[pi];
        const auto &ap = arms3[static_cast<std::size_t>(p)];
        if (ap.empty()) {
          continue;
        }
        for (std::size_t qi = pi + 1; qi < L3.size(); qi++) {
          const int q = L3[qi];
          if (!adjacent(p, q)) {
            continue;
          }
          const auto &aq = arms3[static_cast<std::size_t>(q)];
          // Tests that do not depend on the other arm. Applying them first
          // drops every pair they would reject, and the rings that remain
          // are emitted in the same order.
          if (fast && minSize > 7) {
            continue;
          }
          lefts.clear();
          rights.clear();
          for (const auto &arm : ap) {
            if (fast && (adjacent(arm.first, p) || adjacent(arm.second, q) ||
                         within2(arm.first, q))) {
              continue;
            }
            lefts.push_back(arm);
          }
          for (const auto &arm : aq) {
            if (fast && (adjacent(q, arm.first) || within2(p, arm.first))) {
              continue;
            }
            rights.push_back(arm);
          }
          if (!PerAtom && hist != nullptr && fast) {
            // Arms that share the far vertex fail or pass together on every
            // test that does not look at the near vertex. The hits are a
            // plain total: one add per source, not one atomic per ring.
            if constexpr (ShellWords != 3) {
              thread_local std::vector<int> slotOf;
              thread_local std::vector<int> usedD;
              thread_local std::vector<std::vector<int>> bucket;
              thread_local std::vector<int> keptC;
              if (static_cast<int>(slotOf.size()) != nVertices) {
                slotOf.assign(static_cast<std::size_t>(nVertices), -1);
              }
              usedD.clear();
              for (const auto &right : rights) {
                const int d = right.second;
                int slot = slotOf[static_cast<std::size_t>(d)];
                if (slot < 0) {
                  slot = static_cast<int>(usedD.size());
                  slotOf[static_cast<std::size_t>(d)] = slot;
                  if (slot == static_cast<int>(bucket.size())) {
                    bucket.emplace_back();
                  }
                  bucket[static_cast<std::size_t>(slot)].clear();
                  usedD.push_back(d);
                }
                bucket[static_cast<std::size_t>(slot)].push_back(right.first);
              }
              const bool record7 = 7 < static_cast<int>(hist->size());
              for (std::size_t i0 = 0; i0 < lefts.size();) {
                const int b = lefts[i0].second;
                std::size_t i1 = i0 + 1;
                while (i1 < lefts.size() && lefts[i1].second == b) {
                  ++i1;
                }
                for (int slot = 0; slot < static_cast<int>(usedD.size()); slot++) {
                  const int d = usedD[static_cast<std::size_t>(slot)];
                  if (d == b || adjacent(p, d) || within2(b, d)) {
                    continue;
                  }
                  const auto &cs = bucket[static_cast<std::size_t>(slot)];
                  if (i1 == i0 + 1) {
                    const int a = lefts[i0].first;
                    if (within2(a, d)) {
                      continue;
                    }
                    for (const int c : cs) {
                      if (c == a || adjacent(a, c) || within2(b, c)) {
                        continue;
                      }
                      if (record7) {
                        primitive::addRingCount(c7);
                      }
                    }
                  } else {
                    keptC.clear();
                    for (const int c : cs) {
                      if (!within2(b, c)) {
                        keptC.push_back(c);
                      }
                    }
                    for (std::size_t k = i0; k < i1; k++) {
                      const int a = lefts[k].first;
                      if (within2(a, d)) {
                        continue;
                      }
                      for (const int c : keptC) {
                        if (c == a || adjacent(a, c)) {
                          continue;
                        }
                        if (record7) {
                          primitive::addRingCount(c7);
                        }
                      }
                    }
                  }
                }
                i0 = i1;
              }
              for (const int d : usedD) {
                slotOf[static_cast<std::size_t>(d)] = -1;
              }
            } else {
              byD.clear();
              touchedD.clear();
              for (const auto &right : rights) {
                const int d = right.second;
                int slot = dSlot[static_cast<std::size_t>(d)];
                if (slot < 0) {
                  slot = static_cast<int>(byD.size());
                  dSlot[static_cast<std::size_t>(d)] = slot;
                  byD.emplace_back();
                  touchedD.push_back(d);
                }
                byD[static_cast<std::size_t>(slot)].push_back(right.first);
              }
              for (const auto &left : lefts) {
                const int a = left.first;
                const int b = left.second;
                for (int slot = 0; slot < static_cast<int>(byD.size()); slot++) {
                  const int d = touchedD[static_cast<std::size_t>(slot)];
                  if (d == b || adjacent(p, d) || within2(a, d) || within2(b, d)) {
                    continue;
                  }
                  for (const int c : byD[static_cast<std::size_t>(slot)]) {
                    if (c == a || adjacent(a, c) || within2(b, c)) {
                      continue;
                    }
                    if (7 < static_cast<int>(hist->size())) {
                      primitive::addRingCount(c7);
                    }
                  }
                }
              }
              for (const int d : touchedD) {
                dSlot[static_cast<std::size_t>(d)] = -1;
              }
            }
          } else {
            for (const auto &left : lefts) {
              for (const auto &right : rights) {
                const int a = left.first;
                const int b = left.second;
                const int c = right.first;
                const int d = right.second;
                if (a == c || b == d) {
                  continue;
                }
                if (fast && (adjacent(a, c) || adjacent(p, d) || within2(a, d) ||
                             within2(b, d) || within2(b, c))) {
                  continue;
                }
                if (a < c) {
                  ring[1] = a;
                  ring[2] = b;
                  ring[3] = p;
                  ring[4] = q;
                  ring[5] = d;
                  ring[6] = c;
                } else {
                  ring[1] = c;
                  ring[2] = d;
                  ring[3] = q;
                  ring[4] = p;
                  ring[5] = b;
                  ring[6] = a;
                }
                if (fast) {
                  record(ring, 7);
                } else {
                  keep(ring, 7, -1);
                }
              }
            }
          }
        }
      }
      if (hist != nullptr && c7 != 0 && 7 < static_cast<int>(hist->size())) {
        primitive::addRingCount((*hist)[7], c7);
      }
    }
  }
}

/**
 * @details Enumerates every primitive ring whose lowest-indexed member is
 *  @a src, appending them to @a out in canonical form (from the lowest
 *  member toward its lesser neighbour) and sorted. With @a through, every
 *  primitive ring through @a src whose lowest flagged member is @a src
 *  instead, appended unsorted: the incremental updater collects those for
 *  the flagged vertices around a change.
 */
//! Logical prefix of a persistent ring buffer. push_back assigns into storage
//! that already has capacity, so a later frame does not allocate. One pool
//! occupies its own cache line: adjacent sources are often in flight on
//! different threads, and a shared line makes those writes wait on each other.
struct alignas(64) RingPool {
  std::vector<std::vector<int>> storage;
  std::size_t n = 0;

  void reset() { n = 0; }
  void release() {
    std::vector<std::vector<int>>().swap(storage);
    n = 0;
  }
  std::size_t size() const { return n; }

  void push_back(const std::vector<int> &ring) {
    if (n == storage.size()) {
      storage.emplace_back();
    }
    auto &dst = storage[n];
    if (dst.capacity() < ring.size()) {
      dst.reserve(ring.size());
    }
    dst.assign(ring.begin(), ring.end());
    ++n;
  }

  using iterator = std::vector<std::vector<int>>::iterator;
  iterator begin() { return storage.begin(); }
  iterator end() { return storage.begin() + static_cast<std::ptrdiff_t>(n); }
};

//! A full-graph search can walk through a vertex below src. That vertex is
//! not a member of a ring this source is allowed to emit.
bool ringOwnedBySource(const std::vector<int> &ring, int src,
                       const std::vector<char> *through) {
  if (through != nullptr) {
    return true;
  }
  for (const int v : ring) {
    if (v < src) {
      return false;
    }
  }
  return true;
}

// A large sparse census. Each shortest path is the vertex plus a parent at
// the previous level, so the pairs the path buffer would build can be
// walked from those parents. A vertex with more than a handful of paths
// falls back; the census is unchanged either way. Rings larger than 7 are
// not counted here.
template <typename Graph>
__attribute__((noinline)) bool
countSparseShells(const Graph &adjacency, const DistOracle &oracle, int src,
                  int maxDepth, int minSize, RingScratch &scr, std::vector<int> *hist) {
  if (!oracle.hop2 || minSize < 3 || maxDepth < 3 || hist == nullptr) {
    return false;
  }
  const int nVertices = static_cast<int>(adjacency.size());
  if (static_cast<int>(scr.pathFirst.size()) != nVertices) {
    scr.pathFirst.assign(static_cast<std::size_t>(nVertices), 0);
    scr.pathCount.assign(static_cast<std::size_t>(nVertices), 0);
  }
  if (scr.pathBuf.capacity() < 128) {
    scr.pathBuf.reserve(128);
  }
  scr.pathBuf.clear();
  scr.pathCount[static_cast<std::size_t>(src)] = 1;
  thread_local std::vector<int> nPar;
  if (static_cast<int>(nPar.size()) != nVertices) {
    nPar.assign(static_cast<std::size_t>(nVertices), 0);
  }
  constexpr int kMaxPaths = 16;
  const bool want3 = minSize <= 3 && maxDepth >= 3;
  const bool want4 = minSize <= 4 && maxDepth >= 4;
  const bool want5 = minSize <= 5 && maxDepth >= 5;
  const bool want6 = minSize <= 6 && maxDepth >= 6;
  const bool want7 = minSize <= 7 && maxDepth >= 7;
  // Same-level edges and vertices with two paths are the only places a ring
  // can close. Recording them here keeps the count off the rest of the ball.
  thread_local std::vector<int> multi;
  thread_local std::vector<int> odds;
  multi.clear();
  odds.clear();
  for (const int v : scr.touched) {
    const int lv = scr.lvl[static_cast<std::size_t>(v)];
    if (lv < 1 || lv > 3) {
      continue;
    }
    const int first = static_cast<int>(scr.pathBuf.size());
    int count = 0;
    int n = 0;
    const bool wantOdd = (lv == 1 && want3) || (lv == 2 && want5) || (lv == 3 && want7);
    for (const int w : adjacency[static_cast<std::size_t>(v)]) {
      if (w < 0 || w >= nVertices) {
        continue;
      }
      const int lw = scr.lvl[static_cast<std::size_t>(w)];
      if (lw == lv - 1) {
        scr.pathBuf.push_back(w);
        ++n;
        count += scr.pathCount[static_cast<std::size_t>(w)];
        if (count > kMaxPaths) {
          return false;
        }
      } else if (wantOdd && w > v && lw == lv) {
        odds.push_back(v);
        odds.push_back(w);
      }
    }
    scr.pathFirst[static_cast<std::size_t>(v)] = first;
    scr.pathCount[static_cast<std::size_t>(v)] = count;
    nPar[static_cast<std::size_t>(v)] = n;
    if (count >= 2 && ((lv == 2 && want4) || (lv == 3 && want6))) {
      multi.push_back(v);
    }
  }
  int c3 = 0;
  int c4 = 0;
  int c5 = 0;
  int c6 = 0;
  int c7 = 0;
  // Same shortcut test as ringIsPrimitive, on a ring that already starts at
  // the source. skipB is the antipode of an even ring, or -1 for an odd one.
  auto shortcut = [&](const int *r, int k, int skipB) {
    for (int i = 1; i < k; ++i) {
      if (i == skipB) {
        continue;
      }
      for (int j = i + 2; j < k; ++j) {
        if (j == skipB) {
          continue;
        }
        const int sep = j - i;
        const int other = k - sep;
        const int ringDist = sep < other ? sep : other;
        if (ringDist <= 1) {
          continue;
        }
        if (oracle.shorter(r[i], r[j], ringDist)) {
          return true;
        }
      }
    }
    return false;
  };
  auto unique = [&](const int *r, int k) {
    for (int i = 0; i < k; ++i) {
      for (int j = i + 1; j < k; ++j) {
        if (r[i] == r[j]) {
          return false;
        }
      }
    }
    return true;
  };
  struct Arm {
    int a;
    int b;
  };
  auto fill = [&](int v, int lv, Arm *arms) -> int {
    if (lv <= 1) {
      arms[0] = Arm{v, -1};
      return 1;
    }
    if (lv == 2) {
      const int *ps = scr.pathBuf.data() + scr.pathFirst[static_cast<std::size_t>(v)];
      const int n = nPar[static_cast<std::size_t>(v)];
      for (int i = 0; i < n; ++i) {
        arms[i] = Arm{ps[i], -1};
      }
      return n;
    }
    int n = 0;
    const int *ps = scr.pathBuf.data() + scr.pathFirst[static_cast<std::size_t>(v)];
    const int np = nPar[static_cast<std::size_t>(v)];
    for (int i = 0; i < np; ++i) {
      const int b = ps[i];
      const int *as = scr.pathBuf.data() + scr.pathFirst[static_cast<std::size_t>(b)];
      const int na = nPar[static_cast<std::size_t>(b)];
      for (int j = 0; j < na; ++j) {
        arms[n] = Arm{as[j], b};
        ++n;
      }
    }
    return n;
  };

  for (const int p : multi) {
    const int lp = scr.lvl[static_cast<std::size_t>(p)];
    Arm armsP[kMaxPaths];
    const int gotP = fill(p, lp, armsP);
    for (int i = 0; i < gotP; ++i) {
      for (int j = i + 1; j < gotP; ++j) {
        if (lp == 2) {
          int r[4] = {src, armsP[i].a, p, armsP[j].a};
          if (unique(r, 4) && !shortcut(r, 4, 2)) {
            primitive::addRingCount(c4);
          }
        } else {
          int r[6] = {src, armsP[i].a, armsP[i].b, p, armsP[j].b, armsP[j].a};
          if (unique(r, 6) && !shortcut(r, 6, 3)) {
            primitive::addRingCount(c6);
          }
        }
      }
    }
  }
  for (std::size_t e = 0; e < odds.size(); e += 2) {
    const int p = odds[e];
    const int q = odds[e + 1];
    const int lp = scr.lvl[static_cast<std::size_t>(p)];
    if (lp == 1) {
      int r[3] = {src, p, q};
      if (unique(r, 3) && !shortcut(r, 3, -1)) {
        primitive::addRingCount(c3);
      }
      continue;
    }
    if (scr.pathCount[static_cast<std::size_t>(p)] <= 0 || scr.pathCount[static_cast<std::size_t>(q)] <= 0) {
      continue;
    }
    Arm armsP[kMaxPaths];
    Arm armsQ[kMaxPaths];
    const int gotP = fill(p, lp, armsP);
    const int gotQ = fill(q, lp, armsQ);
    for (int i = 0; i < gotP; ++i) {
      for (int j = 0; j < gotQ; ++j) {
        if (lp == 2) {
          int r[5] = {src, armsP[i].a, p, q, armsQ[j].a};
          if (unique(r, 5) && !shortcut(r, 5, -1)) {
            primitive::addRingCount(c5);
          }
        } else {
          int r[7] = {src, armsP[i].a, armsP[i].b, p, q, armsQ[j].b, armsQ[j].a};
          if (unique(r, 7) && !shortcut(r, 7, -1)) {
            primitive::addRingCount(c7);
          }
        }
      }
    }
  }

  auto add = [&](int k, int c) {
    if (c != 0 && k < static_cast<int>(hist->size())) {
      primitive::addRingCount((*hist)[static_cast<std::size_t>(k)], c);
    }
  };
  add(3, c3);
  add(4, c4);
  add(5, c5);
  add(6, c6);
  add(7, c7);
  return true;
}

template <typename Graph, typename Out, int ShellWords = 0>
void enumerateFromSource(const Graph &adjacency, const DistOracle &oracle,
                         int src, int maxDepth, int maxLvl, RingScratch &scr,
                         Out &out, const std::vector<char> *through = nullptr,
                         bool legacyPairs = false, bool skipOdd = false,
                         int minSize = primitive::minimumRingSize, RingCall call = {}) {
  const int nVertices = static_cast<int>(adjacency.size());
  // A two-word shell counts in its own file. The three-word instantiation
  // does not take this branch, and keeps the code it was tuned with.
  if constexpr (ShellWords != 3) {
    if (call.hist != nullptr && call.perAtom == nullptr && through == nullptr &&
        !legacyPairs && maxDepth <= 7 && nVertices > 0 && nVertices <= 4096) {
      int maxDeg = 0;
      for (int i = 0; i < nVertices; i++) {
        const int deg = static_cast<int>(adjacency.first[static_cast<std::size_t>(i + 1)] -
                                         adjacency.first[static_cast<std::size_t>(i)]);
        if (deg > maxDeg) {
          maxDeg = deg;
        }
      }
      if (((maxDeg + 63) >> 6) == 2) {
        countSourceShell2(adjacency.first.data(), adjacency.cols.data(), nVertices, src,
                          maxDepth, maxLvl, minSize, call.cap, call.hist,
                          gChordEpoch.load(std::memory_order_relaxed));
        return;
      }
    }
  }
  if (static_cast<int>(scr.lvl.size()) != nVertices) {
    scr.lvl.assign(static_cast<std::size_t>(nVertices), -1);
    scr.touched.clear();
  }
  // Distances use every vertex. A shortcut through an index below the
  // source does not put that vertex on the ring, and hiding it made the
  // antipode look farther than the graph distance. After the distances are
  // known, vertices below the source lose their level, so no path is
  // extended through them. Rings are still emitted only from their lowest
  // member. The updater keeps those levels.
  const bool profiling = gProfile;
  std::chrono::steady_clock::time_point tLevels, tPaths, tPairs;
  if (profiling) {
    tLevels = std::chrono::steady_clock::now();
  }
  levelsFrom(adjacency, src, maxLvl, 0, scr.lvl, scr.touched, scr.frontier,
             scr.next);
  if (through == nullptr) {
    for (const int v : scr.touched) {
      if (v < src) {
        scr.lvl[static_cast<std::size_t>(v)] = -1;
      }
    }
  } else {
    // A lower flagged vertex owns any ring that contains it. Dropping
    // its level keeps this source on the same walk as a full search
    // from the lowest flagged member. An unflagged vertex below src
    // stays, because a shortcut through it still decides primitivity.
    for (const int v : scr.touched) {
      if (v < src && (*through)[static_cast<std::size_t>(v)]) {
        scr.lvl[static_cast<std::size_t>(v)] = -1;
      }
    }
  }
#ifdef SEAMS_HAS_OPENMP
  const int phaseSlot = profiling ? std::min(omp_get_thread_num(), 63) : 0;
#else
  const int phaseSlot = 0;
#endif
  if (profiling) {
    gPhase[phaseSlot].levels += millisSince(tLevels);
    tPaths = std::chrono::steady_clock::now();
  }
  // Ice is a large sparse census: each vertex has a handful of shortest
  // paths, and copying every one of them is most of the search. The same
  // pairs can be walked from the parent at the previous level.
  if (call.cap == 0 && through == nullptr && nVertices > 4096 && call.hist != nullptr &&
      call.perAtom == nullptr && !legacyPairs && maxDepth <= 7 && oracle.hop2 &&
      countSparseShells<Graph>(adjacency, oracle, src, maxDepth, minSize, scr, call.hist)) {
    return;
  }
  const int store = legacyPairs ? 0 : maxLvl;
  // A zero cap is the single neighbour walk. The count against the cap is
  // a separate pass, taken only when this search asked for one.
  const bool stored =
      call.cap > 0
          ? shortestPathsFrom<Graph, true>(adjacency, src, scr, 0, store, call.cap)
          : shortestPathsFrom<Graph, false>(adjacency, src, scr, 0, store);
  if (!stored) {
    // The ball has too many shortest paths to pair. The level walk keeps
    // the vertices inside this ball, so it lists the same rings. The
    // updater still consumes the paths, and rebuilds them without the cap.
    if (through == nullptr && !legacyPairs && maxDepth <= 7 && nVertices <= 4096) {
      const std::size_t before = out.size();
      if (call.perAtom == nullptr) {
        enumerateChordless<Graph, Out, false, ShellWords>(
            adjacency, oracle, src, maxDepth, minSize, legacyPairs, scr.lvl, out, call.hist,
            nullptr, 0);
      } else {
        enumerateChordless<Graph, Out, true, ShellWords>(adjacency, oracle, src, maxDepth, minSize,
                                             legacyPairs, scr.lvl, out, call.hist, call.perAtom,
                                             call.perStride);
      }
      std::sort(out.begin() + static_cast<std::ptrdiff_t>(before), out.end());
      return;
    }
    shortestPathsFrom<Graph, false>(adjacency, src, scr, 0, store);
  }
  if (profiling) {
    gPhase[phaseSlot].paths += millisSince(tPaths);
    tPairs = std::chrono::steady_clock::now();
  }
  if (static_cast<int>(scr.slot.size()) != nVertices) {
    scr.slot.assign(static_cast<std::size_t>(nVertices), -1);
  }
  const bool maskDisjoint = scr.touched.size() <= 192;
  if (static_cast<int>(scr.id2.size()) != nVertices) {
    scr.id2.assign(static_cast<std::size_t>(nVertices), -1);
  }
  int at2[32];
  unsigned close2[32] = {};
  int n2 = 0;
  for (const int v : scr.touched) {
    if (scr.lvl[static_cast<std::size_t>(v)] == 2 && n2 < 32) {
      scr.id2[static_cast<std::size_t>(v)] = n2;
      at2[n2++] = v;
    }
  }
  auto within2 = [&](int x, int y) {
    if (x == y) {
      return true;
    }
    for (const int w : adjacency[static_cast<std::size_t>(x)]) {
      if (w == y) {
        return true;
      }
    }
    for (const int w : adjacency[static_cast<std::size_t>(x)]) {
      for (const int z : adjacency[static_cast<std::size_t>(w)]) {
        if (z == y) {
          return true;
        }
      }
    }
    return false;
  };
  for (int i = 0; i < n2; i++) {
    for (int j = i + 1; j < n2; j++) {
      if (within2(at2[i], at2[j])) {
        close2[i] |= 1u << j;
        close2[j] |= 1u << i;
      } else if (gProfile) {
        gOpen2++;
      }
    }
  }
  if (maskDisjoint) {
    for (int i = 0; i < static_cast<int>(scr.touched.size()); i++) {
      scr.slot[static_cast<std::size_t>(scr.touched[static_cast<std::size_t>(i)])] = i;
    }
  }
  const std::size_t first = out.size();
  auto keep = [&](std::vector<int> &r) {
    if (call.perAtom != nullptr) {
      tallyRing(r.data(), static_cast<int>(r.size()), nullptr, call.perAtom, call.perStride);
      return;
    }
    if (call.hist != nullptr && through == nullptr) {
      if (static_cast<int>(r.size()) < static_cast<int>(call.hist->size())) {
        primitive::addRingCount((*call.hist)[r.size()]);
      }
      return;
    }
    if (through != nullptr) {
      for (const int v : r) {
        if (v < src && (*through)[static_cast<std::size_t>(v)]) {
          return;
        }
      }
      std::rotate(r.begin(), std::min_element(r.begin(), r.end()), r.end());
    }
    if (r.size() > 2 && r[1] > r.back()) {
      std::reverse(r.begin() + 1, r.end());
    }
    out.push_back(r);
  };
  std::vector<int> &ring = scr.ring;
  for (const int p : scr.touched) {
    const int lp = scr.lvl[static_cast<std::size_t>(p)];
    if (lp < 1 || lp > maxLvl) {
      continue;
    }
    const int *pathsP = scr.pathBuf.data() + scr.pathFirst[static_cast<std::size_t>(p)];
    const int nP = scr.pathCount[static_cast<std::size_t>(p)];
    // Even rings: two vertex-disjoint shortest paths to an antipodal vertex
    if (2 * lp >= minSize && 2 * lp <= maxDepth) {
      if (gProfile) {
        gProfSumP += nP;
        if (nP > gProfMaxP) {
          gProfMaxP = nP;
        }
      }
      if (lp >= 4 && n2 > 0) {
        int seenKey[32];
        int nKeys = 0;
        bool open = false;
        for (int a = 0; a < nP && !open; a++) {
          const int key = scr.id2[static_cast<std::size_t>((pathsP + a * lp)[1])];
          // An unindexed distance-2 vertex can still close a primitive ring.
          if (key < 0) {
            open = true;
            break;
          }
          for (int s = 0; s < nKeys; s++) {
            const int other = seenKey[s];
            if ((close2[key] & (1u << other)) == 0) {
              open = true;
              break;
            }
          }
          if (!open && nKeys < 32) {
            seenKey[nKeys++] = key;
          }
        }
        if (!open) {
          goto odd_part;
        }
      }
      uint64_t m0[64], m1[64], m2[64];
      int key2[64];
      const bool useMask = maskDisjoint && nP <= 64;
      if (useMask) {
        for (int a = 0; a < nP; a++) {
          const int *pa = pathsP + a * lp;
          uint64_t a0 = 0, a1 = 0, a2 = 0;
          for (int i = 0; i < lp - 1; i++) {
            const int s = scr.slot[static_cast<std::size_t>(pa[i])];
            const uint64_t bit = 1ull << (s & 63);
            if (s < 64) {
              a0 |= bit;
            } else if (s < 128) {
              a1 |= bit;
            } else {
              a2 |= bit;
            }
          }
          m0[a] = a0;
          m1[a] = a1;
          m2[a] = a2;
          key2[a] = lp >= 2 ? scr.id2[static_cast<std::size_t>(pa[1])] : -1;
        }
      }
      for (int a = 0; a < nP; a++) {
        for (int b = a + 1; b < nP; b++) {
          if (gProfile) {
            gProfPathPairs++;
            if (lp >= 4) {
              gProfLp4++;
            } else {
              gProfLp3++;
            }
          }
          bool disjoint = true;
          if (useMask) {
            disjoint = ((m0[a] & m0[b]) | (m1[a] & m1[b]) | (m2[a] & m2[b])) == 0;
            if (disjoint && lp >= 4) {
              const int ix = key2[a];
              const int iy = key2[b];
              if (ix >= 0 && iy >= 0 && (close2[ix] & (1u << iy)) != 0) {
                continue;
              }
            }
          }
          const int *pa = pathsP + a * lp;
          const int *pb = pathsP + b * lp;
          if (!useMask) {
            disjoint = pa[0] != pb[0];
            for (int i = 0; disjoint && i < lp; i++) {
              const int v = pa[i];
              for (int j = 0; j < lp - 1; j++) {
                if (pb[j] == v) {
                  disjoint = false;
                  break;
                }
              }
            }
          }
          if (!disjoint) {
            continue;
          }
          ring.assign(1, src);
          for (int i = 0; i < lp; i++) {
            ring.push_back(pa[i]);
          }
          for (int i = lp - 2; i >= 0; i--) {
            ring.push_back(pb[i]);
          }
          if (ringOwnedBySource(ring, src, through)) {
            if (gProfile) {
              gProfTestN++;
            }
            if (ringIsPrimitive(oracle, ring, legacyPairs ? -1 : 0,
                                legacyPairs ? -1 : lp)) {
              keep(ring);
            }
          }
        }
      }
    }
  odd_part:
    // Odd rings: an antipodal edge between two vertices at the same level
    if (!skipOdd && 2 * lp + 1 >= minSize && 2 * lp + 1 <= maxDepth) {
      for (const int q : adjacency[static_cast<std::size_t>(p)]) {
        if (q <= p || q >= nVertices || scr.lvl[static_cast<std::size_t>(q)] != lp) {
          continue;
        }
        const int *pathsQ = scr.pathBuf.data() + scr.pathFirst[static_cast<std::size_t>(q)];
        for (int a = 0; a < nP; a++) {
          for (int b = 0; b < scr.pathCount[static_cast<std::size_t>(q)]; b++) {
            if (gProfile) {
              gProfOddPairs++;
            }
            const int *pa = pathsP + a * lp;
            const int *pb = pathsQ + b * lp;
            bool disjoint = true;
            for (int i = 0; disjoint && i < lp; i++) {
              const int v = pa[i];
              for (int j = 0; j < lp; j++) {
                if (pb[j] == v) {
                  disjoint = false;
                  break;
                }
              }
            }
            if (!disjoint) {
              continue;
            }
            ring.assign(1, src);
            for (int i = 0; i < lp; i++) {
              ring.push_back(pa[i]);
            }
            for (int i = lp - 1; i >= 0; i--) {
              ring.push_back(pb[i]);
            }
            if (ringOwnedBySource(ring, src, through) &&
                ringIsPrimitive(oracle, ring, legacyPairs ? -1 : 0, -1)) {
              keep(ring);
            }
          }
        }
      }
    }
  }
  if (profiling) {
    gPhase[phaseSlot].pairs += millisSince(tPairs);
  }
  for (int i = 0; i < n2; i++) {
    scr.id2[static_cast<std::size_t>(at2[i])] = -1;
  }
  if (through == nullptr) {
    const auto tSort = profiling ? std::chrono::steady_clock::now()
                                 : std::chrono::steady_clock::time_point{};
    std::sort(out.begin() + static_cast<std::ptrdiff_t>(first), out.end());
    if (profiling) {
      gPhase[phaseSlot].sort += millisSince(tSort);
    }
  }
}

#ifdef SEAMS_HAS_OPENMP
// Kept out of the one-thread search. A pool per atom on ice is empty,
// and walking it is slower than searching; one scratch pool per thread
// is enough because a census does not read the lists back.
template <typename Graph>
__attribute__((noinline, cold)) void
sparseCensusTeam(const Graph &adjacency, const DistOracle &oracle,
                 const std::vector<int> &from, int maxDepth, int maxLvl,
                 bool legacy, bool skipOdd, int minSize, std::vector<int> *hist,
                 RingCall call, int nThreads) {
  const int nFrom = static_cast<int>(from.size());
  std::vector<std::vector<int>> threadHists(
      static_cast<std::size_t>(nThreads), std::vector<int>(hist->size(), 0));
  seams::RegionErrors errors;
#pragma omp parallel num_threads(nThreads)
  {
    thread_local RingScratch scratch;
    RingPool scratchPool;
    RingCall local = call;
    local.hist = &threadHists[static_cast<std::size_t>(omp_get_thread_num())];
#pragma omp for schedule(guided)
    for (int k = 0; k < nFrom; k++) {
      errors.run([&] {
        enumerateFromSource(adjacency, oracle, from[static_cast<std::size_t>(k)], maxDepth,
                            maxLvl, scratch, scratchPool, nullptr, legacy, skipOdd, minSize,
                            local);
      });
    }
  }
  errors.rethrow();
  for (const auto &h : threadHists) {
    for (std::size_t i = 0; i < hist->size(); i++) {
      primitive::addRingCount((*hist)[i], h[i]);
    }
  }
}
#endif

} // namespace

/**
 * @details Returns the primitive (shortest-path) rings, by index, given a
 *  neighbour list (also by index) and the largest ring size sought.
 *
 *  The construction follows Yuan and Cormack (Comput. Mater. Sci. 24, 343,
 *  2002): every member of a primitive ring sits at a graph distance from any
 *  other member equal to their separation around the ring, so each arc of the
 *  ring is a shortest path from any member taken as a source. A ring of even
 *  size @f$2L@f$ is therefore a source vertex plus two vertex-disjoint
 *  shortest paths to a vertex at level @f$L@f$; a ring of odd size
 *  @f$2L+1@f$ closes instead over an edge joining two vertices both at level
 *  @f$L@f$. Candidates are built only from shortest paths, and each ring is
 *  enumerated exactly once by restricting the search to its lowest-indexed
 *  member, so the output carries no duplicates by construction.
 *
 *  Candidates are then kept or dropped by the same criterion Franzblau's
 *  filter applied: no pair of members may be joined through the graph by
 *  fewer edges than around the ring. On a cycle of length at most 7 that
 *  question is a walk of one or two edges, read from the adjacency rows.
 *  Longer cycles use one bounded neighbourhood per vertex. Pairs that sit
 *  on a shortest path out of the source, and on an even cycle the antipode,
 *  are not tested again.
 *
 *  Each ring starts at its lowest-indexed member and runs toward the lesser
 *  of that member's two ring neighbours, and the rings are sorted
 *  lexicographically: the output depends on the graph alone, not on the
 *  order of the neighbour rows.
 *
 *  primitive::countAllRingsFromIndex and primitive::removeNonSPrings remain
 *  available and produce the same ring set by the generate-then-filter route.
 * @param[in] nList Row-ordered neighbour list by index (and NOT the atom ID)
 * @param[in] maxDepth The largest ring size to search for. Rings larger than
 *  maxDepth are not generated.
 * @return A vector of vectors of the rings; each ring contains the atom
 *  indices of the ring members.
 */
//! Ring sizes instead of rings: searchPacked fills counts[s] for s < len
//! and returns no rings.
struct SizeCounts {
  int *counts = nullptr;
  int len = 0;
};

static std::vector<std::vector<int>>
searchPacked(PackedRows adjacency, int maxDepth, const std::vector<char> &sources,
             bool legacy, SizeCounts sizes = {}, int minSize = primitive::minimumRingSize,
             std::vector<int> *hist = nullptr, int forcedCap = -1,
             int *perAtom = nullptr, int perStride = 0);

#ifdef SEAMS_HAS_OPENMP
//! Ring sizes held by the per-source pools, summed over the team.
static void countSizes(RingPool *pools, int nPools, int use, SizeCounts sizes) {
  for (int i = 0; i < sizes.len; i++) {
    sizes.counts[i] = 0;
  }
  seams::RegionErrors errors;
#pragma omp parallel num_threads(use) if (use > 1 && !omp_in_parallel())
  {
    std::vector<long long> local;
    errors.run([&] { local.assign(static_cast<std::size_t>(sizes.len), 0); });
#pragma omp for schedule(static) nowait
    for (int k = 0; k < nPools; k++) {
      for (const auto &ring : pools[k]) {
        const std::size_t size = ring.size();
        if (size < local.size()) {
          local[size] += 1;
        }
      }
    }
#pragma omp critical(seams_ring_sizes)
    errors.run([&] {
      for (int i = 0; i < sizes.len; i++) {
        primitive::addRingCount(sizes.counts[i],
                                local[static_cast<std::size_t>(i)]);
      }
    });
  }
  errors.rethrow();
}
#endif

// A four-ring census. The adjacent pairs among one vertex's arms are a
// popcount of the shell rows, so the pair walk is not repeated.
int countFourShell(const std::vector<int> &L2, const std::uint64_t *shellArms,
                   const std::uint64_t *shellAdj, int lwords) {
  int c4 = 0;
  for (const int b : L2) {
    const std::uint64_t *arms =
        shellArms + static_cast<std::size_t>(b) * static_cast<std::size_t>(lwords);
    int n = 0;
    for (int w = 0; w < lwords; w++) {
      n += std::popcount(arms[w]);
    }
    if (n < 2) {
      continue;
    }
    std::int64_t cuts = 0;
    for (int w = 0; w < lwords; w++) {
      std::uint64_t word = arms[w];
      const int base = w << 6;
      while (word != 0) {
        const int ra = base + std::countr_zero(word);
        word &= word - 1;
        const std::uint64_t *ba =
            shellAdj + static_cast<std::size_t>(ra) * static_cast<std::size_t>(lwords);
        int hit = 0;
        for (int k = 0; k < lwords; k++) {
            hit += std::popcount(ba[k] & arms[k]);
        }
        cuts += hit;
      }
    }
    primitive::addRingCount(c4, static_cast<std::int64_t>(n) * (n - 1) / 2 -
                                    cuts / 2);
  }
  return c4;
}

[[gnu::noinline]] PackedRows vectorNeighbourRows(
    const std::vector<std::vector<int>> &nList, int nVertices, int use) {
  std::vector<std::vector<int>> uniq(static_cast<std::size_t>(nVertices));
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(use) if (use > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < nVertices; i++) {
    errors.run([&] {
      if (nList[static_cast<std::size_t>(i)].size() <= 1) {
        return;
      }
      auto &row = uniq[static_cast<std::size_t>(i)];
      row.reserve(nList[static_cast<std::size_t>(i)].size() - 1);
      for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size(); k++) {
        const int j = nList[static_cast<std::size_t>(i)][k];
        if (j < 0 || j >= nVertices || j == i) {
          continue;
        }
        if (std::find(row.begin(), row.end(), j) == row.end()) {
          row.push_back(j);
        }
      }
      if (row.size() > 1) {
        std::sort(row.begin(), row.end());
      }
    });
  }
  errors.rethrow();
  PackedRows adjacency;
  adjacency.first.assign(static_cast<std::size_t>(nVertices) + 1, 0);
  for (int i = 0; i < nVertices; i++) {
    adjacency.first[static_cast<std::size_t>(i) + 1] =
        adjacency.first[static_cast<std::size_t>(i)] +
        static_cast<std::size_t>(uniq[static_cast<std::size_t>(i)].size());
  }
  adjacency.cols.resize(adjacency.first[static_cast<std::size_t>(nVertices)]);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(use) if (use > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < nVertices; i++) {
    const auto &row = uniq[static_cast<std::size_t>(i)];
    if (!row.empty()) {
      std::copy(row.begin(), row.end(),
                adjacency.cols.begin() +
                    static_cast<std::ptrdiff_t>(adjacency.first[static_cast<std::size_t>(i)]));
    }
  }
  return adjacency;
}

[[gnu::noinline]] PackedRows teamNeighbourRows(
    const std::vector<std::vector<int>> &nList, int nVertices, int use) {
  PackedRows adjacency;
  adjacency.first.assign(static_cast<std::size_t>(nVertices) + 1, 0);
  // Partners land in one array, sorted per row. A vector per atom made
  // this copy wait on the allocator, and the wait was longer after the
  // cell list than after linkcell. The stack buffer covers a cutoff
  // shell; a longer row falls back to the heap for that atom only.
  auto uniqueInto = [&](int i, int *dst, int cap, int *nOut) -> bool {
    const auto &src = nList[static_cast<std::size_t>(i)];
    int n = 0;
    for (std::size_t k = 1; k < src.size(); ++k) {
      const int j = src[k];
      if (j < 0 || j >= nVertices || j == i) {
        continue;
      }
      bool seen = false;
      for (int t = 0; t < n; ++t) {
        if (dst[t] == j) {
          seen = true;
          break;
        }
      }
      if (seen) {
        continue;
      }
      if (n == cap) {
        return false;
      }
      dst[n++] = j;
    }
    if (n > 1) {
      std::sort(dst, dst + n);
    }
    *nOut = n;
    return true;
  };
  std::vector<int> degree(static_cast<std::size_t>(nVertices), 0);
  // One thread appends sorted rows into one buffer. A second walk and a
  // vector per atom both cost more than this pass on a single core.
  if (use <= 1) {
    std::vector<int> scratch;
    scratch.reserve(static_cast<std::size_t>(std::max(nVertices, 0)) * 4);
    for (int i = 0; i < nVertices; ++i) {
      if (nList[static_cast<std::size_t>(i)].size() <= 1) {
        continue;
      }
      int tmp[256];
      int n = 0;
      if (!uniqueInto(i, tmp, 256, &n)) {
        std::vector<int> extra;
        extra.reserve(nList[static_cast<std::size_t>(i)].size());
        for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size(); ++k) {
          const int j = nList[static_cast<std::size_t>(i)][k];
          if (j < 0 || j >= nVertices || j == i) {
            continue;
          }
          if (std::find(extra.begin(), extra.end(), j) == extra.end()) {
            extra.push_back(j);
          }
        }
        if (extra.size() > 1) {
          std::sort(extra.begin(), extra.end());
        }
        scratch.insert(scratch.end(), extra.begin(), extra.end());
        n = static_cast<int>(extra.size());
      } else if (n > 0) {
        scratch.insert(scratch.end(), tmp, tmp + n);
      }
      degree[static_cast<std::size_t>(i)] = n;
    }
    for (int i = 0; i < nVertices; ++i) {
      adjacency.first[static_cast<std::size_t>(i) + 1] =
          adjacency.first[static_cast<std::size_t>(i)] + static_cast<std::size_t>(degree[static_cast<std::size_t>(i)]);
    }
    adjacency.cols = std::move(scratch);
    return adjacency;
  }
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(use) if (!omp_in_parallel())
#endif
  for (int i = 0; i < nVertices; i++) {
    errors.run([&] {
      if (nList[static_cast<std::size_t>(i)].size() <= 1) {
        return;
      }
      int tmp[256];
      int n = 0;
      if (!uniqueInto(i, tmp, 256, &n)) {
        std::vector<int> extra;
        extra.reserve(nList[static_cast<std::size_t>(i)].size());
        for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size(); ++k) {
          const int j = nList[static_cast<std::size_t>(i)][k];
          if (j < 0 || j >= nVertices || j == i) {
            continue;
          }
          if (std::find(extra.begin(), extra.end(), j) == extra.end()) {
            extra.push_back(j);
          }
        }
        n = static_cast<int>(extra.size());
      }
      degree[static_cast<std::size_t>(i)] = n;
    });
  }
  errors.rethrow();
  for (int i = 0; i < nVertices; i++) {
    adjacency.first[static_cast<std::size_t>(i + 1)] = adjacency.first[static_cast<std::size_t>(i)] + static_cast<std::size_t>(degree[static_cast<std::size_t>(i)]);
  }
  adjacency.cols.resize(adjacency.first[static_cast<std::size_t>(nVertices)]);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(use) if (!omp_in_parallel())
#endif
  for (int i = 0; i < nVertices; i++) {
    errors.run([&] {
      const int n = degree[static_cast<std::size_t>(i)];
      if (n <= 0) {
        return;
      }
      int *dst = adjacency.cols.data() + adjacency.first[static_cast<std::size_t>(i)];
      if (n <= 256) {
        int got = 0;
        uniqueInto(i, dst, 256, &got);
      } else {
        std::vector<int> extra;
        extra.reserve(static_cast<std::size_t>(n));
        for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size(); ++k) {
          const int j = nList[static_cast<std::size_t>(i)][k];
          if (j < 0 || j >= nVertices || j == i) {
            continue;
          }
          if (std::find(extra.begin(), extra.end(), j) == extra.end()) {
            extra.push_back(j);
          }
        }
        std::sort(extra.begin(), extra.end());
        std::copy(extra.begin(), extra.end(), dst);
      }
    });
  }
  errors.rethrow();
  return adjacency;
}


static std::vector<std::vector<int>>
searchRings(const std::vector<std::vector<int>> &nList, int maxDepth,
            const std::vector<char> &sources, bool legacy,
            primitive::RingRows rows = primitive::RingRows::Auto, int minSize = primitive::minimumRingSize,
            std::vector<int> *hist = nullptr, int forcedCap = -1,
            int *perAtomCounts = nullptr, int perStride = 0) {
  const seams::CallerOnly alone(ringsAlone(nList, 1));
  const auto adjStart = std::chrono::steady_clock::now();
  const int nVertices = static_cast<int>(nList.size());
  int use = 1;
#ifdef SEAMS_HAS_OPENMP
  if (!omp_in_parallel()) {
    use = std::max(1, omp_get_max_threads());
  }
#endif
  if (use > 1) {
    const int fit = nVertices / seams::solo::ringShare;
    if (fit < use) {
      use = std::max(fit, 1);
    }
  }
  const bool serial = use <= 1;
  // One thread packs sorted rows in a single pass. Several threads use
  // the same packed rows. The per-atom vectors stay available so a test
  // can check that both builders return the same rings.
  const bool perAtom = rows == primitive::RingRows::Vectors;
  PackedRows adjacency =
      perAtom ? vectorNeighbourRows(nList, nVertices, use)
              : teamNeighbourRows(nList, nVertices,
                                  (serial && rows != primitive::RingRows::Packed) ? 1 : use);
  gRingSplit.adj_ms = millisSince(adjStart);
  return searchPacked(std::move(adjacency), maxDepth, sources, legacy, {}, minSize,
                      hist, forcedCap, perAtomCounts, perStride);
}

std::vector<std::vector<int>>
primitive::ringNetwork(const std::vector<std::vector<int>> &nList, int maxDepth) {
  return searchRings(nList, maxDepth, std::vector<char>(), false);
}

std::vector<std::vector<int>>
primitive::ringNetwork(const std::vector<std::vector<int>> &nList, int maxDepth,
                       primitive::RingRows rows) {
  return searchRings(nList, maxDepth, std::vector<char>(), false, rows);
}

std::vector<std::vector<int>>
primitive::ringNetworkMinSize(const std::vector<std::vector<int>> &nList, int maxDepth,
                              int minDepth) {
  minDepth = std::max(minDepth, minimumRingSize);
  return searchRings(nList, maxDepth, std::vector<char>(), false,
                     primitive::RingRows::Auto, minDepth);
}

std::vector<std::vector<int>>
primitive::ringNetworkBalls(const std::vector<std::vector<int>> &nList, int maxDepth) {
  return searchRings(nList, maxDepth, std::vector<char>(), true);
}

namespace primitive {
std::vector<int> ringCensusCounts(const std::vector<std::vector<int>> &nList, int maxDepth) {
  std::vector<int> hist(static_cast<std::size_t>(std::max(maxDepth, 0)) + 1, 0);
  const auto rings = searchRings(nList, maxDepth, std::vector<char>(), false,
                                 RingRows::Auto, 3, &hist, -1);
  for (const auto &ring : rings) {
    if (ring.size() < hist.size()) {
      primitive::addRingCount(hist[ring.size()]);
    }
  }
  return hist;
}

std::vector<std::vector<int>>
ringNetworkAtCap(const std::vector<std::vector<int>> &nList, int maxDepth, int cap) {
  return searchRings(nList, maxDepth, std::vector<char>(), false, RingRows::Auto, 3,
                     nullptr, cap);
}

std::vector<int> atomRingSizeCounts(const std::vector<std::vector<int>> &nList, int maxDepth) {
  const int n = static_cast<int>(nList.size());
  const int stride = std::max(maxDepth, 0) + 1;
  std::vector<int> counts(static_cast<std::size_t>(std::max(n, 0)) *
                              static_cast<std::size_t>(stride),
                          0);
  if (n == 0 || maxDepth < 3) {
    return counts;
  }
  (void)searchRings(nList, maxDepth, std::vector<char>(), false, RingRows::Auto, 3, nullptr,
                    -1, counts.data(), stride);
  return counts;
}
} // namespace primitive

//! Packed rows of a CSR graph, each row sorted.
static PackedRows csrRows(const std::vector<int> &offsets, const std::vector<int> &cols) {
  PackedRows adjacency;
  const int nRows = static_cast<int>(offsets.size()) - 1;
  adjacency.first.resize(offsets.size());
  adjacency.cols.resize(cols.size());
  std::size_t *first = adjacency.first.data();
  int *dst = adjacency.cols.data();
  const int *src = cols.data();
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nRows >= 2048 && !omp_in_parallel())
#endif
  for (int i = 0; i < nRows; ++i) {
    const int a = offsets[static_cast<std::size_t>(i)];
    const int b = offsets[static_cast<std::size_t>(i) + 1];
    first[i] = static_cast<std::size_t>(a);
    std::copy(src + a, src + b, dst + a);
    std::sort(dst + a, dst + b);
  }
  first[nRows] = static_cast<std::size_t>(offsets[static_cast<std::size_t>(nRows)]);
  return adjacency;
}

std::vector<std::vector<int>>
primitive::ringNetwork(const std::vector<int> &offsets, const std::vector<int> &cols,
                       int maxDepth, const std::vector<char> &sources) {
  const seams::CallerOnly alone(seams::solo::rings(offsets));
  const seams::PinSession placed;
  seams::adoptThreads();
  if (offsets.size() < 2) {
    return {};
  }
  PackedRows adjacency = csrRows(offsets, cols);
  gRingSplit.adj_ms = 0;
  return searchPacked(std::move(adjacency), maxDepth, sources, false);
}

std::vector<std::vector<int>>
primitive::ringNetworkMinSize(const std::vector<int> &offsets,
                              const std::vector<int> &cols, int maxDepth,
                              int minDepth) {
  const seams::CallerOnly alone(seams::solo::rings(offsets));
  const seams::PinSession placed;
  seams::adoptThreads();
  minDepth = std::max(minDepth, minimumRingSize);
  if (offsets.size() < 2) {
    return {};
  }
  PackedRows adjacency = csrRows(offsets, cols);
  gRingSplit.adj_ms = 0;
  return searchPacked(std::move(adjacency), maxDepth, {}, false, {}, minDepth);
}

std::vector<std::vector<int>>
primitive::ringNetworkSymmetrized(const std::vector<int> &offsets,
                                  const std::vector<int> &cols, int maxDepth) {
  if (offsets.empty() || offsets.front() != 0) {
    throw std::invalid_argument("CSR offsets must start at zero");
  }
  const int n = static_cast<int>(offsets.size()) - 1;
  if (offsets.back() < 0 ||
      static_cast<std::size_t>(offsets.back()) != cols.size()) {
    throw std::invalid_argument("CSR offsets do not span the columns");
  }
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const int begin = offsets[static_cast<std::size_t>(i)];
    const int end = offsets[static_cast<std::size_t>(i) + 1];
    if (begin < 0 || end < begin ||
        static_cast<std::size_t>(end) > cols.size()) {
      throw std::invalid_argument("CSR offsets are not monotone");
    }
    for (int k = begin; k < end; ++k) {
      const int j = cols[static_cast<std::size_t>(k)];
      if (j < 0 || j >= n) {
        throw std::invalid_argument("CSR column is outside the graph");
      }
      if (j == i) {
        continue;
      }
      rows[static_cast<std::size_t>(i)].push_back(j);
      rows[static_cast<std::size_t>(j)].push_back(i);
    }
  }
  std::vector<int> undirectedOffsets(static_cast<std::size_t>(n) + 1, 0);
  std::vector<int> undirectedCols;
  for (int i = 0; i < n; ++i) {
    auto &row = rows[static_cast<std::size_t>(i)];
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
    undirectedCols.insert(undirectedCols.end(), row.begin(), row.end());
    undirectedOffsets[static_cast<std::size_t>(i) + 1] =
        static_cast<int>(undirectedCols.size());
  }
  return primitive::ringNetwork(undirectedOffsets, undirectedCols, maxDepth);
}

std::vector<int>
primitive::ringSizeHistogram(const std::vector<std::vector<int>> &rings,
                             int maxDepth) {
  if (maxDepth < 0) {
    throw std::invalid_argument("maximum ring size is negative");
  }
  std::vector<int> counts(static_cast<std::size_t>(maxDepth) + 1, 0);
  for (const auto &ring : rings) {
    if (ring.size() < counts.size()) {
      primitive::addRingCount(counts[ring.size()]);
    }
  }
  return counts;
}

void primitive::ringSizeCounts(const std::vector<int> &offsets, const std::vector<int> &cols,
                               int maxDepth, int *counts, int countsLen) {
  for (int i = 0; i < countsLen; i++) {
    counts[i] = 0;
  }
  const seams::CallerOnly alone(seams::solo::rings(offsets));
  const seams::PinSession placed;
  seams::adoptThreads();
  if (offsets.size() < 2 || countsLen <= 0) {
    return;
  }
  PackedRows adjacency = csrRows(offsets, cols);
  gRingSplit.adj_ms = 0;
  (void)searchPacked(std::move(adjacency), maxDepth, std::vector<char>(), false,
                     SizeCounts{counts, countsLen});
}

void primitive::forEachRing(const std::vector<int> &offsets, const std::vector<int> &cols,
                            int maxDepth, void (*visitor)(const int *ring, int len, void *ctx),
                            void *ctx) {
  const seams::CallerOnly alone(seams::solo::rings(offsets));
  const seams::PinSession placed;
  seams::adoptThreads();
  if (offsets.size() < 2 || maxDepth < minimumRingSize || visitor == nullptr) {
    return;
  }
  PackedRows adjacency = csrRows(offsets, cols);
  const int nVertices = static_cast<int>(adjacency.size());
  if (nVertices == 0) {
    return;
  }
  const int maxLvl = maxDepth / 2;
  const int radius = std::max(maxLvl - 1, 1);
  const bool hopOnly = maxLvl <= 3;
  const bool meet = maxLvl == 5;
  bool skipOdd = false;
  {
    std::vector<std::int8_t> color(static_cast<std::size_t>(nVertices), -1);
    std::vector<int> queue;
    bool bipartite = true;
    for (int s = 0; bipartite && s < nVertices; s++) {
      if (color[static_cast<std::size_t>(s)] >= 0) {
        continue;
      }
      color[static_cast<std::size_t>(s)] = 0;
      queue.assign(1, s);
      for (std::size_t q = 0; bipartite && q < queue.size(); q++) {
        const int u = queue[q];
        const std::int8_t cu = color[static_cast<std::size_t>(u)];
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w < 0 || w >= nVertices) {
            continue;
          }
          std::int8_t &cw = color[static_cast<std::size_t>(w)];
          if (cw < 0) {
            cw = static_cast<std::int8_t>(1 - cu);
            queue.push_back(w);
          } else if (cw == cu) {
            bipartite = false;
            break;
          }
        }
      }
    }
    skipOdd = bipartite;
  }
  const RingCall call{nullptr, capForGraph(adjacency)};
  BoundedBalls balls;
  if (!hopOnly) {
    std::vector<int> all(static_cast<std::size_t>(nVertices));
    std::iota(all.begin(), all.end(), 0);
    balls.fillList(adjacency, meet ? 2 : radius, all);
  }
  DistOracle oracle;
  oracle.adj = &adjacency;
  oracle.balls = hopOnly ? nullptr : &balls;
  oracle.bits = nullptr;
  oracle.hop2 = maxLvl <= 5;
  oracle.meet4 = meet;

  RingScratch scratch;
  RingPool pool;
  for (int src = 0; src < nVertices; ++src) {
    pool.reset();
    enumerateFromSource(adjacency, oracle, src, maxDepth, maxLvl, scratch, pool,
                        nullptr, false, skipOdd, minimumRingSize, call);
    for (const auto &ring : pool) {
      visitor(ring.data(), static_cast<int>(ring.size()), ctx);
    }
  }
}

/**
 * @details The rings of the whole search whose lowest-indexed member is
 *  flagged in @a sources, in the same order; an empty mask flags every
 *  vertex. Balls are filled only within maxDepth/2 hops of a flagged
 *  vertex, where the members of its rings lie.
 */
static std::vector<std::vector<int>>
searchPacked(PackedRows adjacency, int maxDepth, const std::vector<char> &sources,
             bool legacy, SizeCounts sizes, int minSize, std::vector<int> *hist,
             int forcedCap, int *perAtom, int perStride) {
  const seams::CallerOnly alone(ringsAlone(adjacency, 0));
  const seams::PinSession placed;
  seams::adoptThreads();
  gProfile = false;
  if (const char *prof = std::getenv("SEAMS_RING_PROFILE")) {
    gProfile = prof[0] == '1';
  }
  for (auto &slot : gPhase) {
    slot = {};
  }
  gProfLevels = gProfPaths = gProfPairs = gProfTestMs = gProfOdd = 0;
  gProfPathPairs = gProfTestN = gProfOddPairs = gProfSumP = gProfLp3 = gProfLp4 = gOpen2 = 0;
  gProfMaxP = 0;
  std::vector<std::vector<int>> rings;
  const int nVertices = static_cast<int>(adjacency.size());
  if (maxDepth < 3 || nVertices == 0) {
    return rings;
  }

  // A size-6 search never takes this branch.
  // The store path allows 60 million rings.
  // The 2.75 A depth-6 list of 51332472 rings is kept.
  if (hist == nullptr && perAtom == nullptr && sizes.counts == nullptr &&
      !legacy && forcedCap < 0 && minSize <= 5 && maxDepth >= 5) {
    bool full = sources.empty();
    if (!full && static_cast<int>(sources.size()) >= nVertices) {
      full = true;
      for (int v = 0; full && v < nVertices; ++v) {
        if (sources[static_cast<std::size_t>(v)] == 0) {
          full = false;
        }
      }
    }
    if (full && maxRowDegree(adjacency) > 64) {
      std::vector<int> counts(static_cast<std::size_t>(maxDepth) + 1, 0);
      PackedRows copy = adjacency;
      try {
        (void)searchPacked(std::move(copy), maxDepth, sources, false, {}, minSize,
                           &counts, -1, nullptr, 0);
      } catch (const std::overflow_error &) {
        // One ring size alone passed the int range.
        // That count is above the store-path limit.
        throw std::bad_alloc();
      }
      std::size_t total = 0;
      for (int count : counts) {
        total += static_cast<std::size_t>(count);
      }
      if (total > kStoredListLimit) {
        throw std::bad_alloc();
      }
    }
  }

  // A thread wants about 80 vertices before the fork pays. Past that the
  // enumeration is most of a signature call. Asking for more threads than
  // the graph can feed makes the wide cell slower than a narrower one.
  int team = 1;
#ifdef SEAMS_HAS_OPENMP
  if (!omp_in_parallel()) {
    team = std::max(1, omp_get_max_threads());
  }
#endif
  int use = team;
  if (use > 1) {
    const int fit = nVertices / seams::solo::ringShare;
    if (fit < use) {
      use = std::max(fit, 1);
    }
  }
  const bool serial = use <= 1;
  const auto phaseWall0 = std::chrono::steady_clock::now();
  const std::uint64_t phaseTsc0 = gTimePrimitive ? readTsc() : 0;
  const auto noteRate = [&]() {
    if (!gTimePrimitive) {
      return;
    }
    const double ms = millisSince(phaseWall0);
    const std::uint64_t cycles = readTsc() - phaseTsc0;
    if (ms > 0.0) {
      gTscPerMs = static_cast<double>(cycles) / ms;
    }
  };
  const auto emitProfile = [&]() {
    if (const char *prof = std::getenv("SEAMS_RING_PROFILE")) {
      if (prof[0] != '1') {
        return;
      }
      double levels = 0, paths = 0, pairs = 0, sort = 0;
      for (const auto &slot : gPhase) {
        levels += slot.levels;
        paths += slot.paths;
        pairs += slot.pairs;
        sort += slot.sort;
      }
      std::fprintf(stderr,
                   "profile balls_ms %.3f enum_ms %.3f merge_ms %.3f "
                   "levels_ms %.3f paths_ms %.3f pairs_ms %.3f sort_ms %.3f "
                   "path_pairs %lld tests %lld odd_pairs %lld sum_p %lld max_p %d "
                   "lp3 %lld lp4 %lld open2 %lld\n",
                   gRingSplit.balls_ms, gRingSplit.enumerate_ms, gRingSplit.merge_ms, levels,
                   paths, pairs, sort, gProfPathPairs, gProfTestN, gProfOddPairs, gProfSumP,
                   gProfMaxP, gProfLp3, gProfLp4, gOpen2);
    }
  };

  const int maxLvl = maxDepth / 2;
  const int radius = std::max(maxLvl - 1, 1);
  // Ring distance on a cycle of length <= maxDepth is at most maxLvl.
  // A strict shortcut is then a walk of length <= maxLvl - 1. When that
  // bound is 2 (maxDepth <= 7), adjacency answers every query the
  // primitivity test asks, and the ball table is dead work.
  const bool hopOnly = !legacy && maxLvl <= 3;
  // Radius 3 (rings of size 8 and 9) was slower as a bitset than as the
  // sorted pair table, on one thread and on eight, at 110592 molecules of
  // ice Ic. Radius 4 (rings of size 10) is faster as the bitset. Pairs at
  // ring distance at most 3 still read the adjacency rows in both cases.
  // Radius 4 was the expensive ball. A radius-2 pair table answers every
  // shortcut of a ring of size 10: distance 3 is a neighbour at distance
  // 2, and distance 4 is a vertex in both balls.
  const bool meet = !legacy && maxLvl == 5;
  std::vector<int> from;
  for (int v = 0; v < nVertices; v++) {
    if (sources.empty() || (v < static_cast<int>(sources.size()) && sources[static_cast<std::size_t>(v)])) {
      from.push_back(v);
    }
  }
  // Ice and the other sparse frames never enter the cap pass.
  const RingCall call{hist, forcedCap < 0 ? capForGraph(adjacency) : forcedCap, perAtom,
                      perStride};
  // One shell width for the whole frame. Three words is the dense crystal;
  // a narrower frame keeps the general five-ring loop.
  int shellWords = 0;
  if (forcedCap < 0 && call.cap > 0) {
    std::size_t maxDeg = 0;
    for (std::size_t i = 0; i < adjacency.size(); i++) {
      const auto row = adjacency[i];
      maxDeg = std::max(maxDeg, static_cast<std::size_t>(row.end() - row.begin()));
    }
    shellWords = static_cast<int>((maxDeg + 63) >> 6);
  }
  // One bit image per thread, not one per source and not one shared by
  // the team. A shared image is reread from every core; a fresh image
  // per source repeats the same walk hundreds of times.
  if (call.cap > 0 && nVertices > 0 && nVertices <= 4096) {
    int next = gChordEpoch.load(std::memory_order_relaxed) + 1;
    if (next == 0) {
      next = 1;
    }
    gChordEpoch.store(next, std::memory_order_relaxed);
  }
  BoundedBalls balls;
  BitBalls bits;
  // Per search, not process-global: concurrent searches on other graphs
  // must not change which ring parities this one enumerates.
  bool skipOdd = false;
  if (!legacy) {
    std::vector<std::int8_t> color(static_cast<std::size_t>(nVertices), -1);
    std::vector<int> queue;
    bool bipartite = true;
    for (int s = 0; bipartite && s < nVertices; s++) {
      if (color[static_cast<std::size_t>(s)] >= 0) {
        continue;
      }
      color[static_cast<std::size_t>(s)] = 0;
      queue.assign(1, s);
      for (std::size_t q = 0; bipartite && q < queue.size(); q++) {
        const int u = queue[q];
        const std::int8_t cu = color[static_cast<std::size_t>(u)];
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w < 0 || w >= nVertices) {
            continue;
          }
          std::int8_t &cw = color[static_cast<std::size_t>(w)];
          if (cw < 0) {
            cw = static_cast<std::int8_t>(1 - cu);
            queue.push_back(w);
          } else if (cw == cu) {
            bipartite = false;
            break;
          }
        }
      }
    }
    skipOdd = bipartite;
  }
  const auto ballStart = std::chrono::steady_clock::now();
  if (hopOnly) {
    gUsedBalls = 0;
    gRingSplit.ball_count_ms = 0;
    gRingSplit.ball_fill_ms = 0;
    gRingSplit.balls_ms = 0;
  } else if (meet) {
    gUsedBalls = 3;
    std::vector<int> reach = from;
    if (static_cast<int>(from.size()) != nVertices) {
      std::vector<int> lvl(static_cast<std::size_t>(nVertices), -1);
      for (const int v : from) {
        lvl[static_cast<std::size_t>(v)] = 0;
      }
      for (std::size_t k = 0; k < reach.size(); k++) {
        const int u = reach[k];
        if (lvl[static_cast<std::size_t>(u)] == maxLvl) {
          continue;
        }
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w >= 0 && w < nVertices && lvl[static_cast<std::size_t>(w)] == -1) {
            lvl[static_cast<std::size_t>(w)] = lvl[static_cast<std::size_t>(u)] + 1;
            reach.push_back(w);
          }
        }
      }
    }
    balls.fillList(adjacency, 2, reach);
    gRingSplit.ball_count_ms = 0;
    gRingSplit.ball_fill_ms = millisSince(ballStart);
    gRingSplit.balls_ms = gRingSplit.ball_fill_ms;
  } else {
    gUsedBalls = 1;
    if (static_cast<int>(from.size()) == nVertices) {
      balls.fillList(adjacency, radius, from);
    } else {
      std::vector<int> lvl(static_cast<std::size_t>(nVertices), -1);
      std::vector<int> reached = from;
      for (const int v : from) {
        lvl[static_cast<std::size_t>(v)] = 0;
      }
      for (std::size_t k = 0; k < reached.size(); k++) {
        const int u = reached[k];
        if (lvl[static_cast<std::size_t>(u)] == maxLvl) {
          continue;
        }
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w >= 0 && w < nVertices && lvl[static_cast<std::size_t>(w)] == -1) {
            lvl[static_cast<std::size_t>(w)] = lvl[static_cast<std::size_t>(u)] + 1;
            reached.push_back(w);
          }
        }
      }
      balls.fillList(adjacency, radius, reached);
    }
    gRingSplit.balls_ms = millisSince(ballStart);
  }
  DistOracle oracle;
  oracle.adj = &adjacency;
  oracle.balls = (hopOnly || meet) ? (meet ? &balls : nullptr) : &balls;
  oracle.bits = nullptr;
  oracle.hop2 = !legacy && maxLvl <= 5;
  oracle.meet4 = meet;
  const int nFrom = static_cast<int>(from.size());

  bool sparseCensus = false;
#ifdef SEAMS_HAS_OPENMP
  // One thread writes straight into the output vector. The parallel
  // collector gives every source its own ring list, and on one thread
  // that list of lists costs more than the search. The directing step
  // clears levels only inside the ball this source touched, so the
  // search stays linear in the number of vertices.
  // A dense census is worth a team below the sparse cutoff: that path
  // only counts. Storing every ring of a small dense ball stays on one
  // thread. One thread still writes straight into the output vector.
  const bool denseCensus =
      (hist != nullptr || perAtom != nullptr) && call.cap > 0 && nFrom >= 64;
  const int sourceUse = (serial && denseCensus) ? team : use;
  const bool parallelSources =
      !omp_in_parallel() && sourceUse > 1 && (!serial || denseCensus);
  // A sparse census never stores a ring. One scratch pool per thread
  // replaces a pool per atom; ice would otherwise walk those empty lists
  // after the search. A dense frame keeps a pool per source.
  sparseCensus = parallelSources && hist != nullptr && perAtom == nullptr &&
                 call.cap == 0 && !legacy && hopOnly;
  if (parallelSources) {
    if (sparseCensus) {
      const auto enumStart = std::chrono::steady_clock::now();
      sparseCensusTeam(adjacency, oracle, from, maxDepth, maxLvl, legacy, skipOdd,
                       minSize, hist, call, sourceUse);
      gRingSplit.enumerate_ms = millisSince(enumStart);
      gRingSplit.merge_ms = 0;
      balls.clear();
      std::vector<int>().swap(adjacency.cols);
      std::vector<std::size_t>().swap(adjacency.first);
      noteRate();
      emitProfile();
      return rings;
    }
    // Sources are independent given the shared read-only balls; per-source
    // collection keeps the output identical to the serial ascending-source
    // order
    // One cache line per source. The ring vectors of adjacent sources
    // used to share a line, and the threads then waited on each other's
    // size updates. A static share of the sources is even on a crystal
    // and keeps each thread on its own lines.
    const int nThreads = sourceUse;
    std::vector<std::vector<int>> threadBins;
    if (perAtom != nullptr) {
      threadBins.assign(static_cast<std::size_t>(nThreads),
                        std::vector<int>(static_cast<std::size_t>(nVertices) *
                                             static_cast<std::size_t>(perStride),
                                         0));
    }
    // Each thread counts into its own histogram. A shared counter is one
    // cache line, and a dense frame hits it once per ring.
    std::vector<std::vector<int>> threadHists;
    if (hist != nullptr) {
      threadHists.assign(static_cast<std::size_t>(nThreads),
                         std::vector<int>(hist->size(), 0));
    }
    const auto enumStart = std::chrono::steady_clock::now();
    // One pool per source, kept for the next frame of the same size.
    // Releasing it put a malloc on the search that did not scale.
    // The calling thread owns the pools. Workers write disjoint slots
    // through this pointer; a thread_local inside the team would be a
    // different vector on every worker.
    thread_local std::vector<RingPool> perSource;
    if (static_cast<int>(perSource.size()) < nFrom) {
      perSource.resize(static_cast<std::size_t>(nFrom));
    }
    for (int k = 0; k < nFrom; k++) {
      perSource[static_cast<std::size_t>(k)].reset();
    }
    auto *pools = &perSource;
    const bool profileNow = gProfile;
    const bool timeNow = gTimePrimitive;
    double *const sourceNow = gSourceWorkPtr;
    seams::RegionErrors errors;
#pragma omp parallel num_threads(sourceUse)
    {
      adoptSearchFlags(profileNow, timeNow, sourceNow);
      // Kept by each worker for the next search, so the level and path
      // tables are not faulted in again on every call.
      thread_local RingScratch scratch;
      // A per-atom tally goes into this worker's own bin.
      RingCall local = call;
      const int tid = omp_get_thread_num();
      if (perAtom != nullptr) {
        local.perAtom = threadBins[static_cast<std::size_t>(tid)].data();
      }
      if (hist != nullptr) {
        local.hist = &threadHists[static_cast<std::size_t>(tid)];
      }
#pragma omp for schedule(guided)
      for (int k = 0; k < nFrom; k++) {
        errors.run([&] {
          if (gSourceWorkPtr == nullptr && shellWords == 3) {
            enumerateFromSource<PackedRows, RingPool, 3>(
                adjacency, oracle, from[static_cast<std::size_t>(k)], maxDepth, maxLvl, scratch,
                (*pools)[static_cast<std::size_t>(k)], nullptr, legacy, skipOdd, minSize, local);
          } else if (gSourceWorkPtr == nullptr) {
            enumerateFromSource(adjacency, oracle, from[static_cast<std::size_t>(k)], maxDepth,
                                maxLvl, scratch, (*pools)[static_cast<std::size_t>(k)],
                                nullptr, legacy, skipOdd, minSize, local);
          } else {
            const auto srcStart = std::chrono::steady_clock::now();
            enumerateFromSource(adjacency, oracle, from[static_cast<std::size_t>(k)], maxDepth,
                                maxLvl, scratch, (*pools)[static_cast<std::size_t>(k)],
                                nullptr, legacy, skipOdd, minSize, local);
            const int src = from[static_cast<std::size_t>(k)];
            if (src >= 0 && src < nVertices) {
              gSourceWorkPtr[src] +=
                  std::chrono::duration<double, std::micro>(
                      std::chrono::steady_clock::now() - srcStart)
                      .count();
            }
          }
        });
      }
    }
    errors.rethrow();
    if (hist != nullptr) {
      for (const auto &h : threadHists) {
        for (std::size_t i = 0; i < hist->size(); i++) {
          primitive::addRingCount((*hist)[i], h[i]);
        }
      }
    }
    if (perAtom != nullptr) {
      const std::size_t span =
          static_cast<std::size_t>(nVertices) * static_cast<std::size_t>(perStride);
      for (const auto &bin : threadBins) {
        for (std::size_t i = 0; i < span; i++) {
          primitive::addRingCount(perAtom[i], bin[i]);
        }
      }
    }
    gRingSplit.enumerate_ms = millisSince(enumStart);
    const auto mergeStart = std::chrono::steady_clock::now();
    if (sizes.counts != nullptr) {
      countSizes(pools->data(), nFrom, use, sizes);
    } else {
      // Copied by the team into slots fixed by a prefix sum, so the order
      // is the ascending-source order of the serial search. One thread
      // copying every ring made the merge the serial tail of the search.
      std::vector<std::size_t> start(static_cast<std::size_t>(nFrom) + 1, 0);
      for (int k = 0; k < nFrom; k++) {
        start[static_cast<std::size_t>(k) + 1] =
            start[static_cast<std::size_t>(k)] + (*pools)[static_cast<std::size_t>(k)].size();
      }
      rings.resize(start[static_cast<std::size_t>(nFrom)]);
#pragma omp parallel for schedule(static) num_threads(use)
      for (int k = 0; k < nFrom; k++) {
        errors.run([&] {
          auto &pool = (*pools)[static_cast<std::size_t>(k)];
          std::size_t at = start[static_cast<std::size_t>(k)];
          for (const auto &ring : pool) {
            rings[at++].assign(ring.begin(), ring.end());
          }
        });
      }
      errors.rethrow();
    }
    balls.clear();
    std::vector<int>().swap(adjacency.cols);
    std::vector<std::size_t>().swap(adjacency.first);
    gRingSplit.merge_ms = millisSince(mergeStart);
    noteRate();
    emitProfile();
    return rings;
  }
#endif

  const auto enumStart = std::chrono::steady_clock::now();
  thread_local RingScratch scratch;
  if (sizes.counts != nullptr) {
    // One pool, emptied per source, so the ring buffers are reused.
    thread_local RingPool pool;
    for (int i = 0; i < sizes.len; i++) {
      sizes.counts[i] = 0;
    }
    for (const int src : from) {
      pool.reset();
      enumerateFromSource(adjacency, oracle, src, maxDepth, maxLvl, scratch, pool,
                          nullptr, legacy, skipOdd, minSize, call);
      for (const auto &ring : pool) {
        const std::size_t size = ring.size();
        if (size < static_cast<std::size_t>(sizes.len)) {
          primitive::addRingCount(sizes.counts[size]);
        }
      }
    }
  } else if (gSourceWorkPtr == nullptr && shellWords == 3) {
    for (const int src : from) {
      enumerateFromSource<PackedRows, std::vector<std::vector<int>>, 3>(
          adjacency, oracle, src, maxDepth, maxLvl, scratch, rings, nullptr, legacy, skipOdd,
          minSize, call);
    }
  } else if (gSourceWorkPtr == nullptr) {
    for (const int src : from) {
      enumerateFromSource(adjacency, oracle, src, maxDepth, maxLvl, scratch,
                          rings, nullptr, legacy, skipOdd, minSize, call);
    }
  } else {
    for (const int src : from) {
      const auto srcStart = std::chrono::steady_clock::now();
      enumerateFromSource(adjacency, oracle, src, maxDepth, maxLvl, scratch,
                          rings, nullptr, legacy, skipOdd, minSize, call);
      if (src >= 0 && src < nVertices) {
        gSourceWorkPtr[src] += std::chrono::duration<double, std::micro>(
                                   std::chrono::steady_clock::now() - srcStart)
                                   .count();
      }
    }
  }
  gRingSplit.enumerate_ms = millisSince(enumStart);
  const auto mergeStart = std::chrono::steady_clock::now();
  balls.clear();
  std::vector<int>().swap(adjacency.cols);
  std::vector<std::size_t>().swap(adjacency.first);
  gRingSplit.merge_ms = millisSince(mergeStart);
  noteRate();
  emitProfile();

  return rings;
}

std::vector<std::vector<int>>
primitive::ringNetwork(const std::vector<std::vector<int>> &nList, int maxDepth,
                       const std::vector<char> &sources) {
  return searchRings(nList, maxDepth, sources, false);
}

void primitive::setSourceWork(double *microseconds) { gSourceWorkPtr = microseconds; }

void primitive::setPhaseTiming(bool on) {
  gTimePrimitive = on;
  gPrimCycles.store(0, std::memory_order_relaxed);
}

double primitive::takePrimitiveMs() {
  const std::uint64_t cycles = gPrimCycles.exchange(0, std::memory_order_relaxed);
  if (!(gTscPerMs > 0.0) || cycles == 0) {
    return 0.0;
  }
  return static_cast<double>(cycles) / gTscPerMs;
}

primitive::RingSearchSplit primitive::lastRingSearchSplit() {
  return {gRingSplit.balls_ms, gRingSplit.enumerate_ms, gRingSplit.merge_ms,
          gRingSplit.adj_ms, gRingSplit.ball_count_ms, gRingSplit.ball_fill_ms};
}

int primitive::lastRingSearchUsedBalls() { return gUsedBalls; }

static int findRingsLimited(primitive::Graph &fullGraph, int v,
                            std::vector<int> &visited, int maxDepth, int depth,
                            int root, std::int64_t *steps,
                            std::int64_t maxSteps, int maxRings);

/**
 *  @details Get all possible rings (only atom indices, not IDs). The input
 *   neighbour list is in terms of indices. All possible rings (including
 * non-SP) rings are generated using a recursive backtracking algorithm. This
 * function calls the following functions internally:
 *   - primitive::populateGraphFromIndices (for initializing the Graph object)
 *   - primitive::findRings (for getting all rings, using backtracking)
 *   - primitive::restoreEdgesFromIndices (restores back-up of the edges since
 * some may have been removed)
 *  @param[in] neighHbondList Row-ordered neighbour list by atom index (not ID).
 *  @param[in] maxDepth The maximum depth upto which rings will be searched.
 *   This means that rings larger than maxDepth will not be generated.
 *  @return The Graph object for the current frame.
 */
primitive::Graph
primitive::countAllRingsFromIndex(const std::vector<std::vector<int>> &neighHbondList,
                                  int maxDepth) {
  return primitive::countAllRingsFromIndexWithin(neighHbondList, maxDepth,
                                                 RingSearchBudget{});
}

primitive::Graph primitive::countAllRingsFromIndexWithin(
    const std::vector<std::vector<int>> &neighHbondList, int maxDepth,
    const RingSearchBudget &budget) {
  //
  primitive::Graph fullGraph; // Graph object
  std::vector<int>
      visited; // Contains the indices (NOT IDs) visited for a particular node
  int depth;   // Current depth

  // ------------------------------
  // Init
  // Initialize the graph object with all the information from the neighbour
  // list (of indices only)
  fullGraph = primitive::populateGraphFromIndices(neighHbondList);
  // ------------------------------
  // Loop through every vertex
  std::int64_t steps = 0;
  std::int64_t *stepPtr = budget.maxSteps > 0 ? &steps : nullptr;
  for (int iatom = 0; iatom < neighHbondList.size(); iatom++) {
    visited.clear();
    depth = 0;
    // Call the function for getting rings
    findRingsLimited(fullGraph, iatom, visited, maxDepth, depth, -1, stepPtr,
                     budget.maxSteps, budget.maxRings);
  } // loop through every vertex
  // ------------------------------
  // Restore back-up of the edges (some may have been removed)
  primitive::restoreEdgesFromIndices(fullGraph, neighHbondList);
  // ------------------------------

  return fullGraph;
}

/**
 * @details All possible rings are searched for in this function, which
 * recursively calls itself. The rings are 'grown' from the root node (which is
 * the first vertex) using the backtracking algorithm. When it is first called
 * (before the root node has been assigned), root is a dummy value (which is
 * equal to -1, a value that can never be legitimate).
 *  @param[in, out] fullGraph Graph object containing the vertices (and the
 * neighbour lists). Vertices may be 'removed' from the Graph.
 *  @param[in] v The current vertex being visited or checked. It is added to the
 * list of all vertices visited.
 *  @param[in] visited A vector containing a list of the vertices visited for
 * book-keeping. If the current visited vector fulfills the condition for being
 * a ring, it is added to the rings vector of vector in the Graph.
 *  @param[in] maxDepth The maximum depth upto which rings will be searched.
 * This means that rings larger than maxDepth will not be generated.
 *  @param[in] depth The current depth. When this function is called for the
 * first time from primitive::countAllRingsFromIndex, the depth is initialized
 * to 0. When the depth is greater than or equal to maxDepth, the function
 * exits.
 *  @param[in] root The first vertex, from which the current visited vector
 * (candidate ring) is being grown. This is initialized to a dummy value of -1,
 * when it is called from primitive::countAllRingsFromIndex.
 */
static int findRingsLimited(primitive::Graph &fullGraph, int v,
                            std::vector<int> &visited, int maxDepth, int depth,
                            int root, std::int64_t *steps,
                            std::int64_t maxSteps, int maxRings) {
  //
  int nnumNeighbours; // Number of nearest neighbours for iNode
  int n;              // Node of a neighbour (index)
  if (steps != nullptr && ++*steps > maxSteps) {
    throw std::length_error("smooth collective-variable ring search exceeded " +
                            std::to_string(maxSteps) + " steps");
  }
  // -------------
  // For the first call:
  if (root == -1) {
    root = v;                          // Init the root as the current node
    fullGraph.pts[static_cast<std::size_t>(v)].inGraph = false; // Remove the root from the graph
  }                                    // first call
  //
  // Checks
  if (depth >= maxDepth) {
    return 1; // false?
  }           // searched until the maximum length specified
  //
  // Add the current node to the visited vector
  visited.push_back(v);
  // -------------
  // Depth-first search
  // 1. Pick a root node (above)
  // 2. Search all the neighbouring nodes
  // 3. Start a recursion call, from the second nearest neighbours
  // 3(i) If the neighbour equals the root (selected in 1), ring has been found!
  // 3(ii) Or else search for all the unvisited neighbours
  // 4. Remove the root node from the graph
  // 5. Update the vector of vectors containing all rings
  // -------------
  // Start the search
  depth += 1; // Go to the next layer
  nnumNeighbours = static_cast<int>(fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex.size());
  // Loop through the neighbours of iNode
  for (int j = 0; j < nnumNeighbours; j++) {
    n = fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex[static_cast<std::size_t>(j)]; // Neighbour index
    // Has a ring been found?!
    if (depth > 2 && n == root) {
      if (maxRings > 0 && static_cast<int>(fullGraph.rings.size()) >= maxRings) {
        throw std::length_error("smooth collective-variable ring search exceeded " +
                                std::to_string(maxRings) + " rings");
      }
      // Add the visited vector to the rings vector of vector
      fullGraph.rings.push_back(visited);
    } // A ring has been found!
    // Otherwise search all the neighbours which have not been searched already
    else if (fullGraph.pts[static_cast<std::size_t>(n)].inGraph) {
      fullGraph.pts[static_cast<std::size_t>(n)].inGraph = false; // Set to false now
      // Recursive call
      findRingsLimited(fullGraph, n, visited, maxDepth, depth, root, steps,
                       maxSteps, maxRings);
      fullGraph.pts[static_cast<std::size_t>(n)].inGraph = true; // Put n back in the graph
    } // Search the other unsearched neighbours
  }   // end of search through all neighbours
  // -------------
  // When the depth is 2, remove just the root from the neighbours of iNode
  if (depth == 2) {
    // Search for root in the neighbour list of v
    for (int j = 0; j < fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex.size(); j++) {
      if (root == fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex[static_cast<std::size_t>(j)]) {
        fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex.erase(
            fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex.begin() + j);
      } // end of erase
    }   // end of search
  }     // remove root not edges

  //
  visited.pop_back();
  //
  return 0;
}

int primitive::findRings(Graph &fullGraph, int v, std::vector<int> &visited,
                         int maxDepth, int depth, int root) {
  return findRingsLimited(fullGraph, v, visited, maxDepth, depth, root, nullptr,
                          0, 0);
}

/**
 * @details Fills a Graph object with information from the PointCloud and the
 *  neighbour list. The indices in the neighbour list in the Vertex object are
 *  NOT the atom IDs (they are the atom indices according to the input
 *  PointCloud). The input neighbour list is by atom ID.
 * @param[in] yCloud The input PointCloud.
 * @param[in] neighHbondList The row-ordered neighbour list, containing atom
 *  IDs, and not the atom indices.
 * @return The Graph object for the current frame.
 */
primitive::Graph primitive::populateGraphFromNListID(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &neighHbondList) {
  //
  primitive::Graph fullGraph; // Contains all the information of the pointCloud
  primitive::Vertex iVertex;  // The vertex corresponding to a particular point
  int nnumNeighbours;         // Number of nearest neighbours for iatom
  std::vector<int> iNeigh;    // Neighbours of the current iatom
  int jatomID;                // Atom ID of the nearest neighbour
  int jatomIndex;             // Atom index of the nearest neighbour
  // ------------------------------
  // Loop through every point in yCloud
  for (int iatom = 0; iatom < yCloud.nop; iatom++) {
    // -----
    // Update the neighbours of iatom (only the indices!)
    iNeigh.clear(); // init
    nnumNeighbours = static_cast<int>(neighHbondList[static_cast<std::size_t>(iatom)].size() - 1);
    for (int j = 1; j <= nnumNeighbours; j++) {
      jatomID = neighHbondList[static_cast<std::size_t>(iatom)][static_cast<std::size_t>(j)]; // Atom ID
      // Get the atom index for the vector nearest neighbour list
      auto it = yCloud.idIndexMap.find(jatomID);
      if (it != yCloud.idIndexMap.end()) {
        jatomIndex = it->second;
      } // found jatomIndex
      else {
        // A missing ID used to return the vertices built so far. Callers
        // then treated that prefix as the whole graph.
        std::cerr << "Skipping neighbour ID " << jatomID
                  << " which is not in the frame.\n";
        continue;
      } // jatomIndex not found
      // Update iNeigh
      iNeigh.push_back(jatomIndex);
    } // end of loop through nearest neighbours
    // -----
    // Update iVertex
    iVertex.atomIndex = iatom;
    iVertex.neighListIndex = iNeigh;
    // Add to the Graph object
    fullGraph.pts.push_back(iVertex);
  } // end of loop through every iatom
  // ------------------------------

  return fullGraph;
}

/**
 * @details Fills a Graph object with information from the PointCloud and the
 *  neighbour list. The indices in the neighbour list in the Vertex object are
 *  NOT the atom IDs (they are the atom indices according to the input
 *  PointCloud). The input neighbour list is by index NOT atom IDs. Otherwise,
 *  this function does the same thing as primitive::populateGraphFromNListID.
 * The only difference is that this function takes the neighbour list BY INDEX.
 * @param[in] nList The row-ordered neighbour list, containing atom
 *  indices (according to the input PointCloud).
 * @return The Graph object for the current frame.
 */
// Row i as the backtracking walk reads it: i first, then each partner once.
// findRings records a ring once per copy of the root in a row, so a
// repeated partner would list the same ring twice.
static std::vector<int> graphRow(const std::vector<std::vector<int>> &nList, int i) {
  const auto &src = nList[static_cast<std::size_t>(i)];
  const int nVertices = static_cast<int>(nList.size());
  std::vector<int> row(1, i);
  for (std::size_t k = 1; k < src.size(); k++) {
    const int j = src[k];
    if (j < 0 || j >= nVertices || j == i ||
        std::find(row.begin() + 1, row.end(), j) != row.end()) {
      continue;
    }
    row.push_back(j);
  }
  return row;
}

primitive::Graph
primitive::populateGraphFromIndices(const std::vector<std::vector<int>> &nList) {
  primitive::Graph fullGraph;
  fullGraph.pts.resize(nList.size());
  for (int i = 0; i < static_cast<int>(nList.size()); i++) {
    auto &vertex = fullGraph.pts[static_cast<std::size_t>(i)];
    vertex.atomIndex = i;
    vertex.neighListIndex = graphRow(nList, i);
  }
  return fullGraph;
}

/**
 * @details Re-fills the neighbour lists of a Graph object from a row-ordered
 *  neighbour list (which is BY INDEX not IDs). Some vertices may have been
 *  removed while rings were generated using the backtracking algorithm
 *  (primitive::findRings). Also, the indices in the neighbour list in the
 *  Vertex object are not the atom IDs.
 * @param[in] fullGraph The Graph object for the current frame. The neighbour
 *  lists of component Vertex objects may have been depleted.
 * @param[in] nList The row-ordered neighbour list, containing atom
 *  indices (according to the input PointCloud).
 * @return The Graph object for the current frame.
 */
void
primitive::restoreEdgesFromIndices(Graph &fullGraph,
                                   const std::vector<std::vector<int>> &nList) {
  //
  // ------------------------------
  // Loop through every point in nList
  for (int i = 0; i < static_cast<int>(nList.size()); i++) {
    fullGraph.pts[static_cast<std::size_t>(i)].neighListIndex = graphRow(nList, i);
  }
}

/**
 * @details Removes non-SP rings (according to the Franzblau shortest path
 *  criterion) from the rings vector of vectors member n the Graph object. The
 *  rings vector of vectors contains indices and NOT atom IDs. This function
 *  calls primitive::shortestPath internally to calculate the shortest path.
 * @param[in] fullGraph The Graph object for the current frame. This also
 *  contains the rings vector of vectors, which has all possible rings (possibly
 *  inclding non-SP rings).
 * @return The Graph object for the current frame.
 */
void primitive::removeNonSPrings(primitive::Graph &fullGraph) {
  //
  const int nVertices = static_cast<int>(fullGraph.pts.size()); // Number of vertices in the graph
  const int nRings = static_cast<int>(fullGraph.rings.size());  // Number of rings
  std::vector<bool> ringsToRemove; // Vector containing the logical values for
                                   // removal of the current ring index
  std::vector<std::vector<int>>
      emptyTempRings; // Empty vector of vectors to swap
  std::vector<std::vector<int>>
      primitiveRings; // Vector of vectors of rings after removing non SP rings
  // -------------------
  // Make sure all the vertices are in the graph before removing non-SP rings
  for (int iVer = 0; iVer < nVertices; iVer++) {
    fullGraph.pts[static_cast<std::size_t>(iVer)].inGraph = true;
  } // end of loop through every vertex
  // -------------------
  // The criterion compares, for each pair of non-adjacent ring members, the
  // separation around the ring against the separation through the graph. Only
  // the latter needs searching, it is bounded by half the longest ring, and it
  // does not depend on which ring the pair was drawn from.
  //
  // Collect every such question first and group them by the vertex they start
  // from. One breadth-first sweep per distinct starting vertex then answers all
  // of its questions at once, in place of one depth-first search per pair per
  // ring. The sweep reaches only the handful of vertices within the bound, so
  // its scratch is cleared by walking what it touched rather than the whole
  // graph.
  ringsToRemove.assign(static_cast<std::size_t>(nRings), false);

  struct Query {
    int target;   // The other ring member
    int ringHops; // Separation around the ring, in edges
    int ring;     // Which ring asked
  };
  std::vector<std::vector<Query>> queries(static_cast<std::size_t>(nVertices));

  int maxHops = 0;
  for (int iRing = 0; iRing < nRings; iRing++) {
    const std::vector<int> &currentRing = fullGraph.rings[static_cast<std::size_t>(iRing)];
    const int ringSize = static_cast<int>(currentRing.size());
    maxHops = std::max(maxHops, ringSize / 2);
    for (int jVer = 0; jVer < ringSize; jVer++) {
      // connect with all other, skip j-j (distance=0) and j-(j+1) (nearest
      // neighbors)
      for (int kVer = jVer + 2; kVer < ringSize; kVer++) {
        const int currentV = currentRing[static_cast<std::size_t>(jVer)];
        const int currentN = currentRing[static_cast<std::size_t>(kVer)];
        if (currentV < 0 || currentV >= nVertices || currentN < 0 ||
            currentN >= nVertices) {
          continue;
        }
        const int d_jk = std::abs(jVer - kVer);
        queries[static_cast<std::size_t>(currentV)].push_back(
            {currentN, std::min(d_jk, std::abs(d_jk - ringSize)), iRing});
      } // end of loop through k^th vertex
    }   // end of loop through j^th vertex
  }     // end of loop through rings

  // Answer each vertex's questions with one bounded sweep
  std::vector<int> distance(static_cast<std::size_t>(nVertices), -1);
  std::vector<int> touched;
  std::vector<int> frontier;
  std::vector<int> next;

  for (int v = 0; v < nVertices; v++) {
    if (queries[static_cast<std::size_t>(v)].empty()) {
      continue;
    }

    touched.clear();
    frontier.assign(1, v);
    distance[static_cast<std::size_t>(v)] = 0;
    touched.push_back(v);
    for (int depth = 1; depth <= maxHops && !frontier.empty(); depth++) {
      next.clear();
      for (const int u : frontier) {
        for (const int w : fullGraph.pts[static_cast<std::size_t>(u)].neighListIndex) {
          if (w >= 0 && w < nVertices && distance[static_cast<std::size_t>(w)] == -1) {
            distance[static_cast<std::size_t>(w)] = depth;
            touched.push_back(w);
            next.push_back(w);
          }
        }
      }
      frontier.swap(next);
    }

    for (const Query &q : queries[static_cast<std::size_t>(v)]) {
      // Separation through the graph, in edges; -1 when beyond the bound
      const int graphHops = distance[static_cast<std::size_t>(q.target)];
      if (graphHops >= 0 && graphHops < q.ringHops) {
        ringsToRemove[static_cast<std::size_t>(q.ring)] = true;
      } // Decide whether to keep or remove the ring
    }

    // Clear only what this sweep reached
    for (const int w : touched) {
      distance[static_cast<std::size_t>(w)] = -1;
    }
  } // end of loop through vertices
  // -------------------
  // Remove all the rings whose indices are given in the ringsToRemove vector
  for (int i = 0; i < ringsToRemove.size(); i++) {
    if (!ringsToRemove[static_cast<std::size_t>(i)]) {
      primitiveRings.push_back(fullGraph.rings[static_cast<std::size_t>(i)]);
    } // updates new copy
  }   // end of loop through ringsToRemove
  // -------------------
  // Update the graph rings with the primitiveRings
  emptyTempRings.swap(fullGraph.rings);
  fullGraph.rings = std::move(primitiveRings);
  // -------------------
}

/**
 * @details Calculates the shortest path for a particular ring. This function
 * uses recursion.
 * @param[in] fullGraph The Graph object for the current frame.
 * @param[in] v The current vertex being checked.
 * @param[in] goal The first element of the candidate ring being checked (the
 *  root node).
 * @param[in] path The path or length of the visited points (This basically
 *  contains all the indices in the visited vector, excluding the current
 * vertex).
 * @param[in] visited This vector contains the indices of the vertices visited
 *  or checked (for book-keeping).
 * @param[in] maxDepth The maximum depth or maximum length of the rings.
 * @param[in] depth The current depth. When this function is called from
 *  primitive::removeNonSPrings, the depth is initialized as 0.
 * @return The Graph object for the current frame.
 */
int primitive::shortestPath(Graph &fullGraph, int v, int goal,
                            std::vector<int> &path, std::vector<int> &visited,
                            int maxDepth, int depth) {
  int len_path = 0;   // Length of the path
  int nnumNeighbours; // Number of neighbours for a particular v
  int n;              // Index of the nearest neighbour of v
  // Start the search for the shortest path
  if (depth < maxDepth) {
    depth += 1; // One layer below
    visited.push_back(
        v); // Add the current vertex to the path (visited points)
    //
    if (v == goal) {
      len_path = static_cast<int>(path.size()); // Path of the length of visited points
      // If the current path is shorter OR this is the first path found
      if (depth < len_path || len_path == 0) {
        path = visited;
        maxDepth = depth;
      } // Current path is the shortest
    }   // Goal reached
    // Recursive calls to function
    else {
      nnumNeighbours = static_cast<int>(fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex.size());
      // Search all the neighbours
      for (int j = 0; j < nnumNeighbours; j++) {
        n = fullGraph.pts[static_cast<std::size_t>(v)].neighListIndex[static_cast<std::size_t>(j)]; // Index of nearest neighbour
        // If n has not already been searched:
        if (fullGraph.pts[static_cast<std::size_t>(n)].inGraph == true) {
          fullGraph.pts[static_cast<std::size_t>(n)].inGraph = false; // Set to false
          primitive::shortestPath(fullGraph, n, goal, path, visited, maxDepth,
                                  depth);   // Recursive call
          fullGraph.pts[static_cast<std::size_t>(n)].inGraph = true; // Put back in the graph
        } // If n is in the graph, call recursively
      }   // End of loop over all neighbours
    }     // Goal not reached
    //
    // Pop the vector
    visited.pop_back();
  } // for depth less than maxDepth
  return 0;
}

/**
 * @details Function for clearing Graph if it is already
 *  filled. This should be called before every frame is read in.
 * @param[out] currentGraph The cleared Graph
 */
primitive::Graph primitive::clearGraph(Graph &currentGraph) {
  //
  std::vector<primitive::Vertex> tempPts;
  std::vector<std::vector<int>> tempRings;
  tempPts.swap(currentGraph.pts);
  tempRings.swap(currentGraph.rings);
  return currentGraph;
}

/**
 * @details Implementation state of primitive::RingUpdater.
 *
 *  The locality bound that makes the update exact. Let C hold the vertices
 *  whose adjacency row differs between the old graph G and the new graph
 *  G', the endpoints of every added or removed edge. A cycle of at most
 *  maxDepth members is a primitive ring of one graph and not of the other
 *  only if it holds a changed edge, whose endpoints are in C, or if a
 *  changed edge lies on a shortcut: a path of l < d edges between two
 *  members d apart around the ring. There d <= maxLvl = maxDepth/2, and one
 *  endpoint of the changed edge lies within (l-1)/2 <= reach = (maxLvl-2)/2
 *  edges of a member along the path. Every ring that differs therefore
 *  meets T, the vertices within reach of C in the union of G and G'; reach
 *  is 0 up to maxDepth 7, where T is C. The update drops the stored rings
 *  that meet T and adds the rings of G' that meet T, each enumerated once,
 *  from its lowest-indexed member in T. Rings are held in the canonical
 *  form and sorted order of ringNetwork, so the result equals a full
 *  recomputation element by element. The balls of a vertex change only when
 *  an edge within ballRadius = maxLvl-1 of it changes, so they are refreshed
 *  around C on the union graph.
 */
struct primitive::RingUpdater::Impl {
  int maxDepth = 0;
  int maxLvl = 0;
  int ballRadius = 1;
  int reach = 0;
  // Two packed, sorted adjacency buffers. `which` is the previous frame.
  // One allocation holds every row, and frame 2 onward reuses it.
  PackedRows graph[2];
  int which = 0;
  bool primed = false;
  std::vector<std::vector<int>> flattened;
  // Ring buffers dropped by a carried update. Kept so the update does
  // not free a million blocks before it returns; the next frame reuses
  // them. The updater releases them when it is destroyed.
  std::vector<std::vector<int>> spare;
  bool ballsStale = true;
  BoundedBalls balls;
  std::vector<RingPool> bySource;
  std::vector<RingScratch> scratches;
  int recomputed = 0;
  int ballsRefreshed = 0;
  int changedBonds = 0;
  double changedBondFraction = 0.0;
  bool bondsPending = false;
  int pendingOld = 0;
  bool slotSorted[2] = {false, false};
  bool hot = false;
  bool hopOnly = false;
  // The default does not use a fraction. After T is built, a full pass
  // runs only when T is the whole vertex set.
  double fullPassFraction = 1.0;
  bool useVertexFraction = false;
  // A negative value leaves the bond-count test off.
  double bondCrossover = -1.0;

  void writeGraph(const std::vector<std::vector<int>> &nList, int slot,
                  bool sortRows) {
    auto &dst = graph[slot];
    const int nVertices = static_cast<int>(nList.size());
    dst.first.resize(static_cast<std::size_t>(nVertices) + 1);
    dst.first[0] = 0;
    for (int v = 0; v < nVertices; v++) {
      const auto n =
          nList[static_cast<std::size_t>(v)].empty()
              ? 0
              : nList[static_cast<std::size_t>(v)].size() - 1;
      dst.first[static_cast<std::size_t>(v) + 1] =
          dst.first[static_cast<std::size_t>(v)] + n;
    }
    dst.cols.resize(dst.first[static_cast<std::size_t>(nVertices)]);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(seams::teamFor(nVertices)) \
    if (seams::teamFor(nVertices) > 1 && !omp_in_parallel())
#endif
    for (int v = 0; v < nVertices; v++) {
      const auto n = dst.first[static_cast<std::size_t>(v) + 1] -
                     dst.first[static_cast<std::size_t>(v)];
      if (n == 0) {
        continue;
      }
      int *row = dst.cols.data() +
                 static_cast<std::ptrdiff_t>(dst.first[static_cast<std::size_t>(v)]);
      std::copy(nList[static_cast<std::size_t>(v)].begin() + 1,
                nList[static_cast<std::size_t>(v)].end(), row);
      if (sortRows && n > 1) {
        std::sort(row, row + static_cast<std::ptrdiff_t>(n));
      }
    }
    slotSorted[slot] = sortRows;
  }

  void sortSlot(int slot) {
    if (slotSorted[slot]) {
      return;
    }
    const int nVertices = static_cast<int>(graph[slot].size());
    auto &g = graph[slot];
    for (int v = 0; v < nVertices; v++) {
      auto row = g[static_cast<std::size_t>(v)];
      if (row.end() - row.begin() > 1) {
        std::sort(const_cast<int *>(row.begin()), const_cast<int *>(row.end()));
      }
    }
    slotSorted[slot] = true;
  }

  void resolveBonds() {
    if (!bondsPending) {
      return;
    }
    bondsPending = false;
    const int nVertices = static_cast<int>(graph[which].size());
    sortSlot(which);
    if (pendingOld == which ||
        graph[pendingOld].size() != graph[which].size()) {
      changedBonds = 0;
      changedBondFraction = 0.0;
      return;
    }
    sortSlot(pendingOld);
    int directed = 0;
    for (int v = 0; v < nVertices; v++) {
      const auto a = graph[pendingOld][static_cast<std::size_t>(v)];
      const auto b = graph[which][static_cast<std::size_t>(v)];
      const int *ab = a.begin();
      const int *ae = a.end();
      const int *bb = b.begin();
      const int *be = b.end();
      if (std::equal(ab, ae, bb, be)) {
        continue;
      }
      while (ab != ae || bb != be) {
        if (bb == be || (ab != ae && *ab < *bb)) {
          ++directed;
          ++ab;
        } else if (ab == ae || *bb < *ab) {
          ++directed;
          ++bb;
        } else {
          ++ab;
          ++bb;
        }
      }
    }
    changedBonds = directed / 2;
    changedBondFraction =
        nVertices > 0 ? static_cast<double>(changedBonds) / nVertices : 0.0;
  }

  // Odd rings are skipped only while the graph stays bipartite. The flag
  // is global, and a full search of a crystal leaves it set, so each
  // update reads it from the graph it is about to walk.
  template <typename Graph> static bool skipsOddRings(const Graph &adjacency) {
    const int nVertices = static_cast<int>(adjacency.size());
    std::vector<std::int8_t> color(static_cast<std::size_t>(std::max(nVertices, 0)), -1);
    std::vector<int> queue;
    for (int s = 0; s < nVertices; s++) {
      if (color[static_cast<std::size_t>(s)] >= 0) {
        continue;
      }
      color[static_cast<std::size_t>(s)] = 0;
      queue.assign(1, s);
      for (std::size_t q = 0; q < queue.size(); q++) {
        const int u = queue[q];
        const std::int8_t cu = color[static_cast<std::size_t>(u)];
        for (const int w : adjacency[static_cast<std::size_t>(u)]) {
          if (w < 0 || w >= nVertices) {
            continue;
          }
          std::int8_t &cw = color[static_cast<std::size_t>(w)];
          if (cw < 0) {
            cw = static_cast<std::int8_t>(1 - cu);
            queue.push_back(w);
          } else if (cw == cu) {
            return false;
          }
        }
      }
    }
    return true;
  }

  // Whole-frame enumeration into persistent per-source pools, then a copy
  // into the flattened buffer that keeps each ring's allocation.
  template <typename Graph> void fastEnumerate(const Graph &adj) {
    const int nVertices = static_cast<int>(adj.size());
    const bool skipOdd = skipsOddRings(adj);
    if (hopOnly) {
      ballsRefreshed = 0;
      ballsStale = false;
    } else {
      balls.refillAll(adj, ballRadius);
      ballsStale = false;
      ballsRefreshed = nVertices;
    }
    DistOracle oracle;
    oracle.adj = &adj;
    oracle.balls = hopOnly ? nullptr : &balls;
    oracle.hop2 = hopOnly;
    if (static_cast<int>(bySource.size()) != nVertices) {
      bySource.assign(static_cast<std::size_t>(nVertices), {});
    }
    const int nThreads = sourceTeam(nVertices);
    if (static_cast<int>(scratches.size()) < nThreads) {
      scratches.resize(static_cast<std::size_t>(nThreads));
    }
    const RingCall call{nullptr, capForGraph(adj)};
#ifdef SEAMS_HAS_OPENMP
    if (nThreads > 1) {
    const bool profileNow = gProfile;
    const bool timeNow = gTimePrimitive;
    double *const sourceNow = gSourceWorkPtr;
    seams::RegionErrors errors;
#pragma omp parallel num_threads(nThreads)
      {
        adoptSearchFlags(profileNow, timeNow, sourceNow);
        RingScratch &scratch = scratches[static_cast<std::size_t>(omp_get_thread_num())];
        // Guided chunks: a nucleus and a partial shell put much heavier
        // sources next to empty ones, and a static share leaves the last
        // busy chunk with nothing left to steal.
#pragma omp for schedule(guided)
        for (int src = 0; src < nVertices; src++) {
          errors.run([&] {
            bySource[static_cast<std::size_t>(src)].reset();
            enumerateFromSource(adj, oracle, src, maxDepth, maxLvl, scratch,
                                bySource[static_cast<std::size_t>(src)], nullptr,
                                false, skipOdd, 3, call);
          });
        }
      }
    errors.rethrow();
    } else
#endif
    {
      if (scratches.empty()) {
        scratches.emplace_back();
      }
      for (int src = 0; src < nVertices; src++) {
        bySource[static_cast<std::size_t>(src)].reset();
        enumerateFromSource(adj, oracle, src, maxDepth, maxLvl, scratches[0],
                            bySource[static_cast<std::size_t>(src)], nullptr, false,
                            skipOdd, 3, call);
      }
    }

    std::vector<std::size_t> offset(static_cast<std::size_t>(nVertices) + 1, 0);
    for (int src = 0; src < nVertices; src++) {
      offset[static_cast<std::size_t>(src) + 1] =
          offset[static_cast<std::size_t>(src)] +
          bySource[static_cast<std::size_t>(src)].n;
    }
    const std::size_t total = offset[static_cast<std::size_t>(nVertices)];
    if (flattened.size() < total) {
      flattened.resize(total);
    }
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
    for (int src = 0; src < nVertices; src++) {
      RingPool &pool = bySource[static_cast<std::size_t>(src)];
      std::size_t at = offset[static_cast<std::size_t>(src)];
      for (std::size_t k = 0; k < pool.n; k++) {
        // Exchange buffers with the previous frame. The ints are not
        // copied, and the pool keeps a buffer for the next frame.
        flattened[at++].swap(pool.storage[k]);
      }
    }
    if (flattened.size() != total) {
      flattened.resize(total);
    }
    recomputed = nVertices;
  }

  template <typename Graph>
  std::vector<std::vector<int>>
  ringsMeeting(const Graph &adj, const std::vector<int> &T,
               const std::vector<char> &inT) {
    const int n = static_cast<int>(T.size());
    const int nVertices = static_cast<int>(adj.size());
    const bool skipOdd = skipsOddRings(adj);
    const RingCall call{nullptr, capForGraph(adj)};
    if (static_cast<int>(bySource.size()) != nVertices) {
      bySource.assign(static_cast<std::size_t>(nVertices), {});
    }
    // The work is the sources in T, not the whole crystal.
    const int nThreads = sourceTeam(n);
    if (static_cast<int>(scratches.size()) < nThreads) {
      scratches.resize(static_cast<std::size_t>(nThreads));
    }
#ifdef SEAMS_HAS_OPENMP
    if (nThreads > 1) {
    const bool profileNow = gProfile;
    const bool timeNow = gTimePrimitive;
    double *const sourceNow = gSourceWorkPtr;
    seams::RegionErrors errors;
#pragma omp parallel num_threads(nThreads)
      {
        adoptSearchFlags(profileNow, timeNow, sourceNow);
        RingScratch &scratch =
            scratches[static_cast<std::size_t>(omp_get_thread_num())];
        DistOracle oracle;
        oracle.adj = &adj;
        oracle.balls = hopOnly ? nullptr : &balls;
        oracle.hop2 = hopOnly;
#pragma omp for schedule(guided)
        for (int k = 0; k < n; k++) {
          errors.run([&] {
            const int src = T[static_cast<std::size_t>(k)];
            RingPool &pool = bySource[static_cast<std::size_t>(src)];
            pool.reset();
            enumerateFromSource(adj, oracle, src, maxDepth, maxLvl, scratch, pool,
                                &inT, false, skipOdd, 3, call);
          });
        }
      }
    errors.rethrow();
    } else
#endif
    {
      if (scratches.empty()) {
        scratches.emplace_back();
      }
      DistOracle oracle;
      oracle.adj = &adj;
      oracle.balls = hopOnly ? nullptr : &balls;
      oracle.hop2 = hopOnly;
      for (int k = 0; k < n; k++) {
        const int src = T[static_cast<std::size_t>(k)];
        RingPool &pool = bySource[static_cast<std::size_t>(src)];
        pool.reset();
        enumerateFromSource(adj, oracle, src, maxDepth, maxLvl, scratches[0], pool,
                            &inT, false, skipOdd, 3, call);
      }
    }
    if (nThreads <= 1) {
      // The index sort and the parallel merge allocate and move every
      // ring buffer. On one thread the direct copy and sort is faster,
      // and it is the path that the carried update used before.
      std::size_t total = 0;
      for (int k = 0; k < n; k++) {
        total += bySource[static_cast<std::size_t>(T[static_cast<std::size_t>(k)])].n;
      }
      std::vector<std::vector<int>> out;
      out.reserve(total);
      for (int k = 0; k < n; k++) {
        RingPool &pool = bySource[static_cast<std::size_t>(T[static_cast<std::size_t>(k)])];
        for (std::size_t i = 0; i < pool.n; i++) {
          out.push_back(pool.storage[i]);
        }
        pool.reset();
      }
      std::sort(out.begin(), out.end());
      return out;
    }
    std::vector<std::size_t> ringAt(static_cast<std::size_t>(n) + 1, 0);
    for (int k = 0; k < n; k++) {
      ringAt[static_cast<std::size_t>(k) + 1] =
          ringAt[static_cast<std::size_t>(k)] +
          bySource[static_cast<std::size_t>(T[static_cast<std::size_t>(k)])].n;
    }
    std::vector<std::vector<int>> out(ringAt[static_cast<std::size_t>(n)]);
    seams::RegionErrors copyErrors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < n; k++) {
      copyErrors.run([&] {
        RingPool &pool = bySource[static_cast<std::size_t>(T[static_cast<std::size_t>(k)])];
        std::size_t at = ringAt[static_cast<std::size_t>(k)];
        for (std::size_t i = 0; i < pool.n; i++) {
          out[at++] = pool.storage[i];
        }
        pool.reset();
      });
    }
    copyErrors.rethrow();
    // Sort indices. Moving the ring buffers at every merge level of a
    // vector sort is most of this step, and the order is the same when
    // every ring is unique.
    std::vector<int> order(out.size());
    std::iota(order.begin(), order.end(), 0);
    const auto byRing = [&out](int a, int b) {
      return out[static_cast<std::size_t>(a)] < out[static_cast<std::size_t>(b)];
    };
    seams::parallelStableSort(order, byRing);
    std::vector<std::vector<int>> sorted(out.size());
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < static_cast<int>(order.size()); ++i) {
      sorted[static_cast<std::size_t>(i)] =
          std::move(out[static_cast<std::size_t>(order[static_cast<std::size_t>(i)])]);
    }
    out.swap(sorted);
    return out;
  }

  void splice(const std::vector<char> &inT,
              std::vector<std::vector<int>> added) {
    int nThreads = 1;
#ifdef SEAMS_HAS_OPENMP
    if (!omp_in_parallel()) {
      nThreads = seams::teamFor(static_cast<int>(flattened.size()));
    }
#endif
    if (nThreads <= 1) {
      std::vector<std::vector<int>> merged;
      merged.reserve(flattened.size() + added.size());
      auto a = added.begin();
      for (auto &r : flattened) {
        bool meets = false;
        for (const int v : r) {
          if (inT[static_cast<std::size_t>(v)]) {
            meets = true;
            break;
          }
        }
        if (meets) {
          continue;
        }
        while (a != added.end() && *a < r) {
          merged.push_back(std::move(*a++));
        }
        merged.push_back(std::move(r));
      }
      while (a != added.end()) {
        merged.push_back(std::move(*a++));
      }
      flattened.swap(merged);
      return;
    }
    const int nRing = static_cast<int>(flattened.size());
    std::vector<char> drop(static_cast<std::size_t>(nRing), 0);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
    for (int i = 0; i < nRing; ++i) {
      for (const int v : flattened[static_cast<std::size_t>(i)]) {
        if (inT[static_cast<std::size_t>(v)]) {
          drop[static_cast<std::size_t>(i)] = 1;
          break;
        }
      }
    }
    int kept = 0;
    for (int i = 0; i < nRing; ++i) {
      if (drop[static_cast<std::size_t>(i)] == 0) {
        ++kept;
      }
    }
    std::vector<int> keepIdx;
    keepIdx.reserve(static_cast<std::size_t>(kept));
    for (int i = 0; i < nRing; ++i) {
      if (drop[static_cast<std::size_t>(i)] == 0) {
        keepIdx.push_back(i);
      }
    }
    const int nPart = std::max(nThreads, 1);
    std::vector<int> aSplit(static_cast<std::size_t>(nPart) + 1, 0);
    aSplit[static_cast<std::size_t>(nPart)] = static_cast<int>(added.size());
    for (int tid = 1; tid < nPart; ++tid) {
      const int k0 = tid * kept / nPart;
      if (k0 >= kept) {
        aSplit[static_cast<std::size_t>(tid)] = static_cast<int>(added.size());
        continue;
      }
      const auto &ring = flattened[static_cast<std::size_t>(keepIdx[static_cast<std::size_t>(k0)])];
      const auto at = std::lower_bound(added.begin(), added.end(), ring);
      aSplit[static_cast<std::size_t>(tid)] = static_cast<int>(at - added.begin());
    }
    std::vector<std::vector<std::vector<int>>> parts(static_cast<std::size_t>(nPart));
    seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel num_threads(nPart) if (nPart > 1)
#endif
    {
      int tid = 0;
#ifdef SEAMS_HAS_OPENMP
      tid = omp_get_thread_num();
#endif
      errors.run([&] {
        const int k0 = tid * kept / nPart;
        const int k1 = (tid + 1) * kept / nPart;
        const auto a0 = added.begin() + aSplit[static_cast<std::size_t>(tid)];
        const auto a1 = added.begin() + aSplit[static_cast<std::size_t>(tid + 1)];
        auto &mine = parts[static_cast<std::size_t>(tid)];
        mine.reserve(static_cast<std::size_t>(k1 - k0) + static_cast<std::size_t>(a1 - a0));
        int k = k0;
        auto a = a0;
        while (k < k1 && a != a1) {
          auto &ring = flattened[static_cast<std::size_t>(keepIdx[static_cast<std::size_t>(k)])];
          if (*a < ring) {
            mine.push_back(std::move(*a++));
          } else {
            mine.push_back(std::move(ring));
            ++k;
          }
        }
        while (k < k1) {
          mine.push_back(std::move(
              flattened[static_cast<std::size_t>(keepIdx[static_cast<std::size_t>(k++)])]));
        }
        while (a != a1) {
          mine.push_back(std::move(*a++));
        }
      });
    }
    errors.rethrow();
    std::vector<std::vector<int>> merged;
    merged.reserve(static_cast<std::size_t>(kept) + added.size());
    for (auto &part : parts) {
      merged.insert(merged.end(), std::make_move_iterator(part.begin()),
                    std::make_move_iterator(part.end()));
    }
    flattened.swap(merged);
  }
};

primitive::RingUpdater::RingUpdater(int maxDepth) : impl_(new Impl) {
  impl_->maxDepth = maxDepth;
  impl_->maxLvl = maxDepth / 2;
  impl_->ballRadius = std::max(impl_->maxLvl - 1, 1);
  impl_->reach = std::max((impl_->maxLvl - 2) / 2, 0);
  impl_->hopOnly = impl_->maxLvl <= 3;
}

primitive::RingUpdater::~RingUpdater() = default;
primitive::RingUpdater::RingUpdater(RingUpdater &&) noexcept = default;
primitive::RingUpdater &
primitive::RingUpdater::operator=(RingUpdater &&) noexcept = default;

int primitive::RingUpdater::lastRecomputedSources() const {
  return impl_->recomputed;
}

int primitive::RingUpdater::lastBallsRefreshed() const {
  return impl_->ballsRefreshed;
}

int primitive::RingUpdater::lastChangedBonds() const {
  impl_->resolveBonds();
  return impl_->changedBonds;
}

double primitive::RingUpdater::lastChangedBondFraction() const {
  impl_->resolveBonds();
  return impl_->changedBondFraction;
}

void primitive::RingUpdater::setFullPassFraction(double fraction) {
  impl_->fullPassFraction = fraction;
  impl_->useVertexFraction = true;
}

void primitive::RingUpdater::setBondCrossover(double changedBondsPerMolecule) {
  impl_->bondCrossover = changedBondsPerMolecule;
}

const std::vector<std::vector<int>> &
primitive::RingUpdater::update(const std::vector<std::vector<int>> &nList) {
  Impl &st = *impl_;
  const int nVertices = static_cast<int>(nList.size());
  st.resolveBonds();
  if (nVertices == 0 || st.maxDepth < 3) {
    st.hot = false;
    st.flattened.clear();
    st.recomputed = 0;
    st.ballsRefreshed = 0;
    st.changedBonds = 0;
    st.changedBondFraction = 0.0;
    st.primed = false;
    return st.flattened;
  }

  const bool sameSize =
      st.primed && st.graph[st.which].size() == static_cast<std::size_t>(nVertices);
  const int slot = sameSize ? 1 - st.which : 0;
  st.hot = false;
  st.writeGraph(nList, slot, true);
  if (!sameSize) {
    // A missing frame or a different molecule count leaves no row to diff.
    // Comparing past the stored prefix walks off the packed table.
    st.hot = false;
    st.which = slot;
    st.primed = true;
    st.changedBonds = 0;
    st.changedBondFraction = 0.0;
    st.fastEnumerate(st.graph[st.which]);
    return st.flattened;
  }

  std::vector<int> changed;
  int directed = 0;
  const auto &prev = st.graph[st.which];
  const auto &next = st.graph[slot];
  auto scanRow = [&](int v, int &localDirected, std::vector<int> &local) {
    const auto a = prev[static_cast<std::size_t>(v)];
    const auto b = next[static_cast<std::size_t>(v)];
    const int *ab = a.begin();
    const int *ae = a.end();
    const int *bb = b.begin();
    const int *be = b.end();
    if (std::equal(ab, ae, bb, be)) {
      return;
    }
    local.push_back(v);
    while (ab != ae || bb != be) {
      if (bb == be || (ab != ae && *ab < *bb)) {
        ++localDirected;
        ++ab;
      } else if (ab == ae || *bb < *ab) {
        ++localDirected;
        ++bb;
      } else {
        ++ab;
        ++bb;
      }
    }
  };
  int nThreads = 1;
#ifdef SEAMS_HAS_OPENMP
  if (!omp_in_parallel()) {
    nThreads = seams::teamFor(nVertices);
  }
  if (nThreads > 1) {
    struct alignas(64) Acc {
      std::vector<int> vs;
      int directed = 0;
    };
    std::vector<Acc> acc(static_cast<std::size_t>(nThreads));
    seams::RegionErrors errors;
#pragma omp parallel num_threads(nThreads)
    {
      Acc &me = acc[static_cast<std::size_t>(omp_get_thread_num())];
#pragma omp for schedule(static)
      for (int v = 0; v < nVertices; v++) {
        errors.run([&] { scanRow(v, me.directed, me.vs); });
      }
    }
    errors.rethrow();
    for (const Acc &me : acc) {
      directed += me.directed;
      changed.insert(changed.end(), me.vs.begin(), me.vs.end());
    }
  } else
#endif
  {
    for (int v = 0; v < nVertices; v++) {
      scanRow(v, directed, changed);
    }
  }
  // Each undirected bond is an endpoint in two rows.
  st.changedBonds = directed / 2;
  st.changedBondFraction =
      nVertices > 0 ? static_cast<double>(st.changedBonds) / nVertices : 0.0;

  if (changed.empty()) {
    st.recomputed = 0;
    st.ballsRefreshed = 0;
    return st.flattened;
  }

  const auto atomLimit =
      static_cast<std::size_t>(st.fullPassFraction * nVertices);
  const bool overBonds =
      st.bondCrossover >= 0.0 && st.changedBondFraction > st.bondCrossover;
  const bool overAtoms =
      st.useVertexFraction && st.fullPassFraction < 1.0 &&
      (st.fullPassFraction <= 0.0 || changed.size() > atomLimit);
  // Connected components of the changed vertices, on edges of either
  // frame. The radius is the eccentricity inside the component. A
  // component exceeds the hop ball when that radius is greater than
  // ballRadius. Only then, and only when the ball of those components
  // in the full graph is every vertex, does the frame take one pass.
  // Every other component is carried with the sources in T.
  auto componentExceedsFrame = [&]() {
    std::vector<char> changedMark(static_cast<std::size_t>(nVertices), 0);
    for (const int v : changed) {
      if (v >= 0 && v < nVertices) {
        changedMark[static_cast<std::size_t>(v)] = 1;
      }
    }
    std::vector<char> seen(static_cast<std::size_t>(nVertices), 0);
    std::vector<int> exceeding;
    std::vector<int> queue;
    std::vector<int> dist(static_cast<std::size_t>(nVertices), -1);
    for (const int seed : changed) {
      if (seed < 0 || seed >= nVertices || seen[static_cast<std::size_t>(seed)]) {
        continue;
      }
      queue.clear();
      queue.push_back(seed);
      seen[static_cast<std::size_t>(seed)] = 1;
      std::vector<int> members;
      for (std::size_t head = 0; head < queue.size(); ++head) {
        const int u = queue[head];
        members.push_back(u);
        auto walk = [&](const PackedRows &g) {
          for (const int w : g[static_cast<std::size_t>(u)]) {
            if (w < 0 || w >= nVertices || !changedMark[static_cast<std::size_t>(w)] ||
                seen[static_cast<std::size_t>(w)]) {
              continue;
            }
            seen[static_cast<std::size_t>(w)] = 1;
            queue.push_back(w);
          }
        };
        walk(prev);
        walk(next);
      }
      for (const int v : members) {
        dist[static_cast<std::size_t>(v)] = -1;
      }
      dist[static_cast<std::size_t>(seed)] = 0;
      int radius = 0;
      std::vector<int> layer{seed};
      for (std::size_t head = 0; head < layer.size(); ++head) {
        const int u = layer[head];
        const int du = dist[static_cast<std::size_t>(u)];
        if (du > radius) {
          radius = du;
        }
        auto step = [&](const PackedRows &g) {
          for (const int w : g[static_cast<std::size_t>(u)]) {
            if (w < 0 || w >= nVertices || !changedMark[static_cast<std::size_t>(w)] ||
                dist[static_cast<std::size_t>(w)] != -1) {
              continue;
            }
            dist[static_cast<std::size_t>(w)] = du + 1;
            layer.push_back(w);
          }
        };
        step(prev);
        step(next);
      }
      if (radius > st.ballRadius) {
        exceeding.insert(exceeding.end(), members.begin(), members.end());
      }
    }
    if (exceeding.empty()) {
      return false;
    }
    std::vector<char> covered(static_cast<std::size_t>(nVertices), 0);
    int nCovered = 0;
    std::vector<int> ball = exceeding;
    for (const int v : exceeding) {
      if (!covered[static_cast<std::size_t>(v)]) {
        covered[static_cast<std::size_t>(v)] = 1;
        ++nCovered;
      }
      dist[static_cast<std::size_t>(v)] = 0;
    }
    for (std::size_t head = 0; head < ball.size(); ++head) {
      const int u = ball[head];
      const int du = dist[static_cast<std::size_t>(u)];
      if (du >= st.ballRadius) {
        continue;
      }
      auto grow = [&](const PackedRows &g) {
        for (const int w : g[static_cast<std::size_t>(u)]) {
          if (w < 0 || w >= nVertices || covered[static_cast<std::size_t>(w)]) {
            continue;
          }
          covered[static_cast<std::size_t>(w)] = 1;
          dist[static_cast<std::size_t>(w)] = du + 1;
          ball.push_back(w);
          ++nCovered;
        }
      };
      grow(prev);
      grow(next);
    }
    return nCovered == nVertices;
  };
  // The atom-fraction and bond-crossover rules used to replace this
  // frame with a search from every vertex. A ring that does not meet T
  // is unchanged, so those rules now only record that the change is
  // large. The search below still starts at T.
  (void)overAtoms;
  (void)overBonds;

  // T: within reach of a changed vertex in the union of both frames' graphs.
  std::vector<char> inT(static_cast<std::size_t>(nVertices), 0);
  std::vector<int> T = changed;
  for (const int v : changed) {
    inT[static_cast<std::size_t>(v)] = 1;
  }
  std::vector<int> frontier = changed;
  std::vector<int> wave;
  for (int depth = 1; depth <= st.reach && !frontier.empty(); depth++) {
    wave.clear();
    for (const int u : frontier) {
      for (const int w : prev[static_cast<std::size_t>(u)]) {
        if (w >= 0 && w < nVertices && !inT[static_cast<std::size_t>(w)]) {
          inT[static_cast<std::size_t>(w)] = 1;
          T.push_back(w);
          wave.push_back(w);
        }
      }
      for (const int w : next[static_cast<std::size_t>(u)]) {
        if (w >= 0 && w < nVertices && !inT[static_cast<std::size_t>(w)]) {
          inT[static_cast<std::size_t>(w)] = 1;
          T.push_back(w);
          wave.push_back(w);
        }
      }
    }
    frontier.swap(wave);
  }

  // A full pass is the regions whose changes exceed the hop ball and
  // whose ball is the whole vertex set. A frame of smaller regions
  // enumerates those sources and carries every ring that misses them,
  // even when the changed rows together touch every molecule.
  if (static_cast<int>(T.size()) == nVertices && componentExceedsFrame()) {
    st.which = slot;
    st.fastEnumerate(st.graph[st.which]);
    return st.flattened;
  }

  if (st.hopOnly) {
    st.ballsRefreshed = 0;
  } else if (st.ballsStale) {
    st.balls.refillAll(next, st.ballRadius);
    st.ballsStale = false;
    st.ballsRefreshed = nVertices;
  } else {
    st.ballsRefreshed =
        st.balls.refreshNear(prev, next, changed, st.ballRadius);
  }
  auto added = st.ringsMeeting(next, T, inT);
  st.splice(inT, std::move(added));
  st.which = slot;
  st.recomputed = static_cast<int>(T.size());
  return st.flattened;
}
