// Copyright (c) d-SEAMS developers
// A 432-atom body-centred cell at 2.75 A has degree 88 and 51332472
// primitive rings: 240192 of size 3, 1147608 of size 4, 48034944 of size
// 5 and 1909728 of size 6. Degree above 64 and a count above 50000000 is
// the dense path, so the histogram is the full count and the rings are
// not stored. Storing each ring of that search peaked at 3091164692
// tracked bytes. Two plain runs peaked at 86468992 and 86473072 tracked
// bytes, under the 128 MiB ceiling. ru_maxrss on those runs was 146628 KB
// and 146656 KB; the resident ceiling below is 400000 KB. Ring 0
// has to be the first ring of the same search.
//
// Capping RLIMIT_AS makes AddressSanitizer fail its shadow mmap before
// the search runs. This binary replaces the global operator new and
// delete, counts the bytes those calls ask for, and throws
// std::bad_alloc once the live total would pass 512 MiB. Sanitizers
// keep their own malloc. The counter does not include a direct malloc:
// the quench neighbour list goes through linkcell, and that crate
// allocates with the system allocator. ru_maxrss still sees those bytes
// when it measures the application, which it does not under
// AddressSanitizer (shadow pages and the quarantine sit in the same
// high-water mark).

#include "seams.h"

#include <franzblau.hpp>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>

namespace {

// 512 MiB is under the stored list (3091164692 tracked bytes) and well
// above the counting path. 128 MiB is the ceiling that path has to stay
// under, in every build.
constexpr std::size_t kBudgetBytes = static_cast<std::size_t>(512) * 1024 * 1024;
constexpr std::size_t kTrackedCeilingBytes = static_cast<std::size_t>(128) * 1024 * 1024;

struct Block {
  std::size_t bytes;
  std::size_t skew;
};

std::atomic<std::size_t> g_live{0};
std::atomic<std::size_t> g_peak{0};

// The CAS that reserved `next` publishes that post-add total. Reading
// g_live again after malloc would race with another thread's free or
// reserve.
void note_peak(std::size_t next) noexcept {
  std::size_t prev = g_peak.load(std::memory_order_relaxed);
  while (next > prev && !g_peak.compare_exchange_weak(prev, next, std::memory_order_relaxed)) {
  }
}

bool reserve(std::size_t bytes) noexcept {
  std::size_t now = g_live.load(std::memory_order_relaxed);
  for (;;) {
    if (bytes > kBudgetBytes || now > kBudgetBytes - bytes) {
      return false;
    }
    const std::size_t next = now + bytes;
    if (g_live.compare_exchange_weak(now, next, std::memory_order_relaxed)) {
      note_peak(next);
      return true;
    }
  }
}

void unreserve(std::size_t bytes) noexcept {
  g_live.fetch_sub(bytes, std::memory_order_relaxed);
}

enum class Fit { Ok, Retry, Fatal };

Fit place(std::size_t bytes, std::size_t alignment, void *&out) {
  out = nullptr;
  if (bytes == 0) {
    bytes = 1;
  }
  constexpr std::size_t widest = alignof(std::max_align_t);
  if (alignment < widest) {
    alignment = widest;
  }
  if ((alignment & (alignment - 1)) != 0) {
    return Fit::Fatal;
  }
  constexpr std::size_t header = sizeof(Block);
  if (alignment - 1 > std::numeric_limits<std::size_t>::max() - header ||
      bytes > std::numeric_limits<std::size_t>::max() - header - (alignment - 1)) {
    return Fit::Fatal;
  }
  if (!reserve(bytes)) {
    return Fit::Retry;
  }
  void *raw = std::malloc(bytes + header + (alignment - 1));
  if (raw == nullptr) {
    unreserve(bytes);
    return Fit::Retry;
  }
  const auto raw_addr = reinterpret_cast<std::uintptr_t>(raw);
  const auto user_addr = (raw_addr + header + alignment - 1) & ~(static_cast<std::uintptr_t>(alignment) - 1);
  auto *block = reinterpret_cast<Block *>(user_addr - header);
  block->bytes = bytes;
  block->skew = static_cast<std::size_t>(user_addr - raw_addr);
  out = reinterpret_cast<void *>(user_addr);
  return Fit::Ok;
}

void take(void *user) noexcept {
  if (user == nullptr) {
    return;
  }
  auto *block = reinterpret_cast<Block *>(static_cast<unsigned char *>(user) - sizeof(Block));
  const std::size_t bytes = block->bytes;
  const std::size_t skew = block->skew;
  void *raw = static_cast<unsigned char *>(user) - skew;
  unreserve(bytes);
  std::free(raw);
}

void *allocate_throwing(std::size_t bytes, std::size_t alignment) {
  for (;;) {
    void *p = nullptr;
    const Fit fit = place(bytes, alignment, p);
    if (fit == Fit::Ok) {
      return p;
    }
    if (fit == Fit::Fatal) {
      throw std::bad_alloc();
    }
    std::new_handler handler = std::get_new_handler();
    if (handler == nullptr) {
      throw std::bad_alloc();
    }
    handler();
  }
}

std::size_t peak_tracked_bytes() noexcept { return g_peak.load(std::memory_order_relaxed); }

void require_ok(seams_status rc) {
  if (rc != SEAMS_OK) {
    FAIL(std::string(seams_status_string(rc)) + " " + seams_last_error_message());
  }
}

// AddressSanitizer's resident set includes its shadow and quarantine, so
// ru_maxrss is not the allocation this test is bounding. The live-byte
// budget above is the check that still runs there. Elsewhere ru_maxrss
// is the process high-water mark, malloc included.
#if defined(__SANITIZE_ADDRESS__)
#define SEAMS_RING_MEMORY_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define SEAMS_RING_MEMORY_ASAN 1
#endif
#endif

#ifndef SEAMS_RING_MEMORY_ASAN
long peak_rss_kb() {
  struct rusage usage {};
  if (getrusage(RUSAGE_SELF, &usage) != 0) {
    return -1;
  }
#if defined(__APPLE__)
  // ru_maxrss is bytes on Darwin/Apple platforms, kilobytes everywhere else.
  return usage.ru_maxrss / 1024;
#else
  return usage.ru_maxrss;
#endif
}
#endif

seams_status identity_quench(const double *xyz, size_t n, const double *box9, size_t box_len,
                             double *xyz_out, size_t xyz_out_len, double *box9_out,
                             size_t box9_out_len, void *) {
  if (xyz != nullptr && xyz_out != nullptr) {
    const std::size_t ncopy = std::min(xyz_out_len, n * 3);
    std::memcpy(xyz_out, xyz, ncopy * sizeof(double));
  }
  if (box9 != nullptr && box9_out != nullptr && box_len >= 9 && box9_out_len >= 9) {
    std::memcpy(box9_out, box9, 9 * sizeof(double));
  }
  return SEAMS_OK;
}

} // namespace

void *operator new(std::size_t bytes) {
  return allocate_throwing(bytes, alignof(std::max_align_t));
}

void *operator new[](std::size_t bytes) {
  return allocate_throwing(bytes, alignof(std::max_align_t));
}

void *operator new(std::size_t bytes, std::align_val_t alignment) {
  return allocate_throwing(bytes, static_cast<std::size_t>(alignment));
}

void *operator new[](std::size_t bytes, std::align_val_t alignment) {
  return allocate_throwing(bytes, static_cast<std::size_t>(alignment));
}

void *operator new(std::size_t bytes, const std::nothrow_t &) noexcept {
  try {
    return operator new(bytes);
  } catch (const std::bad_alloc &) {
    return nullptr;
  }
}

void *operator new[](std::size_t bytes, const std::nothrow_t &) noexcept {
  try {
    return operator new[](bytes);
  } catch (const std::bad_alloc &) {
    return nullptr;
  }
}

void *operator new(std::size_t bytes, std::align_val_t alignment, const std::nothrow_t &) noexcept {
  try {
    return operator new(bytes, alignment);
  } catch (const std::bad_alloc &) {
    return nullptr;
  }
}

void *operator new[](std::size_t bytes, std::align_val_t alignment,
                     const std::nothrow_t &) noexcept {
  try {
    return operator new[](bytes, alignment);
  } catch (const std::bad_alloc &) {
    return nullptr;
  }
}

void operator delete(void *p) noexcept { take(p); }
void operator delete[](void *p) noexcept { take(p); }
void operator delete(void *p, std::size_t) noexcept { take(p); }
void operator delete[](void *p, std::size_t) noexcept { take(p); }
void operator delete(void *p, std::align_val_t) noexcept { take(p); }
void operator delete[](void *p, std::align_val_t) noexcept { take(p); }
void operator delete(void *p, std::size_t, std::align_val_t) noexcept { take(p); }
void operator delete[](void *p, std::size_t, std::align_val_t) noexcept { take(p); }
void operator delete(void *p, const std::nothrow_t &) noexcept { take(p); }
void operator delete[](void *p, const std::nothrow_t &) noexcept { take(p); }
void operator delete(void *p, std::align_val_t, const std::nothrow_t &) noexcept { take(p); }
void operator delete[](void *p, std::align_val_t, const std::nothrow_t &) noexcept { take(p); }

TEST_CASE("a four-cycle is still the stored ring list", "[bcc_rings]") {
  const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
  const double box[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  require_ok(seams_set_num_threads(1));
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  require_ok(seams_system_set_atoms(sys, xyz, 4, box, 9, nullptr, nullptr));
  seams_rings *rings = nullptr;
  require_ok(seams_rings_find(sys, 1.2, 0, SEAMS_GRAPH_CUTOFF, 6, &rings));
  REQUIRE(seams_rings_count(rings) == 1);
  int hist[8] = {};
  require_ok(seams_rings_histogram(rings, hist, 8));
  REQUIRE(hist[4] == 1);
  int atoms[8] = {};
  std::size_t n_out = 0;
  require_ok(seams_rings_vertices(rings, 0, atoms, 8, &n_out));
  REQUIRE(n_out == 4);
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

TEST_CASE("body-centred cutoff rings are counted under a 512 MiB cap", "[bcc_rings]") {
  constexpr int cells = 6;
  constexpr double origin = -0.31;
  constexpr double length = 7.438;
  constexpr double step = length / static_cast<double>(cells);
  std::vector<double> xyz;
  xyz.reserve(static_cast<std::size_t>(cells) * cells * cells * 2 * 3);
  for (int iz = 0; iz < cells; ++iz) {
    for (int iy = 0; iy < cells; ++iy) {
      for (int ix = 0; ix < cells; ++ix) {
        const double x = origin + ix * step;
        const double y = origin + iy * step;
        const double z = origin + iz * step;
        xyz.insert(xyz.end(), {x, y, z, x + 0.5 * step, y + 0.5 * step, z + 0.5 * step});
      }
    }
  }
  const std::size_t n = xyz.size() / 3;
  REQUIRE(n == 432);
  const double box[9] = {origin, origin, origin, length, length, length, 0, 0, 0};
  constexpr double cutoff = 2.75;

  require_ok(seams_set_num_threads(1));
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  require_ok(seams_system_set_atoms(sys, xyz.data(), n, box, 9, nullptr, nullptr));

  seams_neighbours *nb = nullptr;
  require_ok(seams_neighbours_build(sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, &nb));
  std::size_t n_off = 0;
  std::size_t nnz = 0;
  require_ok(seams_neighbours_copy(nb, nullptr, 0, &n_off, nullptr, 0, &nnz));
  std::vector<int> offsets(n_off);
  std::vector<int> cols(nnz);
  require_ok(seams_neighbours_copy(nb, offsets.data(), n_off, &n_off, cols.data(), nnz, &nnz));
  seams_neighbours_destroy(nb);
  int max_deg = 0;
  for (int i = 0; i + 1 < static_cast<int>(offsets.size()); ++i) {
    max_deg = std::max(max_deg, offsets[static_cast<std::size_t>(i) + 1] - offsets[static_cast<std::size_t>(i)]);
  }
  REQUIRE(max_deg == 88);

  seams_rings *rings = nullptr;
  require_ok(seams_rings_find(sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, 6, &rings));
  int hist[8] = {};
  require_ok(seams_rings_histogram(rings, hist, 8));
  REQUIRE(hist[3] == 240192);
  REQUIRE(hist[4] == 1147608);
  REQUIRE(hist[5] == 48034944);
  REQUIRE(hist[6] == 1909728);
  const int total = hist[3] + hist[4] + hist[5] + hist[6];
  REQUIRE(total == 51332472);
  REQUIRE(seams_rings_count(rings) == total);
  std::size_t n_rings = 0;
  require_ok(seams_rings_nrings(rings, &n_rings));
  REQUIRE(n_rings == static_cast<std::size_t>(total));

  int scratch[8] = {};
  std::size_t n_out = 0;
  REQUIRE(seams_rings_vertices(rings, -1, scratch, 8, &n_out) == SEAMS_ERR_RANGE);
  REQUIRE(seams_rings_vertices(rings, total, scratch, 8, &n_out) == SEAMS_ERR_RANGE);

  std::vector<int> raw(n), quenched(n);
  int counts_raw[9] = {};
  int counts_q[9] = {};
  int rings_raw[8] = {};
  int rings_q[8] = {};
  int h_raw = 0, h_q = 0, h_delta = 0, ring_delta = 0, class_delta = 0;
  require_ok(seams_quenched_analysis(sys, identity_quench, nullptr, cutoff, 0, SEAMS_GRAPH_CUTOFF, 6, 1, 2,
                                     2.42, 30.0, raw.data(), raw.size(), quenched.data(), quenched.size(),
                                     counts_raw, counts_q, rings_raw, rings_q, 7, &h_raw, &h_q, &h_delta,
                                     &ring_delta, &class_delta));
  REQUIRE(rings_raw[3] == 240192);
  REQUIRE(rings_raw[4] == 1147608);
  REQUIRE(rings_raw[5] == 48034944);
  REQUIRE(rings_raw[6] == 1909728);
  REQUIRE(rings_q[3] == rings_raw[3]);
  REQUIRE(rings_q[4] == rings_raw[4]);
  REQUIRE(rings_q[5] == rings_raw[5]);
  REQUIRE(rings_q[6] == rings_raw[6]);
  REQUIRE(ring_delta == 0);

  std::vector<char> mask(n, 0);
  mask[0] = 1;
  int atoms[8] = {};
  std::vector<int> firstRing;
  std::vector<int> lastRing;
  std::size_t boundary = 0;
  {
    const auto src0 = primitive::ringNetwork(offsets, cols, 6, mask);
    REQUIRE(!src0.empty());
    firstRing = src0.front();
    lastRing = src0.back();
    boundary = src0.size();
    require_ok(seams_rings_vertices(rings, 0, atoms, 8, &n_out));
    REQUIRE(n_out == src0.front().size());
    REQUIRE(std::equal(src0.front().begin(), src0.front().end(), atoms));
  }
  REQUIRE(boundary < static_cast<std::size_t>(total));
  mask[0] = 0;
  std::vector<int> nextRing;
  for (std::size_t src = 1; src < n && nextRing.empty(); ++src) {
    mask[src] = 1;
    const auto page = primitive::ringNetwork(offsets, cols, 6, mask);
    if (!page.empty()) {
      nextRing = page.front();
    }
    mask[src] = 0;
  }
  REQUIRE(!nextRing.empty());
  require_ok(seams_rings_vertices(rings, static_cast<int>(boundary), atoms, 8,
                                  &n_out));
  REQUIRE(n_out == nextRing.size());
  REQUIRE(std::equal(nextRing.begin(), nextRing.end(), atoms));
  require_ok(seams_rings_vertices(rings, static_cast<int>(boundary - 1), atoms,
                                  8, &n_out));
  REQUIRE(n_out == lastRing.size());
  REQUIRE(std::equal(lastRing.begin(), lastRing.end(), atoms));
  require_ok(seams_rings_vertices(rings, 0, atoms, 8, &n_out));
  REQUIRE(n_out == firstRing.size());
  REQUIRE(std::equal(firstRing.begin(), firstRing.end(), atoms));

  const std::size_t tracked = peak_tracked_bytes();
  std::fprintf(stderr, "peak_tracked_bytes %zu\n", tracked);
  std::fflush(stderr);
  REQUIRE(tracked > 0);
  REQUIRE(tracked < kBudgetBytes);
  REQUIRE(tracked < kTrackedCeilingBytes);

#ifndef SEAMS_RING_MEMORY_ASAN
  const long rss_kb = peak_rss_kb();
  std::fprintf(stderr, "peak_rss_kb %ld\n", rss_kb);
  std::fflush(stderr);
  REQUIRE(rss_kb > 0);
  // Measured 146656 KB. The ceiling leaves room for the allocator.
  REQUIRE(rss_kb < 400000);
#endif

  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

TEST_CASE("dense cutoff cages stay inside the ring-storage budget", "[dense_store]") {
  // Three mutual neighbours are one primitive triangle.
  // The count and the stored ring are the same ring.
  const std::vector<std::vector<int>> triangle = {{0, 1, 2}, {1, 0, 2}, {2, 0, 1}};
  const auto triRings = primitive::ringNetwork(triangle, 6);
  const auto triHist = primitive::ringCensusCounts(triangle, 6);
  REQUIRE(triRings.size() == 1);
  REQUIRE(triRings[0].size() == 3);
  REQUIRE(triHist.size() > 3);
  REQUIRE(triHist[3] == 1);
  std::vector<int> triSorted = triRings[0];
  std::sort(triSorted.begin(), triSorted.end());
  REQUIRE(triSorted == std::vector<int>({0, 1, 2}));
  REQUIRE(primitive::ringNetworkMinSize(triangle, 6, 6).empty());

  // The 432-atom cell at 3.5 A is degree 168.
  // Storing every primitive ring allocates one vector per ring.
  // That allocation leaves the 512 MiB budget.
  // Cage membership uses the six-membered rings of that search.
  constexpr int cells = 6;
  constexpr double origin = -0.31;
  constexpr double length = 7.438;
  constexpr double step = length / static_cast<double>(cells);
  std::vector<double> xyz;
  xyz.reserve(static_cast<std::size_t>(cells) * cells * cells * 2 * 3);
  for (int iz = 0; iz < cells; ++iz) {
    for (int iy = 0; iy < cells; ++iy) {
      for (int ix = 0; ix < cells; ++ix) {
        const double x = origin + ix * step;
        const double y = origin + iy * step;
        const double z = origin + iz * step;
        xyz.insert(xyz.end(), {x, y, z, x + 0.5 * step, y + 0.5 * step, z + 0.5 * step});
      }
    }
  }
  const std::size_t n = xyz.size() / 3;
  REQUIRE(n == 432);
  const double box[9] = {origin, origin, origin, length, length, length, 0, 0, 0};

  require_ok(seams_set_num_threads(1));
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  require_ok(seams_system_set_atoms(sys, xyz.data(), n, box, 9, nullptr, nullptr));
  seams_cage_set *cages = nullptr;
  require_ok(seams_cages_find(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages));
  int nHex = 0;
  int nCubic = 0;
  int nWater = 0;
  int nBoth = 0;
  require_ok(seams_cages_counts(cages, &nHex, &nCubic, &nWater, &nBoth));
  REQUIRE(nHex == 0);
  REQUIRE(nCubic == 0);
  REQUIRE(nBoth == 0);
  REQUIRE(nWater == 432);
  seams_cages_destroy(cages);
  seams_system_destroy(sys);

  const std::size_t tracked = peak_tracked_bytes();
  std::fprintf(stderr, "dense_store peak_tracked_bytes %zu\n", tracked);
  std::fflush(stderr);
  REQUIRE(tracked > 0);
  REQUIRE(tracked < kBudgetBytes);
  REQUIRE(tracked < kTrackedCeilingBytes);
}

namespace {

// Every vertex of one half is bonded to every vertex of the other.
// Two vertices of each half close one ring of size 4.
// Longer cycles have chords.
// The graph then has (side * (side - 1) / 2)^2 primitive rings.
std::vector<std::vector<int>> complete_bipartite(int side) {
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(2 * side));
  for (int i = 0; i < 2 * side; ++i) {
    auto &row = rows[static_cast<std::size_t>(i)];
    row.push_back(i);
    for (int j = 0; j < side; ++j) {
      row.push_back(i < side ? side + j : j);
    }
  }
  return rows;
}

} // namespace

TEST_CASE("a ring list above 60 million rings is refused before storage", "[dense_store]") {
  // 7750^2 = 60062500 rings, just above the limit.
  const auto rows = complete_bipartite(125);
  const auto hist = primitive::ringCensusCounts(rows, 6);
  REQUIRE(hist[4] == 60062500);
  REQUIRE_THROWS_AS(primitive::ringNetwork(rows, 6), std::bad_alloc);
  // Storing up to the 512 MiB budget also throws std::bad_alloc.
  // The peak then passes this ceiling.
  REQUIRE(peak_tracked_bytes() < kTrackedCeilingBytes);
}

TEST_CASE("a ring count past the int range is refused as a storage failure", "[dense_store]") {
  // 46360^2 = 2149249600 rings of size 4 do not fit in an int.
  const auto rows = complete_bipartite(305);
  REQUIRE_THROWS_AS(primitive::ringCensusCounts(rows, 6), std::overflow_error);
  REQUIRE_THROWS_AS(primitive::ringNetwork(rows, 6), std::bad_alloc);
}
