// Copyright (c) d-SEAMS developers
#include <catch2/catch_test_macros.hpp>

#include <topo_bulk.hpp>

#include <atomic>
#include <cstdint>
#include <thread>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

extern "C" std::uint64_t seams_ddc_row_copies(void);

namespace {

std::vector<ring::EquatorChoice> cliques(int groups, int width) {
  std::vector<ring::EquatorChoice> rows(static_cast<std::size_t>(groups * width));
  for (int group = 0; group < groups; ++group) {
    for (int atom = 0; atom < width; ++atom) {
      auto &row = rows[static_cast<std::size_t>(group * width + atom)];
      row.n = width - 1;
      int slot = 0;
      for (int other = 0; other < width; ++other) {
        if (other == atom) {
          continue;
        }
        row.put(slot++, group * width + other);
      }
    }
  }
  return rows;
}

} // namespace

TEST_CASE("parallel equator rows count the same copies as one thread", "[ddc]") {
  const auto rows = cliques(40, 10);
  std::vector<int> order(rows.size());
  for (int i = 0; i < static_cast<int>(order.size()); ++i) {
    order[static_cast<std::size_t>(i)] = i;
  }
#ifdef SEAMS_HAS_OPENMP
  const int saved = omp_get_max_threads();
  omp_set_num_threads(1);
#endif
  const auto serial = ring::maximumEquators(rows, order, nullptr);
  const auto copies1 = seams_ddc_row_copies();
#ifdef SEAMS_HAS_OPENMP
  omp_set_num_threads(8);
#endif
  REQUIRE(copies1 > 0);
  for (int trial = 0; trial < 40; ++trial) {
    const auto parallel = ring::maximumEquators(rows, order, nullptr);
    const auto copies8 = seams_ddc_row_copies();
    REQUIRE(parallel == serial);
    REQUIRE(copies8 == copies1);
  }
#ifdef SEAMS_HAS_OPENMP
  omp_set_num_threads(saved);
#endif
}

TEST_CASE("a cage search keeps the long conflict rows of another caller", "[ddc]") {
  // Nine conflicts per choice, three of them past the inline part.
  constexpr int kWidth = 10;
  const auto rows = cliques(2, kWidth);
  const std::vector<std::vector<int>> rings = {{0, 1, 2, 3, 4, 5}};
  std::vector<ring::strucType> types(rings.size(), ring::strucType::unclassified);
  std::vector<cage::Cage> cages;
  REQUIRE(ring::findDDC(rings, types, {}, cages).empty());
  for (int at = 0; at < static_cast<int>(rows.size()); ++at) {
    const auto &row = rows[static_cast<std::size_t>(at)];
    const int first = at - at % kWidth;
    REQUIRE(row.n == kWidth - 1);
    for (int slot = 0; slot < row.n; ++slot) {
      INFO("choice " << at << ", slot " << slot);
      REQUIRE(row.idAt(slot) == first + slot + static_cast<int>(slot >= at - first));
    }
  }
}

TEST_CASE("two host threads pack crowded conflict rows at the same time", "[ddc]") {
  // A row of nine conflicts is longer than the inline part of a row.
  const auto rows = cliques(40, 10);
  std::vector<int> order(rows.size());
  for (int i = 0; i < static_cast<int>(order.size()); ++i) {
    order[static_cast<std::size_t>(i)] = i;
  }
  const auto alone = ring::maximumEquators(rows, order, nullptr);
  REQUIRE(alone.size() == 40);
  constexpr int kHosts = 2;
  std::atomic<int> ready{0};
  std::atomic<int> differing{0};
  auto pack = [&] {
#ifdef SEAMS_HAS_OPENMP
    omp_set_num_threads(2);
#endif
    ++ready;
    while (ready.load() < kHosts) {
      std::this_thread::yield();
    }
    for (int trial = 0; trial < 200; ++trial) {
      if (ring::maximumEquators(rows, order, nullptr) != alone) {
        ++differing;
      }
    }
  };
  std::thread other(pack);
  pack();
  other.join();
  REQUIRE(differing.load() == 0);
}
