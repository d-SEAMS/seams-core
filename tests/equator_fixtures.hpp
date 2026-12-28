// Copyright (c) d-SEAMS developers
#pragma once

// Ring lists around one equator, ring 0 = {0..5}, for the double-diamond test
// of the host and of the device. The lists need no bonds, so no ring of them
// belongs to a hexagonal cage.

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <random>
#include <vector>

// Peripherals on the triplets T_k = (k, k+1, k+2) of the equator. One of them
// shares a fourth or fifth atom with the equator and holds two or three of the
// triplets, and only with it in two places do the six rings meet every
// intersection. The extra ring is another witness for the second place. A cage
// needs six rings that share exactly three atoms with the equator, so no list
// has one.
struct DdcFixture {
  const char *name;
  std::vector<std::vector<int>> rings;
  std::vector<int> extra;
};

inline std::vector<DdcFixture> repeatedWitnessFixtures() {
  return {
      {"P_1 = P_0",
       {{0, 1, 2, 3, 4, 5},
        {0, 1, 2, 3, 6, 7},
        {2, 3, 4, 6, 8, 9},
        {4, 5, 0, 6, 7, 10},
        {3, 4, 5, 7, 6, 11},
        {5, 0, 1, 7, 12, 13},
        {1, 2, 14, 15, 16, 17}},
       {1, 2, 3, 7, 6, 12}},
      {"P_2 = P_0",
       {{0, 1, 2, 3, 4, 5},
        {0, 1, 2, 3, 4, 6},
        {4, 5, 0, 6, 8, 9},
        {1, 2, 3, 7, 10, 11},
        {3, 4, 5, 7, 10, 12},
        {5, 0, 1, 7, 11, 13},
        {2, 14, 15, 16, 17, 18}},
       {2, 3, 4, 6, 19, 20}},
  };
}

// Ring 0 is {0..5}. A triplet of it carries the ring that a double-diamond
// cage has there and extra rings that fill the triplet up with atoms drawn at
// random, so several rings compete for each place of the cage. Some frames
// lack one of the six cage rings, or repeat one of them or ring 0.
struct CrowdedFrame {
  std::vector<std::vector<int>> rings;
  std::vector<int> rank;
};

constexpr int kCrowdedAtoms = 16;

inline CrowdedFrame crowdedFrame(std::mt19937 &rng, int extra) {
  // The remainder of the raw draw gives the same frames on every platform
  auto draw = [&rng](int n) {
    return static_cast<int>(rng() % static_cast<unsigned>(n));
  };
  // The triplet, the outer neighbours of its two ends and an apex
  auto cageRing = [](int k) {
    return std::vector<int>{
        k, (k + 1) % 6, (k + 2) % 6, 6 + (k + 2) % 6, 12 + k % 2, 6 + k};
  };
  CrowdedFrame frame;
  frame.rings.push_back({0, 1, 2, 3, 4, 5});
  const int missing = draw(3) == 0 ? draw(6) : -1;
  for (int k = 0; k < 6; ++k) {
    if (k != missing) {
      frame.rings.push_back(cageRing(k));
    }
    for (int e = 0; e < extra; ++e) {
      std::vector<int> ring{k, (k + 1) % 6, (k + 2) % 6};
      while (ring.size() < 6) {
        const int atom = draw(kCrowdedAtoms);
        if (std::find(ring.begin(), ring.end(), atom) == ring.end()) {
          ring.push_back(atom);
        }
      }
      frame.rings.push_back(ring);
    }
  }
  if (draw(2) == 0) {
    frame.rings.push_back({0, 1, 2, 3, 4, 5});
  }
  if (draw(2) == 0) {
    frame.rings.push_back(cageRing(draw(6)));
  }
  frame.rank.resize(frame.rings.size());
  std::iota(frame.rank.begin(), frame.rank.end(), 0);
  for (int i = static_cast<int>(frame.rank.size()) - 1; i > 0; --i) {
    std::swap(frame.rank[static_cast<std::size_t>(i)],
              frame.rank[static_cast<std::size_t>(draw(i + 1))]);
  }
  return frame;
}
