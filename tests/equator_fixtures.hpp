// Copyright (c) d-SEAMS developers
#pragma once

// Ring lists around one equator, ring 0 = {0..5}, for the double-diamond test
// of the host and of the device. The lists need no bonds, so no ring of them
// belongs to a hexagonal cage.

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <random>
#include <utility>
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
  int atoms = 0;
};

// The remainder of the raw draw gives the same frames on every platform
inline int drawBelow(std::mt19937 &rng, int n) {
  return static_cast<int>(rng() % static_cast<unsigned>(n));
}

inline std::vector<int> drawRanks(std::mt19937 &rng, std::size_t rings) {
  std::vector<int> rank(rings);
  std::iota(rank.begin(), rank.end(), 0);
  for (int i = static_cast<int>(rank.size()) - 1; i > 0; --i) {
    std::swap(rank[static_cast<std::size_t>(i)],
              rank[static_cast<std::size_t>(drawBelow(rng, i + 1))]);
  }
  return rank;
}

// The ring that a cage has on triplet k: the triplet, the outer neighbours of
// its two ends and an apex. The atoms beside the equator start at base.
inline std::vector<int> cageRing(int k, int base = 6) {
  return {k,
          (k + 1) % 6,
          (k + 2) % 6,
          base + (k + 2) % 6,
          base + 6 + k % 2,
          base + k};
}

constexpr int kCrowdedAtoms = 16;

// The extra rings draw from the atoms lowest to atoms - 1.
inline CrowdedFrame crowdedFrame(std::mt19937 &rng, int extra, int lowest = 0,
                                 int atoms = kCrowdedAtoms) {
  auto draw = [&rng](int n) { return drawBelow(rng, n); };
  CrowdedFrame frame;
  frame.atoms = atoms;
  frame.rings.push_back({0, 1, 2, 3, 4, 5});
  const int missing = draw(3) == 0 ? draw(6) : -1;
  for (int k = 0; k < 6; ++k) {
    if (k != missing) {
      frame.rings.push_back(cageRing(k));
    }
    for (int e = 0; e < extra; ++e) {
      std::vector<int> ring{k, (k + 1) % 6, (k + 2) % 6};
      while (ring.size() < 6) {
        const int atom = lowest + draw(atoms - lowest);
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
  frame.rank = drawRanks(rng, frame.rings.size());
  return frame;
}

// Half cages on ring 0: the three rings of a cage on the even triplets, or on
// the odd ones, with four atoms of their own beside the equator. Every even
// half makes a cage with every odd one. Each parity also has two halves that
// lack a ring and make none.
inline CrowdedFrame halfCages(std::mt19937 &rng, int even, int odd) {
  CrowdedFrame frame;
  frame.atoms = 6;
  frame.rings.push_back({0, 1, 2, 3, 4, 5});
  for (int parity = 0; parity < 2; ++parity) {
    const int whole = parity == 0 ? even : odd;
    for (int half = 0; half < whole + 2; ++half) {
      const int missing = half < whole ? -1 : drawBelow(rng, 3);
      for (int t = 0; t < 3; ++t) {
        if (t != missing) {
          frame.rings.push_back(cageRing(parity + 2 * t, frame.atoms));
        }
      }
      frame.atoms += 8;
    }
  }
  frame.rank = drawRanks(rng, frame.rings.size());
  return frame;
}
