// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <bit>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace seams::cna {

inline constexpr double kScale = (1.0 + std::numbers::sqrt2) * 0.5;

// Four neighbours joined by two bonds. The two bonds touch all four
// sites in a 421 pair, three in a 422 pair. Visit each bond only once.
// A row is a mask of the neighbours bonded to one site at this cutoff.
template <typename Row>
inline int closePacked(unsigned common, Row row) {
  if (std::popcount(common) != 4) {
    return 0;
  }
  int bonds = 0;
  unsigned touched = 0;
  // The fourth site has no remaining partner.
  for (int i = 0; i < 3; ++i) {
    const int a = std::countr_zero(common);
    common &= common - 1;
    const unsigned partners = row(a) & common;
    bonds += std::popcount(partners);
    touched |= partners | (static_cast<unsigned>(partners != 0) << a);
  }
  if (bonds != 2) {
    return 0;
  }
  return std::popcount(touched) == 4 ? 421 : 422;
}

} // namespace seams::cna

namespace seams::shell {

// A shell has at most 32 sites. Each bit in a row is a bond to one
// other site. Visit the sites with the most known neighbours first.
class BondOrder {
  struct Step {
    int site;
    unsigned linked;
  };
  static constexpr int capacity = std::numeric_limits<unsigned>::digits;
  Step steps_[capacity]{};
  unsigned all_ = 0;

public:
  BondOrder(const unsigned *rows, int n) {
    if (n < 1 || n > capacity) {
      throw std::invalid_argument("a bond row needs one bit per shell site");
    }
    all_ = ~0u >> (capacity - n);
    unsigned visited = 0;
    for (int i = 0; i < n; ++i) {
      int best = -1;
      for (unsigned rest = all_ ^ visited; rest; rest &= rest - 1) {
        const int j = std::countr_zero(rest);
        const unsigned linked = rows[j] & visited;
        const int count = std::popcount(linked);
        if (count > best) {
          steps_[i] = {j, linked};
          best = count;
        }
      }
      visited |= 1u << steps_[i].site;
    }
  }

  // A candidate must have exactly the specified bonds to sites already
  // placed. Removing its bit for the next step makes the map one-to-one.
  template <class Accept>
  bool match(const unsigned *rows, Accept accept) const {
    int map[capacity];
    const auto place = [&](const auto &next, int depth, unsigned available) -> bool {
      if (!available) {
        return accept(map);
      }
      const auto &step = steps_[depth];
      unsigned choices = available;
      unsigned linked = 0;
      for (unsigned bits = step.linked; bits; bits &= bits - 1) {
        const int j = map[std::countr_zero(bits)];
        linked |= 1u << j;
        choices &= rows[j];
      }
      for (; choices; choices &= choices - 1) {
        const int j = std::countr_zero(choices);
        if ((rows[j] & ~available) != linked) {
          continue;
        }
        map[step.site] = j;
        if (next(next, depth + 1, available ^ (1u << j))) {
          return true;
        }
      }
      return false;
    };
    return place(place, 0, all_);
  }
};

} // namespace seams::shell
