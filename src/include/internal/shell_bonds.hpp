// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <bit>
#include <numbers>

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
