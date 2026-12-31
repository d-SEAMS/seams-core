// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// The first two Legendre sums of a dipole correlation on the lanes of
// rgsafemath. trajectory.cpp compiles this file once for each set of lanes, and
// every set gives the same bits.

namespace traj {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Adds the cosines between n pairs of unit vectors to `sum` and their squares to
// `square`. A cosine is limited to [-1, 1]. The components of a vector are `row`
// apart, a multiple of eight, and the places from n up to it hold zeros.
static inline void addCosines(const double *a, const double *b, std::size_t n, std::size_t row,
                              double &sum, double &square) {
  const Pack one(1.0), minus(-1.0);
  Eight first(0.0), second(0.0);
  for (std::size_t i = 0; i < n; i += 8) {
    for (int k = 0; k < Eight::packs; ++k) {
      const std::size_t at = i + static_cast<std::size_t>(k) * Pack::width;
      const Pack dot = Pack::load(a + at) * Pack::load(b + at) +
                       Pack::load(a + row + at) * Pack::load(b + row + at) +
                       Pack::load(a + 2 * row + at) * Pack::load(b + 2 * row + at);
      const Pack cosine = min(max(dot, minus), one);
      first.part[k] = first.part[k] + cosine;
      second.part[k] = second.part[k] + cosine * cosine;
    }
  }
  sum += first.sum();
  square += second.sum();
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace traj
