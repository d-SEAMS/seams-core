// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Areas of the five-membered rings of a source atom over the lanes of
// rgsafemath. coverage_stream.cpp compiles this file once for each set of
// lanes, and every set gives the same bits.

namespace seams::coverage {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Adds weight * |left + right| over all pairs of a left and a right area, for
// the three planes. The right areas have `stride` places each, a multiple of
// eight, and row i of `weight` is as long. The places from nr up hold zeros in
// `weight` and finite numbers in the areas.
static inline void pairAreas(const double *left, int nl, const double *right, int stride,
                             const double *weight, double *sum) {
  for (int plane = 0; plane < 3; ++plane) {
    const double *const own = left + plane * nl;
    const double *const other = right + plane * stride;
    Eight total(0.0);
    for (int i = 0; i < nl; ++i) {
      const Pack from(own[i]);
      for (int c = 0; c < stride; c += 8) {
        for (int k = 0; k < Eight::packs; ++k) {
          const int at = c + k * Pack::width;
          total.part[k] = total.part[k] +
                          abs(from + Pack::load(other + at)) * Pack::load(weight + i * stride + at);
        }
      }
    }
    sum[plane] = total.sum();
  }
}

} // namespace RGSAFEMATH_LANES_NAME

} // namespace seams::coverage
