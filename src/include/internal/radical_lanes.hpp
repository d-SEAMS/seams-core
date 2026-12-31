// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// The corners of a radical cell against a plane, on the lanes of rgsafemath.
// radical_cells.cpp compiles this file once for each set of lanes, and every
// set gives the same bits.

namespace seams::radical {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Writes n . c - offset for each corner to `side`, and the corners above `band`
// to `above` in order. Returns the number of those, and how many are under
// -band. A corner that is not a number is in neither count. `side` and
// `above` have room for n rounded up to a multiple of eight.
static inline std::pair<int, int> splitCorners(const double *x, const double *y, const double *z,
                                               int n, double nx, double ny, double nz,
                                               double offset, double band, double *side,
                                               int *above) {
  const Pack ax(nx), ay(ny), az(nz), shift(offset), high(band), low(-band);
  constexpr double none = std::numeric_limits<double>::quiet_NaN();
  int found = 0;
  int under = 0;
  for (int i = 0; i < n; i += Pack::width) {
    const int left = n - i;
    const Pack s = ax * load_first(x + i, left, none) + ay * load_first(y + i, left, none) +
                   az * load_first(z + i, left, none) - shift;
    s.store(side + i);
    found += store_positions(bits(s > high), i, above + found);
    under += count(bits(s < low));
  }
  return {found, under};
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::radical
