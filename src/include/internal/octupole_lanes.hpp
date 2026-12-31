// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// The l = 3 harmonics of the bonds of one shell over the lanes of rgsafemath.
// bop.cpp compiles this file once for each set of lanes.

namespace seams::harmonics {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// The m = 0 channel, then the sine and cosine parts of m = 1, 2 and 3. x, y
// and z hold count rounded up to a multiple of eight. With terms, each bond
// goes to its own column. Otherwise the bonds add to sum from first to last.
// A bond of length zero counts as a bond along z.
static inline void octupole(const double *x, const double *y, const double *z, int count,
                            const double *norm, double *sum, double *terms, std::size_t stride) {
  constexpr int channels = 7;
  const Pack zero(0.0), one(1.0), two(2.0), three(3.0), five(5.0);
  const Pack n0(norm[0]), n1(norm[1]), n2(norm[2]), n3(norm[3]);
  for (int first = 0; first < count; first += Pack::width) {
    const Pack px = Pack::load(x + first);
    const Pack py = Pack::load(y + first);
    const Pack pz = Pack::load(z + first);
    const Pack x2 = px * px;
    const Pack y2 = py * py;
    const Pack z2 = pz * pz;
    const Pack r2 = x2 + y2 + z2;
    const Mask apart = r2 > zero;
    // Clang takes a division into the arms of a select, and would divide by zero.
    const Pack square = r2 + select(apart, zero, one);
    const Pack inverse = one / (square * sqrt(square));
    const Pack axial = (five * z2 - r2) * inverse;
    const Pack planar = pz * inverse;
    const Pack channel[channels] = {
        select(apart, n0 * (planar * (five * z2 - three * r2)), two * n0),
        n1 * (py * axial),
        n1 * (px * axial),
        n2 * (planar * (y2 - x2)),
        n2 * (two * px * py * planar),
        n3 * (py * (y2 - three * x2) * inverse),
        n3 * (px * (three * y2 - x2) * inverse)};
    const int live = count - first < Pack::width ? count - first : Pack::width;
    double lane[Pack::width];
    for (int c = 0; c < channels; ++c) {
      channel[c].store(lane);
      if (terms != nullptr) {
        for (int k = 0; k < live; ++k) {
          terms[static_cast<std::size_t>(c) * stride + static_cast<std::size_t>(first + k)] =
              lane[k];
        }
        continue;
      }
      double total = sum[c];
      for (int k = 0; k < live; ++k) {
        total += lane[k];
      }
      sum[c] = total;
    }
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::harmonics
