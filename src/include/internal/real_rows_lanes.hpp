// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// The recurrence of RealRows over the lanes of rgsafemath. real_harmonics.cpp
// compiles this file once for each set of lanes.

namespace seams::harmonics {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// One row of (lMax + 1)^2 values for each of n unit vectors. block holds the
// rows of one pack before they are written out.
static inline void realRows(std::size_t degrees, const double *rise, const double *drop,
                            const double *sector, const double *x, const double *y, const double *z,
                            std::size_t n, double *block, double *rows) {
  constexpr std::size_t wide = Pack::width;
  const std::size_t stride = degrees * degrees;
  for (std::size_t first = 0; first < n; first += wide) {
    const std::size_t live = n - first < wide ? n - first : wide;
    double part[3][wide];
    for (std::size_t k = 0; k < wide; ++k) {
      const std::size_t at = first + (k < live ? k : live - 1);
      part[0][k] = x[at];
      part[1][k] = y[at];
      part[2][k] = z[at];
    }
    const Pack px = Pack::load(part[0]);
    const Pack py = Pack::load(part[1]);
    const Pack pz = Pack::load(part[2]);
    Pack re(sector[0]);
    Pack im(0.0);
    for (std::size_t m = 0; m < degrees; ++m) {
      if (m > 0) {
        const Pack scale(sector[m]);
        const Pack next = scale * (re * px - im * py);
        im = scale * (re * py + im * px);
        re = next;
      }
      const std::size_t real = m == 0 ? 0 : 2 * m - 1;
      Pack lowRe(0.0), lowIm(0.0), midRe = re, midIm = im;
      re.store(block + (m * m + real) * wide);
      if (m > 0) {
        im.store(block + (m * m + real + 1) * wide);
      }
      for (std::size_t l = m + 1; l < degrees; ++l) {
        const std::size_t at = l * (l + 1) / 2 + m;
        const Pack up = Pack(rise[at]) * pz;
        const Pack down(drop[at]);
        const Pack topRe = up * midRe - down * lowRe;
        topRe.store(block + (l * l + real) * wide);
        lowRe = midRe;
        midRe = topRe;
        if (m > 0) {
          const Pack topIm = up * midIm - down * lowIm;
          topIm.store(block + (l * l + real + 1) * wide);
          lowIm = midIm;
          midIm = topIm;
        }
      }
    }
    for (std::size_t k = 0; k < live; ++k) {
      double *row = rows + (first + k) * stride;
      for (std::size_t c = 0; c < stride; ++c) {
        row[c] = block[c * wide + k];
      }
    }
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::harmonics
