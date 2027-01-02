// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Cartesian bond harmonics over the lanes of rgsafemath. ylm_cartesian.cpp
// compiles this file once for each set of lanes, and every set gives the same
// bits.

namespace seams::ylm {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

#include <ylm_terms.hpp>

// Degree L of a pack of bonds. A lane that is not live gives zeros, and the
// return is the lanes that are.
template <int L>
static inline Mask harmonics(Pack x, Pack y, Pack z, Mask wanted, Pack *re, Pack *im) {
  const Pack zero(0.0), one(1.0);
  const Pack r2 = x * x + y * y + z * z;
  const Mask live = both(wanted, r2 > zero);
  const Pack square = select(live, r2, one);
  // Even degrees need no square root.
  const Pack power = L == 6   ? square * square * square
                     : L == 4 ? square * square
                              : square * sqrt(square);
  const double *norm = L == 3 ? N3 : L == 4 ? N4 : N6;
  solidTerms(L, x, y, z, r2, select(live, one / power, zero), norm, re, im);
  for (int m = 0; m < 2 * L + 1; ++m) {
    re[m] = select(live, re[m], zero);
    im[m] = select(live, im[m], zero);
  }
  return live;
}

template <int L>
static inline void batch(const double *dx, const double *dy, const double *dz, int n, double *re,
                         double *im) {
  constexpr int components = 2 * L + 1;
  const Mask all = Pack(0.0) < Pack(1.0);
  for (int b = 0; b < n; b += Pack::width) {
    const int left = n - b;
    Pack a[components], c[components];
    harmonics<L>(load_first(dx + b, left, 0.0), load_first(dy + b, left, 0.0),
                 load_first(dz + b, left, 0.0), all, a, c);
    const std::size_t at = static_cast<std::size_t>(b) * components;
    store_rows(a, components, left, re + at, components);
    store_rows(c, components, left, im + at, components);
  }
}

template <int L>
static inline bool sumRows4(const double *dx, const double *dy, const double *dz, double *rows,
                            int stride, int keep) {
  constexpr int components = 2 * L + 1;
  const Mask all = Pack(0.0) < Pack(1.0);
  for (int atom = 0; atom < 8; atom += Pack::width) {
    // Real and imaginary parts side by side, as in a row.
    Pack sum[2 * components];
    for (int m = 0; m < 2 * keep; ++m) {
      sum[m] = Pack(0.0);
    }
    for (int bond = 0; bond < 4; ++bond) {
      const int at = 8 * bond + atom;
      Pack re[components], im[components];
      const Mask live =
          harmonics<L>(Pack::load(dx + at), Pack::load(dy + at), Pack::load(dz + at), all, re, im);
      if (bits(live) != bits(all)) {
        return false;
      }
      for (int m = 0; m < keep; ++m) {
        sum[2 * m] = sum[2 * m] + re[m];
        sum[2 * m + 1] = sum[2 * m + 1] + im[m];
      }
    }
    store_rows(sum, 2 * keep, Pack::width, rows + static_cast<std::ptrdiff_t>(atom) * stride,
               static_cast<std::size_t>(stride));
  }
  return true;
}

template <int L>
static inline void localQl(const double *dx, const double *dy, const double *dz, int bonds,
                           const int *used, double prefactor, double *ql) {
  constexpr int components = 2 * L + 1;
  const Pack zero(0.0), one(1.0);
  for (int atom = 0; atom < 8; atom += Pack::width) {
    double count[Pack::width];
    int most = 0;
    for (int k = 0; k < Pack::width; ++k) {
      count[k] = used[atom + k];
      most = used[atom + k] > most ? used[atom + k] : most;
    }
    const Pack shell = Pack::load(count);
    Pack sumRe[components], sumIm[components];
    for (int m = 0; m < components; ++m) {
      sumRe[m] = sumIm[m] = zero;
    }
    for (int bond = 0; bond < bonds && bond < most; ++bond) {
      const std::ptrdiff_t at = 8 * static_cast<std::ptrdiff_t>(bond) + atom;
      Pack re[components], im[components];
      harmonics<L>(Pack::load(dx + at), Pack::load(dy + at), Pack::load(dz + at),
                   Pack(static_cast<double>(bond)) < shell, re, im);
      for (int m = 0; m < components; ++m) {
        sumRe[m] = sumRe[m] + re[m];
        sumIm[m] = sumIm[m] + im[m];
      }
    }
    const Mask some = shell > zero;
    const Pack inverse = one / select(some, shell, one);
    Pack power = zero;
    for (int m = 0; m < components; ++m) {
      const Pack re = sumRe[m] * inverse;
      const Pack im = sumIm[m] * inverse;
      power = power + (re * re + im * im);
    }
    select(some, sqrt(Pack(prefactor) * power), zero).store(ql + atom);
  }
}

// Up to eight bonds of degree 12 added to one row.
static inline void addBonds12(const double *dx, const double *dy, const double *dz, int n,
                              double *row, bool pairwise) {
  const Pack zero(0.0), one(1.0);
  Eight re[25], im[25];
  for (int part = 0; part < Eight::packs; ++part) {
    const int first = part * Pack::width;
    if (first >= n) {
      for (int m = 0; m < 25; ++m) {
        re[m].part[part] = im[m].part[part] = zero;
      }
      continue;
    }
    const Pack x = load_first(dx + first, n - first, 0.0);
    const Pack y = load_first(dy + first, n - first, 0.0);
    const Pack z = load_first(dz + first, n - first, 0.0);
    const Pack across = x * x + y * y;
    const Pack r2 = across + z * z;
    const Mask live = r2 > zero;
    const Pack square = select(live, r2, one);
    Pack a[25], c[25];
    ylm12Terms(x, y, z, (z * z) / square, across / square, one / square, a, c);
    for (int m = 0; m < 25; ++m) {
      re[m].part[part] = select(live, a[m], zero);
      im[m].part[part] = select(live, c[m], zero);
    }
  }
  for (int m = 0; m < 25; ++m) {
    row[2 * m] += pairwise ? re[m].pairwise_sum() : re[m].sum();
    row[2 * m + 1] += pairwise ? im[m].pairwise_sum() : im[m].sum();
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::ylm
