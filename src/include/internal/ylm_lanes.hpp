// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Cartesian bond harmonics over the lanes of rgsafemath. ylm_cartesian.cpp
// compiles this file once for each set of lanes, and every set gives the same
// bits.

namespace seams::ylm {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

#include <row_lanes.hpp>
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

// The order of the q_lm in each lane, from the parts m = -L to 0 with mirror and
// otherwise from all of them, real and imaginary in turn. A part with m > 0 has
// the modulus of its partner, and the squares add from m = -L to L either way.
template <int L, bool mirror>
RGSAFEMATH_LANES_INLINE Pack orderOf(const Pack *row, const Pack &prefactor) {
  constexpr int parts = mirror ? L + 1 : 2 * L + 1;
  Pack square[parts], power(0.0);
  for (int m = 0; m < parts; ++m) {
    square[m] = row[2 * m] * row[2 * m] + row[2 * m + 1] * row[2 * m + 1];
    power = power + square[m];
  }
  for (int m = L - 1; mirror && m >= 0; --m) {
    power = power + square[m];
  }
  return sqrt(prefactor * power);
}

// The mean harmonics q_lm over the bonds of each atom and their order, with an
// atom in each lane. The atoms have the rows of a block in x, y and z, and a
// bond of length zero does not count. An atom without a bond gets zeros. rows
// takes the parts of an atom every stride numbers, unless it is null.
template <int L, bool mirror>
static inline void orders(const double *x, const double *y, const double *z, const int *offsets,
                          int atoms, double prefactor, double *rows, int stride, double *ql) {
  constexpr int parts = mirror ? L + 1 : 2 * L + 1;
  constexpr int wide = Pack::width;
  const Pack zero(0.0), one(1.0);
  for (int first = 0; first < atoms; first += wide) {
    RowLanes bonds(offsets, first, atoms);
    Pack sum[2 * parts], used = zero;
    for (Pack &part : sum) part = zero;
    for (int from = 0; from < bonds.longest; from += wide, bonds.next()) {
      Pack px[wide], py[wide], pz[wide];
      bonds.read(x, px);
      bonds.read(y, py);
      bonds.read(z, pz);
      for (int k = 0; k < wide && from + k < bonds.longest; ++k) {
        Pack re[2 * L + 1], im[2 * L + 1];
        const Mask live = harmonics<L>(px[k], py[k], pz[k], bonds.has(from + k), re, im);
        used = used + select(live, one, zero);
        for (int m = 0; m < parts; ++m) {
          sum[2 * m] = sum[2 * m] + re[m];
          sum[2 * m + 1] = sum[2 * m + 1] + im[m];
        }
      }
    }
    const Pack inverse = one / select(used > zero, used, one);
    for (Pack &part : sum) part = part * inverse;
    const int live = atoms - first < wide ? atoms - first : wide;
    if (rows != nullptr) {
      store_rows(sum, 2 * parts, live, rows + static_cast<std::ptrdiff_t>(first) * stride,
                 static_cast<std::size_t>(stride));
    }
    store_first(orderOf<L, mirror>(sum, Pack(prefactor)), ql + first, live);
  }
}

// The order of the mean over the row of an atom and the rows of its
// neighbours, for the atoms from begin to end. Each row starts stride numbers
// after the one before it, so many that whole packs cover the parts of a row.
template <int L, bool mirror>
static inline void averages(const double *rows, int stride, const int *offsets, const int *cols,
                            int begin, int end, double prefactor, double *ql) {
  constexpr int wide = Pack::width;
  constexpr int packs = (2 * (mirror ? L + 1 : 2 * L + 1) + wide - 1) / wide;
  for (int first = begin; first < end; first += wide) {
    const int live = end - first < wide ? end - first : wide;
    Pack part[packs * wide];
    for (int k = 0; k < wide; ++k) {
      if (k >= live) {
        for (int p = 0; p < packs; ++p) part[p * wide + k] = Pack(0.0);
        continue;
      }
      const int i = first + k;
      const double *row = rows + static_cast<std::ptrdiff_t>(i) * stride;
      Pack sum[packs];
      for (int p = 0; p < packs; ++p) sum[p] = Pack::load(row + p * wide);
      for (int bond = offsets[i]; bond < offsets[i + 1]; ++bond) {
        const double *other = rows + static_cast<std::ptrdiff_t>(cols[bond]) * stride;
        for (int p = 0; p < packs; ++p) sum[p] = sum[p] + Pack::load(other + p * wide);
      }
      const Pack inverse(1.0 / static_cast<double>(offsets[i + 1] - offsets[i] + 1));
      for (int p = 0; p < packs; ++p) part[p * wide + k] = sum[p] * inverse;
    }
    for (int p = 0; p < packs; ++p) transpose(part + p * wide);
    store_first(orderOf<L, mirror>(part, Pack(prefactor)), ql + (first - begin), live);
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
