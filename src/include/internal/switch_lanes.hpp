// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// RationalSwitch over the lanes of rgsafemath. smooth_cv.cpp compiles this
// file once for each set of lanes.

namespace smooth {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Horner for 1 + y + ... + y^(k-1) and its derivative.
struct Geometric {
  Pack sum{0.0};
  Pack deriv{0.0};
};

static inline Geometric geometricStep(Geometric at, Pack y, int times) {
  const Pack one(1.0);
  for (int i = 0; i < times; ++i) {
    at.deriv = at.deriv * y + at.sum;
    at.sum = at.sum * y + one;
  }
  return at;
}

// The switch and its slope at n distances. A slope is taken before the
// value of a lane is known to need it, so each quotient is given a divisor
// that is not zero.
static inline void switchRow(const RationalSwitch &sw, const double *distance, std::size_t n,
                             double *value, double *slope) {
  const Pack zero(0.0), one(1.0), r0(sw.r0), d0(sw.d0), on(sw.dOn), last(sw.dMax);
  const Pack width(sw.dMax - sw.dOn);
  const Pack gap(static_cast<double>(sw.m - sw.n));
  for (std::size_t first = 0; first < n; first += Pack::width) {
    const int left = n - first < Pack::width ? static_cast<int>(n - first) : Pack::width;
    const Pack r = load_first(distance + first, left, sw.dMax);
    const Pack dr = r - d0;
    const Mask risen = dr >= zero;
    const Mask near = dr <= r0;
    const Pack divisor = select(near, r0, dr);
    // Only 0 <= y <= 1 counts, where the sums are at most m and m^2.
    const Pack y = select(risen, select(near, dr, r0), zero) / divisor;
    const Geometric upper = geometricStep({}, y, sw.n);
    const Geometric lower = geometricStep(upper, y, sw.m - sw.n);
    const Pack q = upper.sum / lower.sum;
    const Pack dq = (upper.deriv * lower.sum - upper.sum * lower.deriv) / (lower.sum * lower.sum);
    // Past r0 a power of (r - d0) / r0 overflows for large exponents, so the
    // ratio is y^(m-n) G_n(y) / G_m(y) in the inverse y, with G_k the sum.
    // The power is rounded once, from the product of its two parts.
    Twofold<Pack> power{one, zero};
    Twofold<Pack> square{y, zero};
    for (int k = sw.m - sw.n; k > 0; k >>= 1) {
      if ((k & 1) != 0) {
        power = power * square;
      }
      square = square * square;
    }
    const Pack rational = select(risen, select(near, q, power.hi * q), one);
    const Pack rise = select(near, dq, power.hi * (gap * q + y * dq) * Pack(-1.0));
    const Pack drop = select(risen, rise / divisor, zero);
    // T = 1 - u^3 (10 - 15u + 6u^2) = v^3 (1 + 3u + 6u^2) with v = 1 - u. Each
    // form is evaluated on the half where it has no cancellation, so T stays
    // in [0, 1] and is not rounded below zero next to dMax. The rational
    // factor multiplies T' before the division by the width so that a zero
    // factor stays zero.
    const Pack u = (r - on) / width;
    const Pack v = (last - r) / width;
    const Pack six = Pack(6.0) * u * u;
    const Pack taper = select(u <= Pack(0.5), one - u * u * u * (Pack(10.0) - Pack(15.0) * u + six),
                              v * v * v * (one + Pack(3.0) * u + six));
    const Pack bend = rational * (Pack(30.0) * u * u * v * v) / width;
    const Mask tapered = r > on;
    const Mask gone = r >= last;
    Pack s = select(gone, zero, select(tapered, rational * taper, rational));
    Pack ds = select(gone, zero, select(tapered, drop * taper - bend, drop));
    double part[2][Pack::width];
    s.store(part[0]);
    ds.store(part[1]);
    for (int k = 0; k < left; ++k) {
      value[first + static_cast<std::size_t>(k)] = part[0][k];
      slope[first + static_cast<std::size_t>(k)] = part[1][k];
    }
  }
}

// Each vector over its length, or zero when it has none.
static inline void unitRow(const double *x, const double *y, const double *z, const double *length,
                           std::size_t n, std::array<double, 3> *unit) {
  for (std::size_t first = 0; first < n; first += Pack::width) {
    const int left = n - first < Pack::width ? static_cast<int>(n - first) : Pack::width;
    const Pack r = load_first(length + first, left, 1.0);
    const Pack size = select(r > Pack(0.0), r, Pack(1.0));
    double part[3][Pack::width];
    (load_first(x + first, left, 0.0) / size).store(part[0]);
    (load_first(y + first, left, 0.0) / size).store(part[1]);
    (load_first(z + first, left, 0.0) / size).store(part[2]);
    for (int k = 0; k < left; ++k) {
      unit[first + static_cast<std::size_t>(k)] = {part[0][k], part[1][k], part[2][k]};
    }
  }
}

static inline void rootRow(double *value, std::size_t n) {
  for (std::size_t first = 0; first < n; first += Pack::width) {
    const int left = n - first < Pack::width ? static_cast<int>(n - first) : Pack::width;
    double part[Pack::width];
    sqrt(load_first(value + first, left, 0.0)).store(part);
    for (int k = 0; k < left; ++k) {
      value[first + static_cast<std::size_t>(k)] = part[k];
    }
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace smooth
