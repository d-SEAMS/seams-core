// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// RationalSwitch over the lanes of rgsafemath. smooth_cv.cpp compiles this
// file once for each set of lanes.

namespace smooth {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Extend a geometric sum without changing its rounding order.
static inline Pack extendSum(Pack sum, Pack y, int times) {
  for (int i = 0; i < times; ++i) {
    sum = sum * y + Pack(1.0);
  }
  return sum;
}

// G_k = sum y^i for i = 0 .. k-1, its first moment y G'_k and y^(k-1).
// Concatenating two blocks costs one step even for large exponents.
struct Series {
  Pack sum;
  Pack moment;
  Twofold<Pack> last;
};

static inline Series geometric(Pack y, int count) {
  // Construct packs under this function's target attributes.
  Series g{Pack(1.0), Pack(0.0), {Pack(1.0), Pack(0.0)}};
  int bit = 1;
  while (bit <= count / 2) {
    bit *= 2;
  }
  int k = 1;
  for (bit >>= 1; bit > 0; bit >>= 1) {
    const auto power = g.last * y;
    g.moment = g.moment + power.hi * (g.moment + Pack(static_cast<double>(k)) * g.sum);
    g.sum = g.sum + power.hi * g.sum;
    k *= 2;
    if ((count & bit) != 0) {
      g.last = power * power;
      g.moment = g.moment + Pack(static_cast<double>(k)) * g.last.hi;
      g.sum = g.sum + g.last.hi;
      ++k;
    } else {
      g.last = power * g.last;
    }
  }
  return g;
}

// Keep both parts until the last product. On the far side, the small
// power multiplies the value of the switch as well as its derivative.
static inline Twofold<Pack> integerPower(Pack y, int exponent) {
  if (exponent == 5) {
    const auto y2 = two_product(y, y);
    return (y2 * y2) * y;
  }
  Twofold<Pack> result{Pack(1.0), Pack(0.0)};
  Twofold<Pack> square{y, Pack(0.0)};
  while (exponent > 0) {
    if ((exponent & 1) != 0) {
      result = result * square;
    }
    exponent >>= 1;
    if (exponent > 0) {
      square = square * square;
    }
  }
  return result;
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
    Pack rational, rise;
    if (sw.m == 2 * sw.n) {
      // G_2n(y) = G_n(y) (1 + y^n). Form the slope from y^(n-1)
      // directly, even when the value has rounded to one.
      const auto previous = integerPower(y, sw.n - 1);
      const Pack power = (previous * y).hi;
      const Pack inverse = one / (one + power);
      rational = inverse;
      if ((bits(dr > r0) & ((1u << left) - 1u)) != 0) {
        // Preserve the rounded product y^n (G_n / G_2n) above r0.
        // Only the value needs these sums, never their derivatives.
        const Pack upper = extendSum(zero, y, sw.n);
        const Pack lower = extendSum(upper, y, sw.n);
        rational = select(near, inverse, power * (upper / lower));
      }
      rise = -gap * select(near, previous.hi, power) * inverse * inverse;
    } else {
      // Write G_m = A + y^n B with A = G_n and B = G_(m-n).
      // Differentiate A/G_m on the near side and 1 - B/G_m on the
      // far side. The small power factors out of each numerator.
      const Series a = geometric(y, sw.n);
      const Series b = geometric(y, sw.m - sw.n);
      const Pack denom = a.sum + (a.last * y).hi * b.sum;
      const Pack q = a.sum / denom;
      const Pack power = (b.last * y).hi;
      const Pack cross = a.sum * b.moment - b.sum * a.moment;
      const Pack both = a.sum * b.sum;
      const Pack leftSlope = Pack(static_cast<double>(sw.n)) * both + cross;
      const Pack rightSlope = gap * both - cross;
      rational = select(near, q, power * q);
      rise = -select(near, a.last.hi, power) * select(near, leftSlope, rightSlope) /
             (denom * denom);
    }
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
