// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// RationalSwitch over the lanes of rgsafemath. smooth_cv.cpp compiles this
// file once for each set of lanes.

#include <bit>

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

// A block of k powers carries G_k = sum y^i for i = 0 .. k-1,
// its first moment y G'_k and the factor y^k for the next block.
struct Series {
  Pack sum;
  Pack moment;
  Twofold<Pack> power;
};

// Append y^k and carry the next power, including its rounding error.
static inline Series append(const Series &g, Twofold<Pack> y, int k) {
  return {g.sum + g.power.hi, mul_add(Pack(static_cast<double>(k)), g.power.hi, g.moment),
          g.power * y};
}

static inline Series geometric(Twofold<Pack> y, int count) {
  const Pack zero(0.0), one(1.0);
  if (count == 0) {
    return {zero, zero, {one, zero}};
  }
  Series g{one, zero, y};
  int k = 1;
  const unsigned size = static_cast<unsigned>(count);
  for (unsigned bit = std::bit_floor(size) >> 1; bit != 0; bit >>= 1) {
    g.moment = mul_add(g.power.hi, mul_add(Pack(static_cast<double>(k)), g.sum, g.moment),
                       g.moment);
    g.sum = mul_add(g.power.hi, g.sum, g.sum);
    g.power = g.power * g.power;
    k *= 2;
    if ((size & bit) != 0) {
      g = append(g, y, k);
      ++k;
    }
  }
  return g;
}

// Both denominator forms need G_(n-1) or its last power. Keep the
// common six-power case small enough to unroll.
static inline Series prefixOf(Twofold<Pack> y, int n) {
  return n == 6 ? geometric(y, 5) : geometric(y, n - 1);
}

struct Ratio {
  Pack numerator, divisor;
  Twofold<Pack> base;
};

// A power can underflow before division by the length scale restores
// the slope. Form four nearly equal powers and divide the smallest
// one first. Even a product as small as 2^-2048 then has factors
// near 2^-512, with room to divide by a subnormal length.
static Pack scaledSlope(Ratio ratio, int exponent, Pack divisor, Pack coefficient) {
  // For a single power the ratio itself can be subnormal. Divide
  // directly by the product of the two lengths in this case.
  if (exponent == 1) {
    return (ratio.numerator / (ratio.divisor * divisor)) * coefficient;
  }
  const auto y = ratio.base;
  const int extra = exponent % 4;
  const auto block = geometric(y, exponent / 4).power;
  const Pack next = (block * y).hi;
  const Pack a = extra >= 1 ? next : block.hi;
  const Pack b = extra >= 2 ? next : block.hi;
  const Pack c = extra >= 3 ? next : block.hi;
  return ((a / divisor) * b) * (coefficient * c) * block.hi;
}

struct Slope {
  Pack power;
  Pack top;
  Pack denom;
  Pack fraction;
};

template <bool extendRange>
static inline Pack derivative(const RationalSwitch &sw, Ratio ratio, Mask near, Slope ds,
                              Pack taper, unsigned active) {
  const Pack divisor = ratio.divisor;
  const Pack square = ds.denom * ds.denom;
  const Pack ordinary = -ds.power * ds.top / square;
  if constexpr (!extendRange) {
    return (ordinary / divisor) * taper;
  }
  // Apply the taper before dividing by a subnormal length. The
  // untapered slope may overflow. Near the cutoff the last nonzero
  // taper has a factor of at least (2^-53)^3. Reserve 159 bits
  // for that factor before scaling a small power.
  const Pack direct = (ordinary * taper) / divisor;
  const Mask small = ds.power < Pack(0x1p-850);
  const unsigned lost = active & bits(small) & bits(ratio.base.hi > Pack(0.0));
  if (lost == 0) {
    return direct;
  }
  const Pack length = select(small, divisor, Pack(1.0));
  const Pack factor = -ds.top / square;
  const unsigned lower = bits(near);
  Pack restored = direct;
  if ((lost & lower) != 0) {
    restored = select(near, scaledSlope(ratio, sw.n - 1, length, factor), restored);
  }
  if ((lost & ~lower) != 0) {
    restored = select(near, restored, scaledSlope(ratio, sw.m - sw.n, length, factor));
  }
  return select(small, restored * taper, direct);
}

template <bool extendRange>
static inline Pack taperRate(const RationalSwitch &sw, Ratio ratio, Pack fraction,
                            Pack rational, Pack w, Pack width, unsigned active) {
  if constexpr (!extendRange) {
    return rational * (Pack(30.0) * w * w) / width;
  }
  // Share the length equally to keep w^2 / width in range. On the
  // far side the value itself may underflow before this scaling.
  const Pack rate = w / sqrt(width);
  const Pack direct = (rational * rate) * (Pack(30.0) * rate);
  const Mask small = rational < Pack(0x1p-1022);
  if ((active & bits(small)) == 0) {
    return direct;
  }
  const Pack length = select(small, width, Pack(1.0));
  const Pack term = scaledSlope(ratio, sw.m - sw.n, length, Pack(30.0) * fraction * w);
  return select(small, term * w, direct);
}

// Values at n distances, with derivatives when slope is supplied.
template <bool extendRange, bool single = false>
static inline void switchRowImpl(const RationalSwitch &sw, const double *distance, std::size_t n,
                                 double *value, double *slope) {
  const Pack zero(0.0), one(1.0), r0(sw.r0), d0(sw.d0), on(sw.dOn), last(sw.dMax);
  const Pack width(sw.dMax - sw.dOn);
  const Pack gap(static_cast<double>(sw.m - sw.n));
  for (std::size_t first = 0; first < n; first += Pack::width) {
    const int left = n - first < Pack::width ? static_cast<int>(n - first) : Pack::width;
    const Pack r = single ? Pack(*distance) : load_first(distance + first, left, sw.dMax);
    const unsigned active = (1u << left) - 1u;
    const Pack dr = r - d0;
    const Mask risen = dr >= zero;
    const Mask near = dr <= r0;
    const Pack divisor = select(near, r0, dr);
    // Only 0 <= y <= 1 counts, where the sums are at most m and m^2.
    const Pack small = select(risen, select(near, dr, r0), zero);
    const Pack y = small / divisor;
    // Large powers magnify the rounding of y. Keep the remainder
    // of the division alongside the product errors. For the 6/12
    // switch the far-side value uses powers of the rounded ratio.
    const bool standard = sw.n == 6 && sw.m == 12;
    // Normalize short distances before taking the division residual.
    // The low part of a subnormal product can vanish even for y near one.
    Pack scale = one;
    if constexpr (extendRange) {
      scale = select(divisor < Pack(0x1p-900), Pack(0x1p512), one);
    }
    const Pack length = divisor * scale;
    const Twofold<Pack> base{y, standard ? zero : mul_add(-y, length, small * scale) / length};
    const Ratio ratio{small, divisor, base};
    Pack rational;
    // Pack's default constructor leaves its lanes uninitialized.
    Slope ds{zero, zero, one, zero};
    if (sw.m == 2 * sw.n) {
      // G_2n = G_n (1 + y^n). Keep y^(n-1) for the slope when
      // the value rounds to one.
      const auto previous = prefixOf(base, sw.n).power;
      const auto full = previous * base;
      const Pack power = full.hi;
      const Pack denom = one + power;
      // For q = 1 / (1 + p), 1 - q is exact on [0, 1]. Recover
      // the remainder including the low word of p before rounding q.
      const Pack q = one / denom;
      const Pack rem = mul_add(-q, power, one - q) - q * full.lo;
      const Pack close = mul_add(q, rem, q);
      rational = close;
      if (standard && (bits(dr > r0) & active) != 0) {
        const Pack upper = extendSum(zero, y, 6);
        const Pack lower = extendSum(upper, y, 6);
        rational = select(near, close, power * (upper / lower));
      } else if (!standard) {
        rational = select(near, close, power / denom);
      }
      if (slope != nullptr) {
        ds = {select(near, previous.hi, power), gap, denom, q};
      }
    } else {
      // Write G_m = A + y^n B with A = G_n and B = G_(m-n).
      // Differentiate A/G_m on the near side and 1 - B/G_m on the
      // far side. The small power factors out of each numerator.
      const Series prefix = prefixOf(base, sw.n);
      const Pack previous = prefix.power.hi;
      const Pack a = prefix.sum + previous;
      const Pack moment = mul_add(Pack(static_cast<double>(sw.n - 1)), previous, prefix.moment);
      const Pack power = previous * y;
      const Pack nFactor(static_cast<double>(sw.n));
      const int d = sw.m - sw.n;
      Pack denom, far, top = zero;
      if (d == 1) {
        // G_1 is one and its first moment is zero.
        denom = a + power;
        far = y;
        if (slope != nullptr) {
          top = select(near, mul_sub(nFactor, a, moment), a + moment);
        }
      } else {
        // At m = 2n +/- 1 the two series differ by a single term.
        const Series b = d == sw.n - 1 ? prefix
                         : d == sw.n + 1
                             ? append({a, moment, prefix.power * base}, base, sw.n)
                             : geometric(base, d);
        denom = mul_add(power, b.sum, a);
        far = b.power.hi;
        if (slope != nullptr) {
          const Pack cross = a * b.moment - b.sum * moment;
          const Pack both = a * b.sum;
          top = mul_add(select(near, nFactor, gap), both, select(near, cross, -cross));
        }
      }
      const Pack q = a / denom;
      rational = select(near, q, far * q);
      if (slope != nullptr) {
        ds = {select(near, previous, far), top, denom, q};
      }
    }
    Pack taper = one, bend = zero;
    if ((bits(r > on) & active) != 0) {
      // The quintic H(t) = t^3 (10 - 15t + 6t^2) satisfies
      // H(1-t) = 1-H(t). Use the distance to the nearer endpoint,
      // clamped to zero outside the taper. This keeps the small tail.
      const Pack up = r - on, down = last - r;
      const Pack t = max(zero, min(up, down)) / width;
      const Pack h = t * t * t * (Pack(10.0) - Pack(15.0) * t + Pack(6.0) * t * t);
      taper = select(up <= down, one - h, h);
      if (slope != nullptr) {
        const Pack w = t * (one - t);
        bend = taperRate<extendRange>(sw, ratio, ds.fraction, rational, w, width, active);
      }
    }
    store_first(rational * taper, value + first, left);
    if (slope != nullptr) {
      const Pack rate = derivative<extendRange>(sw, ratio, near, ds, taper, active);
      const Pack result = select(r >= last, zero, select(risen, rate - bend, zero));
      store_first(result, slope + first, left);
    }
  }
}

static inline void switchRow(const RationalSwitch &sw, const double *distance, std::size_t n,
                             double *value, double *slope) {
  // The multiplier of the power is at most m <= 2^12 since both
  // geometric sums are at most G_m. A power rounded to zero is at
  // most 2^-1075, so a normal slope needs a scale below 2^-40.
  // For very short lengths, keep the ratio residual for values too.
  if (sw.r0 < 0x1p-900 ||
      (slope != nullptr && (sw.r0 < 0x1p-40 || sw.dMax - sw.dOn < 0x1p-40))) {
    switchRowImpl<true>(sw, distance, n, value, slope);
  } else if (n == 1) {
    // Broadcasting a single distance keeps the row arithmetic without
    // constructing a partial pack for each scalar call.
    switchRowImpl<false, true>(sw, distance, 1, value, slope);
  } else {
    switchRowImpl<false>(sw, distance, n, value, slope);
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
    store_first(sqrt(load_first(value + first, left, 0.0)), value + first, left);
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace smooth
