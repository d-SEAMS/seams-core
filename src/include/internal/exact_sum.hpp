//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
//-----------------------------------------------------------------------------------
#pragma once

#include <compiler_compat.hpp>
#include <rgsafemath.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

// Sums of doubles and of products of doubles, held without rounding, and the
// exact sign of a sum of products. The cutoff test (exact_predicate.hpp) and
// the reduction of a triclinic cell (euclidean_mic.cpp) decide their close
// cases with these.

namespace seams::exact {

inline constexpr double kUnitRoundoff = 0x1p-53;

inline void mul64(std::uint64_t a, std::uint64_t b, std::uint64_t &hi,
                  std::uint64_t &lo) noexcept {
  const std::uint64_t a0 = a & 0xffffffffULL;
  const std::uint64_t a1 = a >> 32;
  const std::uint64_t b0 = b & 0xffffffffULL;
  const std::uint64_t b1 = b >> 32;
  const std::uint64_t p00 = a0 * b0;
  const std::uint64_t p01 = a0 * b1;
  const std::uint64_t p10 = a1 * b0;
  const std::uint64_t p11 = a1 * b1;
  const std::uint64_t mid1 =
      (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
  lo = (p00 & 0xffffffffULL) | (mid1 << 32);
  hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid1 >> 32);
}

inline void unpackFiniteDouble(double x, bool &neg, std::uint64_t &mant,
                               int &exp) noexcept {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &x, sizeof(bits));
  neg = (bits >> 63) != 0ULL;
  const int rawExp = static_cast<int>((bits >> 52) & 0x7ffULL);
  const std::uint64_t frac = bits & ((std::uint64_t{1} << 52) - 1ULL);
  if (rawExp == 0) {
    mant = frac;
    exp = -1074;
  } else {
    mant = (std::uint64_t{1} << 52) | frac;
    exp = rawExp - 1075;
  }
}

// Sum of products of finite doubles, held without rounding as a
// two's-complement integer in units of 2^-2148. The largest product is below
// 2^2048, so 4352 bits leave room for 2^155 terms.
class ProductAccumulator {
public:
  void add(double x, double y) noexcept {
    if (x == 0.0 || y == 0.0) {
      return;
    }
    bool negX = false;
    bool negY = false;
    std::uint64_t mantX = 0;
    std::uint64_t mantY = 0;
    int expX = 0;
    int expY = 0;
    unpackFiniteDouble(x, negX, mantX, expX);
    unpackFiniteDouble(y, negY, mantY, expY);
    std::uint64_t hi = 0;
    std::uint64_t lo = 0;
    mul64(mantX, mantY, hi, lo);
    const int bit = expX + expY + 2148;
    const std::size_t first = static_cast<std::size_t>(bit >> 6);
    const unsigned int shift = static_cast<unsigned int>(bit & 63);
    std::uint64_t word[3] = {lo, hi, 0};
    if (shift != 0U) {
      word[0] = lo << shift;
      word[1] = (lo >> (64U - shift)) | (hi << shift);
      word[2] = hi >> (64U - shift);
    }
    const bool minus = negX != negY;
    std::uint64_t carry = 0;
    for (std::size_t k = first; k < kLimbs; ++k) {
      const std::size_t at = k - first;
      if (at >= 3 && carry == 0) {
        break;
      }
      const std::uint64_t w = at < 3 ? word[at] : 0;
      const std::uint64_t old = limb_[k];
      if (minus) {
        const std::uint64_t part = old - w;
        limb_[k] = part - carry;
        carry = static_cast<std::uint64_t>(old < w) + static_cast<std::uint64_t>(part < carry);
      } else {
        const std::uint64_t part = old + w;
        limb_[k] = part + carry;
        carry = static_cast<std::uint64_t>(part < old) +
                static_cast<std::uint64_t>(limb_[k] < part);
      }
    }
  }

  int sign() const noexcept {
    if ((limb_[kLimbs - 1] >> 63) != 0ULL) {
      return -1;
    }
    for (const std::uint64_t w : limb_) {
      if (w != 0ULL) {
        return 1;
      }
    }
    return 0;
  }

private:
  static constexpr std::size_t kLimbs = 68;
  std::uint64_t limb_[kLimbs] = {};
};

// Exact sign of sum_k a[k] * b[k] for finite doubles. rgsafemath returns the
// sum rounded once, and a rounded sum that is not zero has the right sign. A
// zero is a tie, or a sum too small for a double. When every factor is at
// least 2^-480 the products are multiples of 2^-1064, so only a tie gives
// zero. The integer accumulator takes the sums that leaves open.
SEAMS_NOINLINE SEAMS_COLD inline int exactDotSign(const double *a, const double *b,
                                                  std::size_t n) noexcept {
  const double v = rgsafemath_repro_dot(a, b, n);
  if (std::isfinite(v)) {
    if (v != 0.0) {
      return v < 0.0 ? -1 : 1;
    }
    bool tie = true;
    for (std::size_t k = 0; k < n && tie; ++k) {
      const double x = std::fabs(a[k]);
      const double y = std::fabs(b[k]);
      tie = x == 0.0 || y == 0.0 || (x >= 0x1p-480 && y >= 0x1p-480);
    }
    if (tie) {
      return 0;
    }
  }
  ProductAccumulator sum;
  for (std::size_t k = 0; k < n; ++k) {
    sum.add(a[k], b[k]);
  }
  return sum.sign();
}

// Exact sum of doubles as nonadjacent parts, smallest first (Shewchuk,
// Discrete Comput. Geom. 18, 305, 1997, grow-expansion without zeros). The
// largest part has the sign of the sum.
class Expansion {
public:
  Expansion() noexcept = default;
  Expansion(const Expansion &o) noexcept { *this = o; }
  Expansion &operator=(const Expansion &o) noexcept {
    n_ = o.n_;
    for (int k = 0; k < n_; ++k) {
      part_[k] = o.part_[k];
    }
    return *this;
  }

  void add(double b) noexcept {
    int m = 0;
    for (int k = 0; k < n_; ++k) {
      const auto [s, e] = rgsafemath::two_sum_inline(b, part_[k]);
      if (e != 0.0) {
        part_[m++] = e;
      }
      b = s;
    }
    if (m == kParts) {
      // No caller adds this many terms. NaN reads as "not settled".
      part_[0] = std::numeric_limits<double>::quiet_NaN();
      m = 1;
    } else if (b != 0.0) {
      part_[m++] = b;
    }
    n_ = m;
  }

  // Exact when a is an integer and the product does not overflow: the low
  // part is then a multiple of the last bit of b.
  void addProduct(double a, double b) noexcept {
    const auto [p, e] = rgsafemath::two_prod_fma_inline(a, b);
    add(e);
    add(p);
  }

  void add(const Expansion &o) noexcept {
    for (int k = 0; k < o.n_; ++k) {
      add(o.part_[k]);
    }
  }

  // Within 8 unit roundoffs of the sum, with its sign.
  double value() const noexcept {
    double s = 0.0;
    for (int k = 0; k < n_; ++k) {
      s += part_[k];
    }
    return s;
  }

  int size() const noexcept { return n_; }
  double part(int k) const noexcept { return part_[k]; }

private:
  // decide() puts at most 55 terms in one sum, and takeNearer() adds two sums.
  static constexpr int kParts = 128;
  double part_[kParts];
  int n_ = 0;
};

} // namespace seams::exact
