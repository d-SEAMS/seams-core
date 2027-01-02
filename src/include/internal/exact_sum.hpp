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
#include <rgsafemath_exact.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

// Sums of doubles and of products of doubles, held without rounding, and the
// exact sign of a sum of products. The cutoff test (exact_predicate.hpp) and
// the reduction of a triclinic cell (euclidean_mic.cpp) decide their close
// cases with these.

namespace seams::exact {

inline constexpr double kUnitRoundoff = 0x1p-53;

// The exact product can be smaller than the least subnormal. Read the
// sign before rounding. The packed finite digits are nonnegative except
// for the signed top digit. The last word holds exceptional flags.
template <int N> inline int packedSign(const rgsafemath::ExactAccumulator<N> &sum) noexcept {
  using Sum = rgsafemath::ExactAccumulator<N>;
  std::int64_t words[Sum::kReductionWords];
  sum.packReduction(words);
  if (words[Sum::kLimbs - 1] < 0) {
    return -1;
  }
  return std::any_of(words, words + Sum::kLimbs, [](auto w) { return w != 0; }) ? 1 : 0;
}

class ProductAccumulator {
  rgsafemath::ExactAccumulator<2> sum_;

public:
  void add(double x, double y) noexcept { sum_.addProduct(x, y); }
  void addSquare(double x, bool negative = false) noexcept { sum_.addSquare(x, negative); }
  double value() const noexcept { return sum_.value(); }
  int sign() const noexcept { return packedSign(sum_); }
};

// Six signed products. A zero row or column settles a planar fit directly.
SEAMS_NOINLINE inline int exactDetSign(const double h[3][3]) noexcept {
  for (int i = 0; i < 3; ++i) {
    if ((h[i][0] == 0 && h[i][1] == 0 && h[i][2] == 0) ||
        (h[0][i] == 0 && h[1][i] == 0 && h[2][i] == 0)) {
      return 0;
    }
  }
  rgsafemath::ExactAccumulator<3> det;
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3, k = (i + 2) % 3;
    det.addTripleProduct(h[0][i], h[1][j], h[2][k]);
    det.addTripleProduct(-h[0][i], h[1][k], h[2][j]);
  }
  return packedSign(det);
}

// A certified nonzero dot has the exact sign. With factors at least
// 2^-480 in magnitude, each product is a multiple of 2^-1064 and even
// a rounded zero settles the sign. Smaller terms need the full sum.
inline int exactDotSign(const double *a, const double *b, std::size_t n) noexcept {
  double rounded;
  if (rgsafemath::portable::try_certified_dot(a, b, n, rounded)) {
    if (rounded != 0.0) {
      return rounded < 0.0 ? -1 : 1;
    }
    bool tie = true;
    for (std::size_t k = 0; k < n && tie; ++k) {
      tie = a[k] == 0.0 || b[k] == 0.0 ||
            (std::abs(a[k]) >= 0x1p-480 && std::abs(b[k]) >= 0x1p-480);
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
