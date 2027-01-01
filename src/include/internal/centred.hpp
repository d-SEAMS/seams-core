// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_CENTRED_HPP_
#define SEAMS_CENTRED_HPP_

//! @file centred.hpp
//! A series less its mean, for the sums of a variance or a line fit.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

#include <compiler_compat.hpp>
#include <max_abs.hpp>
#include <rgsafemath.hpp>

namespace seams::rows {

// Leave room for a difference, its square and the sum of the squares.
inline int fitExponent(double peak) {
  return (peak > 0x1p400 || (peak > 0.0 && peak < 0x1p-400))
             ? rgsafemath::frexp_exponent_inline(peak)
             : 0;
}

// Scale once before taking differences. This also covers opposite finite
// endpoints whose difference overflows. Ordinary series borrow the input.
class ScaledSeries {
public:
  ScaledSeries(const double *values, std::size_t n) : values_(values) {
    MaxAbs peak;
    for (std::size_t i = 0; i < n; ++i) {
      peak.add(values[i]);
    }
    prepare(n, peak);
  }

  static auto pair(const double *a, const double *b, std::size_t n) {
    MaxAbs x, y;
    for (std::size_t i = 0; i < n; ++i) {
      x.add(a[i]);
      y.add(b[i]);
    }
    return std::pair{ScaledSeries(a, n, x), ScaledSeries(b, n, y)};
  }

  const double *data() const { return scaled_.empty() ? values_ : scaled_.data(); }
  int exponent() const { return exponent_; }
  double restore(double v) const { return rgsafemath::ldexp_inline(v, exponent_); }

private:
  ScaledSeries(const double *values, std::size_t n, MaxAbs peak) : values_(values) {
    prepare(n, peak);
  }

  void prepare(std::size_t n, MaxAbs peak) {
    exponent_ = fitExponent(peak.value());
    if (exponent_ != 0) {
      scale(n);
    }
  }

  SEAMS_NOINLINE void scale(std::size_t n) {
    scaled_.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      scaled_.push_back(rgsafemath::ldexp_inline(values_[i], -exponent_));
    }
  }

  const double *values_;
  std::vector<double> scaled_;
  int exponent_;
};

// Divide a running compensated sum without rounding it to one part first.
// A group with no observations contributes zero to the report.
inline double mean(const rgsafemath::Sum2 &total, std::size_t n) {
  if (n == 0) {
    return 0.0;
  }
  if (total.raw_comp() == 0.0) {
    return total.raw_sum() / static_cast<double>(n);
  }
  const double parts[] = {total.raw_sum(), total.raw_comp()};
  return rgsafemath::mean2_by(parts, 2, static_cast<double>(n));
}

// Accumulate only observations selected by the caller. The same count
// supplies both the divisor and the population reported for that group.
class RunningMean {
public:
  void add(double x) {
    sum_.add(x);
    ++count_;
  }
  int size() const { return count_; }
  double value() const;

private:
  rgsafemath::Sum2 sum_;
  int count_ = 0;
};

// Keep the first observation separate from the mean of the differences.
// At a large time origin the fractional part of the mean can be smaller
// than one representable step of the clock.
struct Origin {
  double first;
  double shift;
};

class FitRows {
public:
  explicit FitRows(std::size_t capacity)
      : spill_(capacity > local_.size() / 2 ? 2 * capacity : 0) {}

  // Read each pair once, including when the caller samples it at random.
  template <class Read> void centre(std::size_t n, Read read) {
    n_ = n;
    double *dx = data();
    double *dy = dx + n;
    const auto first = read(0);
    dx[0] = dy[0] = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    for (std::size_t i = 1; i < n; ++i) {
      const auto point = read(i);
      dx[i] = point.first - first.first;
      dy[i] = point.second - first.second;
      sx += dx[i];
      sy += dy[i];
    }
    x = {first.first, sx / static_cast<double>(n)};
    y = {first.second, sy / static_cast<double>(n)};
    for (std::size_t i = 0; i < n; ++i) {
      dx[i] -= x.shift;
      dy[i] -= y.shift;
    }
  }

  void centre(const double *a, const double *b, std::size_t n) {
    centre(n, [&](std::size_t i) { return std::pair{a[i], b[i]}; });
  }

  double xx() { return dot(data(), data()); }
  double xy() { return dot(data(), data() + n_); }
  double yy() { return dot(data() + n_, data() + n_); }

  // Pair the endpoints of a symmetric clock. The mean position drops
  // out of each pair, even if its low bits do not fit in a double.
  // Keep the half tick separate from a large absolute timestamp.
  std::pair<double, double> line(const double *a, const double *b, std::size_t n) {
    n_ = n;
    const auto m = n / 2;
    double *weights = data();
    double *gaps = weights + m;
    const double half = 0.5 * (a[n - 1] - a[0]);
    double sy = 0.0;
    double squares = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
      const auto j = n - 1 - i;
      const double left = (a[i] - a[0]) - half;
      if ((a[j] - a[0]) - half != -left) {
        return irregular(a, b, n);
      }
      weights[i] = left;
      gaps[i] = b[i] - b[j];
      sy += (b[i] - b[0]) + (b[j] - b[0]);
      squares += rgsafemath::rounded_inline(left * left);
    }
    if (n % 2 != 0) {
      if (a[m] - a[0] != half) {
        return irregular(a, b, n);
      }
      sy += b[m] - b[0];
    }
    x = {a[0], half};
    y = {b[0], sy / static_cast<double>(n)};
    const double den = n <= plainLimit ? squares : rgsafemath_dot2(weights, weights, m);
    return {2.0 * den, rgsafemath::dot2(weights, gaps, m)};
  }

  double residualSquares(const double *a, const double *b, double slope) {
    const auto residual = [&](std::size_t i) {
      return ((b[i] - y.first) - y.shift) - slope * ((a[i] - x.first) - x.shift);
    };
    if (n_ <= plainLimit) {
      double total = 0.0;
      for (std::size_t i = 0; i < n_; ++i) {
        const double d = residual(i);
        total += rgsafemath::rounded_inline(d * d);
      }
      return total;
    }
    double *d = data();
    for (std::size_t i = 0; i < n_; ++i) {
      d[i] = residual(i);
    }
    return rgsafemath_dot2(d, d, n_);
  }

  Origin x{}, y{};

private:
  SEAMS_NOINLINE std::pair<double, double> irregular(const double *a, const double *b,
                                                     std::size_t n) {
    centre(a, b, n);
    const double den = xx();
    const double num = rgsafemath::dot2(data(), data() + n, n);
    // Resolve a cross product at the rounding scale on the original
    // samples. Subtracting the two rounded means can hide cancellation.
    const double rounding = static_cast<double>(n) * std::numeric_limits<double>::epsilon();
    if (den > 0.0 && std::abs(num) <= rounding * rgsafemath::sqrt_inline(den) *
                                        rgsafemath::sqrt_inline(yy())) {
      rgsafemath_pebay_cov_t cov{};
      if (rgsafemath_pebay_cov_stats(a, b, n, &cov) == 0) {
        return {cov.m2_x, cov.c_xy};
      }
    }
    return {den, num};
  }

  static constexpr std::size_t plainLimit = 32;
  double *data() { return spill_.empty() ? local_.data() : spill_.data(); }
  double dot(const double *a, const double *b) const {
    return n_ <= plainLimit ? rgsafemath::dot_plain(a, b, n_) : rgsafemath_dot2(a, b, n_);
  }

  std::array<double, 512> local_;
  std::vector<double> spill_;
  std::size_t n_ = 0;
};

} // namespace seams::rows

#endif // SEAMS_CENTRED_HPP_
