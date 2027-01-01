// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_CENTRED_HPP_
#define SEAMS_CENTRED_HPP_

//! @file centred.hpp
//! A series less its mean, for the sums of a variance or a line fit.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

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
    // Positive binary64 bit patterns sort by magnitude. An integer maximum
    // allows a vector reduction without reassociating floating point sums.
    std::uint64_t peak = 0;
    for (std::size_t i = 0; i < n; ++i) {
      peak = std::max(peak, std::bit_cast<std::uint64_t>(std::abs(values[i])));
    }
    exponent_ = fitExponent(std::bit_cast<double>(peak));
    if (exponent_ != 0) {
      scaled_.reserve(n);
      for (std::size_t i = 0; i < n; ++i) {
        scaled_.push_back(rgsafemath::ldexp_inline(values[i], -exponent_));
      }
    }
  }

  const double *data() const { return scaled_.empty() ? values_ : scaled_.data(); }
  int exponent() const { return exponent_; }
  double restore(double v) const { return rgsafemath::ldexp_inline(v, exponent_); }

private:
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

  // The residuals replace the second row once the line is known.
  double residualSquares(double slope) {
    double *dx = data();
    double *dy = dx + n_;
    for (std::size_t i = 0; i < n_; ++i) {
      dy[i] -= slope * dx[i];
    }
    return yy();
  }

  Origin x{}, y{};

private:
  double *data() { return spill_.empty() ? local_.data() : spill_.data(); }
  double dot(const double *a, const double *b) const {
    return n_ <= 32 ? rgsafemath::dot_plain(a, b, n_) : rgsafemath::dot2(a, b, n_);
  }

  std::array<double, 512> local_;
  std::vector<double> spill_;
  std::size_t n_ = 0;
};

} // namespace seams::rows

#endif // SEAMS_CENTRED_HPP_
