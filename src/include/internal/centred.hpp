// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_CENTRED_HPP_
#define SEAMS_CENTRED_HPP_

//! @file centred.hpp
//! A series less its mean, for the sums of a variance or a line fit.

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include <rgsafemath.hpp>

namespace seams::rows {

//! The differences from the mean of a series that is not empty, and the mean.
inline std::pair<std::vector<double>, double> centred(const std::vector<double> &series) {
  const double mean =
      rgsafemath::sum_plain(series.data(), series.size()) / static_cast<double>(series.size());
  std::vector<double> apart(series.size());
  for (std::size_t i = 0; i < series.size(); ++i) {
    apart[i] = series[i] - mean;
  }
  return {std::move(apart), mean};
}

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
