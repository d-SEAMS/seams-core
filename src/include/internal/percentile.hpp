// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <vector>

namespace seams::rows {

// Each report has its own xorshift sequence. Draw from a nonempty
// sample with the same indices as state % n, with one division per run.
template <unsigned A, unsigned B, unsigned C> class Draws {
public:
  Draws(std::uint64_t seed, std::size_t n)
      : state_(seed == 0 ? 1 : seed), n_(n),
        reciprocal_(std::numeric_limits<std::uint64_t>::max() / n) {}

  std::size_t operator()() {
    state_ ^= state_ << A;
    state_ ^= state_ >> B;
    state_ ^= state_ << C;
    // The reciprocal is at most one below 2^64 / n. The high word
    // therefore gives the quotient or one less, even for powers of two.
    const auto q = static_cast<std::uint64_t>((static_cast<__uint128_t>(state_) * reciprocal_) >> 64);
    const auto r = state_ - q * n_;
    return static_cast<std::size_t>(r < n_ ? r : r - n_);
  }

private:
  std::uint64_t state_, n_, reciprocal_;
};

using MeanDraws = Draws<13, 7, 17>;
using SlopeDraws = Draws<7, 9, 8>;

// Type 7 interpolates two adjacent order statistics. Partition at the
// inner one so that the search for its neighbour scans the shorter tail.
template <class T, class Value = std::identity>
double quantile7(std::vector<T> &values, double q, Value value = {}) {
  const double pos = q * static_cast<double>(values.size() - 1);
  const auto lo = static_cast<std::ptrdiff_t>(pos);
  const double frac = pos - static_cast<double>(lo);
  auto pivot = values.begin() + lo;
  if (frac == 0.0) {
    std::nth_element(values.begin(), pivot, values.end());
    return value(*pivot);
  }
  // Round the upper contribution first. Otherwise contraction can
  // choose opposite products for ranked totals and sorted means.
  const auto interpolate = [frac](double lower, double upper) {
    if (frac == 0.5) {
      return std::midpoint(lower, upper);
    }
    const volatile double upperPart = frac * upper;
    return (1.0 - frac) * lower + upperPart;
  };
  if (q < 0.5) {
    ++pivot;
    std::nth_element(values.begin(), pivot, values.end());
    return interpolate(value(*std::max_element(values.begin(), pivot)), value(*pivot));
  }
  std::nth_element(values.begin(), pivot, values.end());
  return interpolate(value(*pivot), value(*std::min_element(pivot + 1, values.end())));
}

inline double median(std::vector<double> &values) {
  return values.empty() ? 0.0 : quantile7(values, 0.5);
}

} // namespace seams::rows
