// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numeric>
#include <vector>

namespace seams::rows {

// The shift counts are part of each report's seeded sequence.
template <unsigned A, unsigned B, unsigned C>
std::uint64_t xorshift(std::uint64_t &state) {
  state ^= state << A;
  state ^= state >> B;
  state ^= state << C;
  return state;
}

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
