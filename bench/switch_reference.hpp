// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <cmath>

namespace dseams_test {

// In the derivative of (1 - x^n) / (1 - x^m), both
// numerator and denominator contain (1 - x)^2. Cancel it symbolically
// and evaluate the remaining positive coefficients. This avoids
// subtracting large, nearly equal terms when long double is binary64.
inline long double switchDerivative(int n, int m, long double x) {
  if (m == 2 * n) {
    const long double p = std::pow(x, n);
    return -n * p / (x * (1 + p) * (1 + p));
  }
  long double numerator = 0, denominator = 1;
  for (int i = m - 2; i >= 0; --i) {
    const int coefficient = i < m - n ? n * (i + 1) : (m - n) * (m - 1 - i);
    numerator = x * numerator + coefficient;
    denominator = x * denominator + 1;
  }
  return -(numerator / denominator) * (std::pow(x, n - 1) / denominator);
}

} // namespace dseams_test
