// SPDX-License-Identifier: MIT
#ifndef SEAMS_MAX_ABS_HPP_
#define SEAMS_MAX_ABS_HPP_

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

namespace seams {

// Positive binary64 encodings sort by magnitude, with infinities and NaNs
// above the largest finite input. An integer maximum can reduce across lanes
// without adding the values or reassociating floating-point operations.
class MaxAbs {
public:
  void add(double x) {
    peak_ = std::max(peak_, std::bit_cast<std::uint64_t>(std::abs(x)));
  }
  double value() const {
    constexpr auto infinity =
        std::bit_cast<std::uint64_t>(std::numeric_limits<double>::infinity());
    return std::bit_cast<double>(std::min(peak_, infinity));
  }

private:
  std::uint64_t peak_ = 0;
};

} // namespace seams

#endif // SEAMS_MAX_ABS_HPP_
