#pragma once

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace primitive {

// The histogram and per-atom counts use int at the public API boundary.
// Refuse a count that cannot be represented before doing the addition.
inline void addRingCount(int &count, std::int64_t increment = 1) {
  if (count < 0 || increment < 0 ||
      increment > static_cast<std::int64_t>(std::numeric_limits<int>::max()) -
                      count) [[unlikely]] {
    throw std::overflow_error("primitive ring count exceeds int range");
  }
  count += static_cast<int>(increment);
}

} // namespace primitive

// Counts for a dense crystal: more than 128 atoms, at most 1024, degree at
// least 80, rings through length 6, and no bond that is also a gap. Returns
// false when that decomposition does not apply.
bool denseCrystalRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                            const std::vector<double> &wcol, int maxRing, std::vector<double> &out);

long double joinPentagonSum(int n, const std::vector<int> &off, const std::vector<int> &col,
                            const std::vector<double> &wcol);

