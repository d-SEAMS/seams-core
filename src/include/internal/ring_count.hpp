#pragma once

#include <cstdint>
#include <limits>
#include <stdexcept>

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
