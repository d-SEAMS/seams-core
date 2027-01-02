// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Weighted sums of rows over the lanes of rgsafemath. structure_desc.cpp
// compiles this file once for each set of lanes.

namespace chill {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Adds weight(j, n) times row j to sum n, in the order of the rows. Each
// product is rounded before its sum on every width.
static inline void addWeightedRows(std::size_t count, std::size_t sums, std::size_t length,
                                   const double *weights, const double *rows, double *out) {
  constexpr std::size_t wide = Pack::width;
  for (std::size_t j = 0; j < count; ++j) {
    const double *from = rows + j * length;
    for (std::size_t n = 0; n < sums; ++n) {
      const Pack weight(weights[j * sums + n]);
      double *to = out + n * length;
      std::size_t k = 0;
      for (; k + wide <= length; k += wide) {
        (Pack::load(to + k) + weight * Pack::load(from + k)).store(to + k);
      }
      if (k < length) {
        const int left = static_cast<int>(length - k);
        store_first(load_first(to + k, left, 0.0) + weight * load_first(from + k, left, 0.0),
                    to + k, left);
      }
    }
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace chill
