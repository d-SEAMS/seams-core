// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

// generic.cpp compiles these loops for each width supported by rgsafemath.
namespace gen::RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Bit k % 64 of word k / 64 tells whether square k is at most reach. Returns how many
// are. A whole pack after the last square can be read.
static inline std::size_t markWithin(const double *square, std::size_t n, double reach,
                                     std::uint64_t *word) {
  const Pack limit(reach);
  std::size_t found = 0;
  for (std::size_t from = 0; from < n; from += 64) {
    const int size = static_cast<int>(std::min<std::size_t>(64, n - from));
    std::uint64_t set = 0;
    for (int k = 0; k < size; k += Pack::width) {
      set |= static_cast<std::uint64_t>(bits(Pack::load(square + from + k) <= limit)) << k;
    }
    word[from / 64] = set;
    found += static_cast<std::size_t>(std::popcount(set));
  }
  return found;
}

// Place k of the eights takes square k and `number` where that square is less. The squares
// go on to a multiple of eight.
static inline void takeLess(const double *square, std::size_t n, double number, LeastEight *eight) {
  const Pack here(number);
  for (std::size_t from = 0; from < n; from += 8, ++eight) {
    for (int k = 0; k < 8; k += Pack::width) {
      const Pack found = Pack::load(square + from + k), before = Pack::load(eight->square + k);
      const Mask less = found < before;
      select(less, found, before).store(eight->square + k);
      select(less, here, Pack::load(eight->number + k)).store(eight->number + k);
    }
  }
}

} // namespace gen::RGSAFEMATH_LANES_NAME
