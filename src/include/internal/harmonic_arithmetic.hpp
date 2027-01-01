// SPDX-License-Identifier: MIT
#pragma once

#include <ozaki.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <memory>

#include <rgsafemath_geometry.hpp>

namespace seams::harmonics {

// Smallest frame whose l = 3 bonds go to the thread team. One thread needs
// about as long for it as for 16384 atoms in FP64 with the left sum, so the
// team saves the same time in every arithmetic and a wait for a busy core
// weighs the same. Per atom dot2 and repro take twice as long as FP64,
// ozaki-ii six times and ozaki-i eleven times. Another sum than left takes
// about 1.6 times as long in FP64.
inline int bondTeamAtoms(product::Mode mode, product::Reduction sum) {
  switch (mode) {
  case product::Mode::OzakiI:
    return 1024;
  case product::Mode::OzakiII:
    return 2048;
  case product::Mode::Dot2:
  case product::Mode::Repro:
    return 8192;
  case product::Mode::Fp64:
    break;
  }
  return sum == product::Reduction::Left ? 16384 : 8192;
}

// The atoms at the far ends of the bonds of a frame, slots for each atom, and
// how many of them are bonds.
struct ShellEnds {
  const int *atom;
  const int *kept;
  int slots;
};

// Where the correlations of a block of atoms go, with the class of each bond as
// the number of its molSys::bond_type: bond s of atom i at s * stride + i - begin,
// with room for whole packs. Null columns keep neither.
struct SavedColumns {
  double *value = nullptr;
  double *kind = nullptr;
  int stride = 0;
};

// Capture the arithmetic once per parallel pass. Harmonics are interleaved
// real and imaginary components, with one row per bond or per atom.
struct Arithmetic {
  const product::Mode mode = product::mode();
  const product::Reduction sum = product::reduction();

  bool plain() const {
    return mode == product::Mode::Fp64 && sum == product::Reduction::Left;
  }

  double power(const double *row, int width) const {
    return product::realDotValue(row, row, width, mode);
  }

  double complexPower(const double *row, int width) const {
    if (!plain()) return power(row, width);
    double total = 0.0;
    for (int c = 0; c < width; c += 2) {
      total += rgsafemath::geometry::squared2(row[c], row[c + 1]);
    }
    return total;
  }

  template <int Capacity = std::numeric_limits<int>::max(), class Row>
  void mean(double *dst, int width, int count, Row row) const {
    if (count == 0) {
      std::fill_n(dst, width, 0.0);
      return;
    }
    const double inv = 1.0 / count;
    if (sum == product::Reduction::Left) {
      std::copy_n(row(0), width, dst);
      for (int k = 1; k < count; ++k) {
        const double *other = row(k);
        for (int c = 0; c < width; ++c) dst[c] += other[c];
      }
      for (int c = 0; c < width; ++c) dst[c] *= inv;
      return;
    }
    // Four nearest neighbours, with or without the central atom.
    // Keep adjacent pairs together and reduce all channels in one pass.
    if (sum == product::Reduction::Pairwise &&
        (count == 4 || (Capacity >= 5 && count == 5))) {
      const double *a = row(0), *b = row(1), *c = row(2), *d = row(3);
      if (count == 4) {
        for (int j = 0; j < width; ++j)
          dst[j] = ((a[j] + b[j]) + (c[j] + d[j])) * inv;
      } else if constexpr (Capacity >= 5) {
        const double *e = row(4);
        for (int j = 0; j < width; ++j)
          dst[j] = (((a[j] + b[j]) + (c[j] + d[j])) + e[j]) * inv;
      }
      return;
    }
    double local[64];
    std::unique_ptr<double[]> overflow;
    if (count > 64) overflow.reset(new double[static_cast<std::size_t>(count)]);
    double *terms = overflow ? overflow.get() : local;
    for (int c = 0; c < width; ++c) {
      for (int k = 0; k < count; ++k) terms[k] = row(k)[c];
      dst[c] = product::reduce(terms, count, sum) * inv;
    }
  }

  // Over the row of atom i and the rows that cols names. A row starts stride
  // numbers after the one before it.
  void neighbourMean(double *dst, int width, const double *qlm, int stride, int i,
                     const int *cols, int begin, int end) const {
    mean(dst, width, end - begin + 1, [&](int k) {
      const auto j = static_cast<std::size_t>(k == 0 ? i : cols[begin + k - 1]);
      return qlm + j * static_cast<std::size_t>(stride);
    });
  }
};

// A SIMD batch may end mid-shell. Store separate terms across batches for
// compensated, pairwise and reproducible sums. The left fold streams into
// the caller's zeroed row. Each bond supplies real and imaginary arrays.
class BondSum {
public:
  BondSum(double *dst, int width, int capacity, product::Reduction sum)
      : dst_(dst), width_(static_cast<std::size_t>(width)),
        stride_(static_cast<std::size_t>(capacity)), sum_(sum) {
    if (sum_ != product::Reduction::Left) {
      const auto size = stride_ * width_;
      if (size > 16 * 26) overflow_.reset(new double[size]);
      terms_ = overflow_ ? overflow_.get() : local_;
    }
  }

  void add(const double *re, const double *im) {
    if (terms_) {
      double *column = terms_ + count_;
      for (std::size_t c = 0; c < width_; c += 2) {
        column[c * stride_] = re[c / 2];
        column[(c + 1) * stride_] = im[c / 2];
      }
    } else {
      for (std::size_t c = 0; c < width_; c += 2) {
        dst_[c] += re[c / 2];
        dst_[c + 1] += im[c / 2];
      }
    }
    ++count_;
  }

  void finish() {
    if (count_ == 0) return;
    const double inv = 1.0 / count_;
    if (terms_) {
      for (std::size_t c = 0; c < width_; ++c) {
        dst_[c] = product::reduce(terms_ + c * stride_, count_, sum_) * inv;
      }
    } else {
      for (std::size_t c = 0; c < width_; ++c) dst_[c] *= inv;
    }
  }

private:
  double *dst_;
  std::size_t width_;
  std::size_t stride_;
  product::Reduction sum_;
  int count_ = 0;
  double local_[16 * 26];
  std::unique_ptr<double[]> overflow_;
  double *terms_ = nullptr;
};
} // namespace seams::harmonics
