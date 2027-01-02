// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#pragma once

#include <delta_row.hpp>
#include <harmonic_arithmetic.hpp>
#include <rgsafemath_scalar.hpp>
#include <ylm_batch.hpp>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <numbers>
#include <vector>

namespace seams::harmonics {

// The mean harmonics of degree three, four or six over the bonds of one atom,
// in any arithmetic. The bonds go through the lanes eight at a time.
class BondRow {
public:
  // row takes the first width numbers of the parts m = -l to l, real and
  // imaginary in turn. capacity is the most bonds that add gets.
  BondRow(int degree, double *row, int width, int capacity, product::Reduction sum)
      : degree_(degree), parts_(2 * degree + 1), sum_(row, width, capacity, sum) {
    std::fill_n(row, width, 0.0);
  }

  void add(double x, double y, double z) {
    x_[filled_] = x;
    y_[filled_] = y;
    z_[filled_] = z;
    if (++filled_ == 8) {
      flush();
    }
  }

  // A row without a bond stays zero.
  void finish() {
    flush();
    sum_.finish();
  }

private:
  void flush() {
    if (filled_ == 0) {
      return;
    }
    double re[8 * 13], im[8 * 13];
    ylm::ylmBatch(degree_, x_, y_, z_, filled_, re, im);
    for (int bond = 0; bond < filled_; ++bond) {
      sum_.add(re + bond * parts_, im + bond * parts_);
    }
    filled_ = 0;
  }

  int degree_;
  int parts_;
  BondSum sum_;
  double x_[8], y_[8], z_[8];
  int filled_ = 0;
};

// The rows of harmonics of a frame. Each row starts on a line of the cache.
class OrderRows {
public:
  // Room for so many atoms, without a number in it. The threads that write a
  // row are the first to touch it.
  double *reserve(std::size_t atoms, int stride) {
    const std::size_t lines = atoms * static_cast<std::size_t>(stride) / Line::numbers;
    if (lines > size_) {
      lines_.reset(new Line[lines]);
      size_ = lines;
    }
    return lines_[0].part;
  }

private:
  struct alignas(64) Line {
    static constexpr std::size_t numbers = 8;
    double part[numbers];
  };
  std::unique_ptr<Line[]> lines_;
  std::size_t size_ = 0;
};

// The order of degree three, four or six of each atom of a frame, and of its
// mean over the neighbours. Plain arithmetic takes several atoms side by side on
// the lanes, in the steps of BondRow, Arithmetic::neighbourMean and
// Arithmetic::complexPower.
class FrameOrder {
public:
  // own takes the order of each atom. Plain rows hold the parts m = -l to 0. One
  // with m > 0 is the conjugate of its partner up to the sign, so it adds the
  // same square. An invariant of the row needs all parts, and so does another
  // product.
  FrameOrder(int degree, bool allParts, double *own)
      : degree_(degree), half_(math_.plain() && !allParts),
        width_(2 * (half_ ? degree + 1 : 2 * degree + 1)),
        stride_((width_ + wide - 1) / wide * wide),
        prefactor_(4.0 * std::numbers::pi / (2.0 * degree + 1.0)), own_(own) {}

  // Keeps the mean harmonics of each atom, for average and row.
  void keep(OrderRows &storage, std::size_t atoms) { rows_ = storage.reserve(atoms, stride_); }

  const double *row(std::size_t atom) const {
    return rows_ + atom * static_cast<std::size_t>(stride_);
  }

  // All of them, and the numbers from one atom to the next.
  double *rows() const { return rows_; }
  int stride() const { return stride_; }

  // Atoms begin to end, from the columns of their bonds. The rows of the atoms
  // end at offsets there, and the columns have eight numbers to spare.
  void read(int begin, int end, const gen::BondColumns &bonds, const int *offsets) const {
    const auto start = static_cast<std::ptrdiff_t>(begin) * stride_;
    double *const rows = rows_ == nullptr ? nullptr : rows_ + start;
    double *const order = own_ + begin;
    if (math_.plain()) {
      ylm::ylmOrders(degree_, half_, bonds.x, bonds.y, bonds.z, offsets, end - begin, prefactor_,
                     rows, stride_, order);
      return;
    }
    for (int a = 0; a < end - begin; ++a) {
      double own[2 * 13];
      double *const mean = rows == nullptr ? own : rows + static_cast<std::ptrdiff_t>(a) * stride_;
      const int first = offsets[a] - offsets[0], last = offsets[a + 1] - offsets[0];
      BondRow sum(degree_, mean, width_, last - first, math_.sum);
      for (int k = first; k < last; ++k) {
        if (bonds.square[k] > 0.0) {
          sum.add(bonds.x[k], bonds.y[k], bonds.z[k]);
        }
      }
      sum.finish();
      order[a] = rgsafemath::sqrt_inline(prefactor_ * math_.power(mean, width_));
    }
  }

  // The orders of the means over the row of an atom and the rows of its
  // neighbours in a list, for atoms begin to end.
  void average(int begin, int end, const std::vector<int> &offsets, const std::vector<int> &cols,
               double *order) const {
    if (math_.plain()) {
      ylm::ylmAverages(degree_, half_, rows_, stride_, offsets.data(), cols.data(), begin, end,
                       prefactor_, order + begin);
      return;
    }
    for (int i = begin; i < end; ++i) {
      const auto at = static_cast<std::size_t>(i);
      double mean[2 * 13];
      math_.neighbourMean(mean, width_, rows_, stride_, i, cols.data(), offsets[at],
                          offsets[at + 1]);
      order[i] = rgsafemath::sqrt_inline(prefactor_ * math_.power(mean, width_));
    }
  }

  // The mean correlation between the row of each atom and the rows of its
  // neighbours, for atoms begin to end. Atom i has its neighbours in the first
  // kept[i] of its slots of ends, and the other slots name some atom.
  void correlate(int begin, int end, const int *ends, const int *kept, int slots,
                 double *mean) const {
    if (math_.plain()) {
      ylm::ylmCorrelations(degree_, half_, rows_, stride_, ends, kept, slots, begin, end,
                           mean + begin);
      return;
    }
    const auto inner = [this](const double *a, const double *b) {
      return product::realDotValue(a, b, width_, math_.mode);
    };
    std::vector<double> found(static_cast<std::size_t>(slots));
    for (int i = begin; i < end; ++i) {
      const double *const own = row(static_cast<std::size_t>(i));
      const double square = inner(own, own);
      for (int s = 0; s < kept[i]; ++s) {
        const int j = ends[static_cast<std::ptrdiff_t>(i) * slots + s];
        const double *const other = row(static_cast<std::size_t>(j));
        const double squares = square * inner(other, other);
        found[static_cast<std::size_t>(s)] =
            squares > 0.0 ? inner(own, other) / rgsafemath::sqrt_inline(squares) : 0.0;
      }
      mean[i] = kept[i] > 0 ? product::mean(found.data(), kept[i], math_.sum) : 0.0;
    }
  }

private:
  // The widest lanes.
  static constexpr int wide = 8;

  Arithmetic math_;
  int degree_;
  bool half_;
  // Numbers in the row of an atom, and from one row to the next.
  int width_, stride_;
  double prefactor_;
  double *own_;
  double *rows_ = nullptr;
};

} // namespace seams::harmonics
