// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_REAL_HARMONICS_HPP_
#define SEAMS_REAL_HARMONICS_HPP_

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include <rgsafemath.hpp>
#include <vec3.hpp>
#include <ylm_cartesian.hpp>

/*! \file real_harmonics.hpp
    \brief Real spherical harmonics from Cartesian directions.
*/

namespace seams::harmonics {

// Orthonormal real spherical harmonics of every degree up to lMax, in one
// pass and without angles. Degree l occupies l * l to l * l + 2 l: the zonal
// value, then sqrt(2) Re Y_lm and sqrt(2) Im Y_lm for each positive order. The
// dot product of two such rows is the Hermitian product over all orders.
class RealRows {
public:
  explicit RealRows(int lMax) : degrees_(static_cast<std::size_t>(lMax) + 1) {
    const auto entries = degrees_ * (degrees_ + 1) / 2;
    rise_.resize(entries);
    drop_.resize(entries);
    sector_.resize(degrees_);
    sector_[0] = 0.5 * std::numbers::inv_sqrtpi;
    for (std::size_t m = 1; m < degrees_; ++m) {
      const auto k = static_cast<double>(m);
      sector_[m] = rgsafemath::sqrt_inline((2.0 * k + 1.0) / (2.0 * k)) *
                   (m == 1 ? std::numbers::sqrt2 : 1.0);
    }
    for (std::size_t l = 1; l < degrees_; ++l) {
      const auto d = static_cast<double>(l);
      for (std::size_t m = 0; m < l; ++m) {
        const auto k = static_cast<double>(m);
        const double span = (d - k) * (d + k);
        const double below = (d - 1.0 - k) * (d - 1.0 + k);
        rise_[at(l, m)] = rgsafemath::sqrt_inline((4.0 * d * d - 1.0) / span);
        drop_[at(l, m)] =
            l < 2 ? 0.0
                  : rgsafemath::sqrt_inline((2.0 * d + 1.0) * below / ((2.0 * d - 3.0) * span));
      }
    }
  }

  // (x, y, z) is a unit vector and row holds (lMax + 1)^2 values.
  void operator()(double x, double y, double z, double *row) const {
    // A compiler may not fuse a product into a sum here, because the lanes of
    // the batch below do not.
    const auto times = [](double a, double b) { return rgsafemath::rounded_inline(a * b); };
    double re = sector_[0];
    double im = 0.0;
    for (std::size_t m = 0; m < degrees_; ++m) {
      if (m > 0) {
        const double next = sector_[m] * (times(re, x) - times(im, y));
        im = sector_[m] * (times(re, y) + times(im, x));
        re = next;
      }
      const std::size_t real = m == 0 ? 0 : 2 * m - 1;
      double lowRe = 0.0, lowIm = 0.0;
      double midRe = re, midIm = im;
      row[m * m + real] = re;
      if (m > 0)
        row[m * m + real + 1] = im;
      for (std::size_t l = m + 1; l < degrees_; ++l) {
        const double rise = rise_[at(l, m)] * z;
        const double drop = drop_[at(l, m)];
        const double topRe = times(rise, midRe) - times(drop, lowRe);
        const double topIm = times(rise, midIm) - times(drop, lowIm);
        row[l * l + real] = topRe;
        if (m > 0)
          row[l * l + real + 1] = topIm;
        lowRe = midRe;
        lowIm = midIm;
        midRe = topRe;
        midIm = topIm;
      }
    }
  }

  // One such row for each of n unit vectors, with the same bits.
  void operator()(const double *x, const double *y, const double *z, std::size_t n,
                  std::vector<double> &scratch, double *rows) const;

private:
  static std::size_t at(std::size_t l, std::size_t m) { return l * (l + 1) / 2 + m; }

  std::size_t degrees_;
  std::vector<double> rise_, drop_, sector_;
};

// One degree of the same basis up to signs and order. Degrees 3, 4 and 6 take
// the closed forms of ylm_cartesian.hpp.
class RealRow {
public:
  explicit RealRow(int l)
      : l_(l), rows_(closed(l) ? 0 : l), scratch_(closed(l) ? 0 : square(l + 1)) {}

  // Write the 2 l + 1 values of the displacement d. False for a zero one.
  bool operator()(const std::array<double, 3> &d, double *row) {
    const auto l = static_cast<std::size_t>(l_);
    if (closed(l_)) {
      std::array<double, 13> re;
      std::array<double, 13> im;
      if (!ylm::ylmReal(l_, d[0], d[1], d[2], re.data(), im.data())) {
        return false;
      }
      row[0] = re[l];
      for (std::size_t m = 1; m <= l; ++m) {
        row[2 * m - 1] = std::numbers::sqrt2 * re[l + m];
        row[2 * m] = std::numbers::sqrt2 * im[l + m];
      }
      return true;
    }
    const double r = vec3::norm(d);
    if (!(r > 0.0)) {
      return false;
    }
    rows_(d[0] / r, d[1] / r, d[2] / r, scratch_.data());
    for (std::size_t m = 0; m < 2 * l + 1; ++m) {
      row[m] = scratch_[l * l + m];
    }
    return true;
  }

private:
  static bool closed(int l) { return l == 3 || l == 4 || l == 6; }
  static std::size_t square(int n) {
    return static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
  }

  int l_;
  RealRows rows_;
  std::vector<double> scratch_;
};

// The values of sph::spheriHarmo for every degree up to lMax, bit for bit, with
// the angles, their sines and the phases taken once. Degree l occupies l * l
// to l * l + 2 l: Re Y_l0, then Re Y_lm and Im Y_lm for each positive order.
class AngleRows {
public:
  explicit AngleRows(int lMax);

  void operator()(const std::array<double, 3> &d, double *row) const;

private:
  int lMax_;
  std::vector<double> norm_;
};

} // namespace seams::harmonics

#endif // SEAMS_REAL_HARMONICS_HPP_
