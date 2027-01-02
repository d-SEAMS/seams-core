// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_IMAGE_ROW_HPP_
#define SEAMS_IMAGE_ROW_HPP_

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include <citations_registry.hpp>
#include <delta_row.hpp>
#include <generic.hpp>
#include <vec3.hpp>

/*! \file image_row.hpp
    \brief Squared minimum-image distances from one point to many sites of a
    frame, in one call, and the sites within reach.
*/

namespace gen {

// Bit k % 64 of word k / 64 tells whether square k of n is at most reach. Returns how many
// are. Seven doubles after the last square can be read.
std::size_t markWithin(const double *square, std::size_t n, double reach, std::uint64_t *word);

// The least squares of eight places side by side, each with a number.
struct LeastEight {
  double square[8], number[8];

  static constexpr LeastEight none() {
    LeastEight eight{};
    for (int k = 0; k < 8; ++k) {
      eight.square[k] = std::numeric_limits<double>::infinity();
      eight.number[k] = -1.0;
    }
    return eight;
  }
};

// Place k of the eights takes square k of n and `number` where that square is less. Seven
// doubles after the last square can be read.
void takeLess(const double *square, std::size_t n, double number, LeastEight *eight);

/** \brief The cell of a frame for rows of distances.
 *
 *  A row goes to the batch kernels of minimage, which compute on the lanes of
 *  rgsafemath. They return the fractional wrap, which is never shorter than
 *  the nearest image. In a tilted cell the two agree inside the Smith ball,
 *  and past it neither is inside. A row that has to be exact past the ball
 *  takes those entries again by exactDelta, and a frame whose coordinates
 *  plainWrapCertifies refuses takes every entry that way.
 */
class ImageRow {
public:
  using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

  explicit ImageRow(const Cloud &cloud) : box_(makeFracBox(cloud)), span_(coordinateSpan(cloud)) {
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
#ifdef SEAMS_HAS_MINIMAGE
    batch_ = box_.ok && pointCloudCell(cloud, &cell_);
#endif
  }

  const FracBox &box() const { return box_; }
  double span() const { return span_; }

  //! The positions of the listed atoms, three to a site.
  static void pack(const Cloud &cloud, std::span<const int> sites, std::vector<double> &xyz) {
    xyz.resize(3 * sites.size());
    double *at = xyz.data();
    for (const int i : sites) {
      at = put(cloud.pts[static_cast<std::size_t>(i)], at);
    }
  }

  static std::vector<double> pack(const Cloud &cloud, const std::vector<int> &sites) {
    std::vector<double> xyz;
    pack(cloud, sites, xyz);
    return xyz;
  }

  static std::vector<double> pack(const Cloud &cloud) {
    std::vector<double> xyz(3 * cloud.pts.size());
    double *at = xyz.data();
    for (const auto &p : cloud.pts) {
      at = put(p, at);
    }
    return xyz;
  }

  /** \brief Write the squared distance from p to each of n sites.
   *
   *  An entry is the squared distance if that is at most reach. Another entry
   *  is a bound from above that also exceeds reach.
   *
   *  \return false, with out unspecified, for a box that is not a positive
   *  cell. The caller then takes periodicDistSq pair by pair.
   *  mic::RangeError when the nearest image is outside binary64.
   */
  bool squared(const double *p, const double *xyz, std::size_t n, double *out,
               double reach = std::numeric_limits<double>::infinity()) const {
    if (!box_.ok) {
      return false;
    }
    if (wrapped(p, xyz, n, out)) {
      if (!smithInside(box_, reach)) {
        tighten(p, xyz, n, out);
      }
      return true;
    }
    for (std::size_t k = 0; k < n; ++k) {
      out[k] = nearest(p, xyz + 3 * k);
    }
    return true;
  }

  //! Replace every entry of a row outside the Smith ball by the distance.
  void tighten(const double *p, const double *xyz, std::size_t n, double *out) const {
    if (!box_.triclinic) {
      return;
    }
    for (std::size_t k = 0; k < n; ++k) {
      if (!smithInside(box_, out[k])) {
        out[k] = nearest(p, xyz + 3 * k);
      }
    }
  }

  /** \brief The fractional wrap of each entry, whether or not it is nearest.
   *
   *  \return false where minimage or plainWrapCertifies refuses the frame.
   */
  bool wrapped([[maybe_unused]] const double *p, [[maybe_unused]] const double *xyz,
               [[maybe_unused]] std::size_t n, [[maybe_unused]] double *out) const {
#ifdef SEAMS_HAS_MINIMAGE
    const double span = std::max({span_, std::fabs(p[0]), std::fabs(p[1]), std::fabs(p[2])});
    return batch_ && plainWrapCertifies(box_, span) &&
           minimage_dist2_many(&cell_, p, xyz, n, out) == 0;
#else
    return false;
#endif
  }

  //! The squared distance of the nearest image, in any box.
  double nearest(const double *p, const double *q) const {
    return seams::vec3::squared(exactDelta(box_, p[0], p[1], p[2], q[0], q[1], q[2]));
  }

private:
  static double *put(const molSys::Point<double> &p, double *at) {
    at[0] = p.x;
    at[1] = p.y;
    at[2] = p.z;
    return at + 3;
  }

  FracBox box_;
  double span_ = 0.0;
#ifdef SEAMS_HAS_MINIMAGE
  mi_cell cell_{};
  bool batch_ = false;
#endif
};

/** \brief The squared distances from one point to the sites of a row.
 *
 *  One object serves many rows, so its memory is taken once. The search for the
 *  sites within reach compares on the lanes of rgsafemath. A square that is not a number
 *  is never within reach.
 */
class SquareRow {
public:
  //! The squares of n sites as ImageRow::squared gives them, in any box.
  void measure(const ImageRow &images, const double *p, const double *xyz, std::size_t n,
               double reach = std::numeric_limits<double>::infinity()) {
    size_ = n;
    squares_.resize(n + kSpare);
    std::fill_n(squares_.data() + n, kSpare, std::numeric_limits<double>::quiet_NaN());
    if (!images.squared(p, xyz, n, squares_.data(), reach)) {
      for (std::size_t k = 0; k < n; ++k) {
        squares_[k] = images.nearest(p, xyz + 3 * k);
      }
    }
  }

  std::span<double> squares() { return {squares_.data(), size_}; }
  std::span<const double> squares() const { return {squares_.data(), size_}; }

  //! Place k of the eights takes square k and `number` where that square is less.
  void takeLess(double number, std::vector<LeastEight> &eights) const {
    gen::takeLess(squares_.data(), size_, number, eights.data());
  }

  //! Marks the sites with a square of at most reach and returns how many there are.
  std::size_t mark(double reach) {
    marks_.resize((size_ + 63) / 64);
    return markWithin(squares_.data(), size_, reach, marks_.data());
  }

  //! Calls fn(k) for each site k that the last call of mark found, from first to last.
  template <class Fn> void eachMarked(Fn &&fn) const {
    for (std::size_t word = 0; word < marks_.size(); ++word) {
      for (std::uint64_t left = marks_[word]; left != 0; left &= left - 1) {
        fn(64 * word + static_cast<std::size_t>(std::countr_zero(left)));
      }
    }
  }

private:
  // The places after the last one that the lanes can read.
  static constexpr std::size_t kSpare = 7;

  std::size_t size_ = 0;
  std::vector<double> squares_;
  std::vector<std::uint64_t> marks_;
};

} // namespace gen

#endif // SEAMS_IMAGE_ROW_HPP_
