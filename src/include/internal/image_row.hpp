// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_IMAGE_ROW_HPP_
#define SEAMS_IMAGE_ROW_HPP_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <citations_registry.hpp>
#include <generic.hpp>
#include <vec3.hpp>

/*! \file image_row.hpp
    \brief Squared minimum-image distances from one point to many sites of a
    frame, in one call.
*/

namespace gen {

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

  explicit ImageRow(const Cloud &cloud) : box_(makeFracBox(cloud)) {
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
    for (const auto &p : cloud.pts) {
      span_ = std::max({span_, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)});
    }
#ifdef SEAMS_HAS_MINIMAGE
    batch_ = box_.ok && pointCloudCell(cloud, &cell_);
#endif
  }

  const FracBox &box() const { return box_; }

  //! The positions of the listed atoms, three to a site.
  static std::vector<double> pack(const Cloud &cloud, const std::vector<int> &sites) {
    std::vector<double> xyz;
    xyz.reserve(3 * sites.size());
    for (const int i : sites) {
      const auto &p = cloud.pts[static_cast<std::size_t>(i)];
      xyz.insert(xyz.end(), {p.x, p.y, p.z});
    }
    return xyz;
  }

  static std::vector<double> pack(const Cloud &cloud) {
    std::vector<double> xyz;
    xyz.reserve(3 * cloud.pts.size());
    for (const auto &p : cloud.pts) {
      xyz.insert(xyz.end(), {p.x, p.y, p.z});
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

private:
  double nearest(const double *p, const double *q) const {
    return seams::vec3::squared(exactDelta(box_, p[0], p[1], p[2], q[0], q[1], q[2]));
  }

  FracBox box_;
  double span_ = 0.0;
#ifdef SEAMS_HAS_MINIMAGE
  mi_cell cell_{};
  bool batch_ = false;
#endif
};

} // namespace gen

#endif // SEAMS_IMAGE_ROW_HPP_
