// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_DELTA_ROW_HPP_
#define SEAMS_DELTA_ROW_HPP_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include <rgsafemath_lanes.hpp>

#include <generic.hpp>
#include <vec3.hpp>

/*! \file delta_row.hpp
    \brief Nearest-image displacements from one point to many sites, on the
    lanes of rgsafemath.
*/

namespace gen {

inline rgsafemath::lanes::Cell laneCell(const FracBox &b) {
  return {b.lx, b.ly, b.lz, b.triclinic, b.xy, b.xz, b.yz, b.ox, b.oy, b.oz};
}

//! The largest magnitude of a coordinate, or infinity when one is not finite.
inline double coordinateSpan(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  double span = 0.0;
  double finite = 0.0;
  for (const auto &p : cloud.pts) {
    span = std::max({span, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)});
    finite += 0.0 * (p.x + p.y + p.z);
  }
  return finite == 0.0 ? span : std::numeric_limits<double>::infinity();
}

/** \brief exactDelta for a row of sites, with the same bits.
 *
 *  The lanes take the fractional wrap of every site at once. An entry that
 *  the wrap does not certify is taken again by exactDelta. A frame without a
 *  cell takes openDelta for every entry.
 */
class DeltaRow {
public:
  //! span is the largest magnitude of a coordinate, of the points and sites.
  DeltaRow(const FracBox &box, double span)
      : box_(box), cell_(laneCell(box)), certified_(plainWrapCertifies(box, span)) {}

  //! Point minus site for each of n sites, and the squared length.
  void operator()(double px, double py, double pz, const double *x, const double *y,
                  const double *z, std::size_t n, double *dx, double *dy, double *dz,
                  double *square) const {
    const auto put = [&](std::size_t k, const std::array<double, 3> &d) {
      dx[k] = d[0];
      dy[k] = d[1];
      dz[k] = d[2];
      square[k] = seams::vec3::squared(d);
    };
    if (!box_.ok) {
      for (std::size_t k = 0; k < n; ++k) {
        put(k, openDelta(box_, px, py, pz, x[k], y[k], z[k]));
      }
      return;
    }
    rgsafemath::lanes::wrap(cell_, px, py, pz, x, y, z, n, dx, dy, dz, square);
    if (certified_ && !box_.triclinic) {
      return;
    }
    for (std::size_t k = 0; k < n; ++k) {
      if (!certified_ || !smithInside(box_, square[k])) {
        put(k, exactDelta(box_, px, py, pz, x[k], y[k], z[k]));
      }
    }
  }

private:
  FracBox box_;
  rgsafemath::lanes::Cell cell_;
  bool certified_;
};

} // namespace gen

#endif // SEAMS_DELTA_ROW_HPP_
