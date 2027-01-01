// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_DELTA_ROW_HPP_
#define SEAMS_DELTA_ROW_HPP_

#include <cstddef>
#include <vector>

#include <rgsafemath_lanes.hpp>

#include <generic.hpp>
#include <max_abs.hpp>
#include <vec3.hpp>

/*! \file delta_row.hpp
    \brief Nearest-image displacements from one point to many sites, on the
    lanes of rgsafemath.
*/

namespace gen {

template <class T> struct DeltaColumns;

inline rgsafemath::lanes::Cell laneCell(const FracBox &b) {
  return {b.lx, b.ly, b.lz, b.triclinic, b.xy, b.xz, b.yz, b.ox, b.oy, b.oz};
}

//! The largest magnitude of a coordinate, or infinity when one is not finite.
inline double coordinateSpan(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  seams::MaxAbs span;
  for (const auto &p : cloud.pts) {
    span.add(p.x);
    span.add(p.y);
    span.add(p.z);
  }
  return span.value();
}

/** \brief exactDelta for a row of sites, with the same bits.
 *
 *  The lanes take the fractional wrap of every site at once. An entry that
 *  the Smith ball does not certify is refined on the same lattice. Cells
 *  outside the range of the wrap use exactDelta for every pair.
 */
class DeltaRow {
public:
  explicit DeltaRow(const molSys::PointCloud<molSys::Point<double>, double> &cloud)
      : DeltaRow(makeFracBox(cloud), coordinateSpan(cloud)) {}

  //! span is the largest magnitude of a coordinate, of the points and sites.
  DeltaRow(const FracBox &box, double span)
      : box_(box), cell_(laneCell(box)), certified_(plainWrapCertifies(box, span)) {}

  //! Point minus site for each of n sites, and the squared length.
  void operator()(double px, double py, double pz, const double *x, const double *y,
                  const double *z, std::size_t n, double *dx, double *dy, double *dz,
                  double *square) const {
    if (!certified_) {
      for (std::size_t k = 0; k < n; ++k) {
        put(dx, dy, dz, square, k, exactDelta(box_, px, py, pz, x[k], y[k], z[k]));
      }
      return;
    }
    rgsafemath::lanes::wrap(cell_, px, py, pz, x, y, z, n, dx, dy, dz, square);
    refine(dx, dy, dz, square, n);
  }

  //! One origin per edge. The result replaces the destination coordinates.
  void edges(const DeltaColumns<double> &d, std::size_t count) const;

private:
  static void put(double *dx, double *dy, double *dz, double *square, std::size_t k,
                  const std::array<double, 3> &dr) {
    dx[k] = dr[0];
    dy[k] = dr[1];
    dz[k] = dr[2];
    square[k] = seams::vec3::squared(dr);
  }

  void refine(double *dx, double *dy, double *dz, double *square, std::size_t n) const {
    if (!box_.triclinic) {
      return;
    }
    for (std::size_t k = 0; k < n; ++k) {
      if (!smithInside(box_, square[k])) {
        put(dx, dy, dz, square, k, refineCertified(box_, {dx[k], dy[k], dz[k]}));
      }
    }
  }

  FracBox box_;
  rgsafemath::lanes::Cell cell_;
  bool certified_;
};

// Three input coordinates, three displacements and one squared distance.
// A caller that needs radii can take the square roots in the last column.
inline constexpr std::size_t deltaStorage(std::size_t width) { return 7 * width; }

template <class T> struct DeltaColumns {
  T *x, *y, *z, *dx, *dy, *dz, *r;

  DeltaColumns(T *base, std::size_t width)
      : x(base), y(x + width), z(y + width), dx(z + width), dy(dx + width),
        dz(dy + width), r(dz + width) {}

  template <class Point> void site(std::size_t k, const Point &p) const {
    x[k] = p.x;
    y[k] = p.y;
    z[k] = p.z;
  }

  // A tilted cell needs both positions relative to its origin before
  // subtraction. The displacement overwrites the second position.
  template <class Point>
  void edge(std::size_t k, const Point &from, const Point &to) const {
    site(k, from);
    dx[k] = to.x;
    dy[k] = to.y;
    dz[k] = to.z;
  }

  void wrap(const DeltaRow &row, std::size_t count) const { row.edges(*this, count); }

  // Filtering a row can leave fewer active sites than its allocated width.
  void wrap(const DeltaRow &row, std::size_t count, double px, double py, double pz) const {
    if (count != 0) {
      row(px, py, pz, x, y, z, count, dx, dy, dz, r);
    }
  }
};

// Keep room for the longest row. Short rows need no clearing or reallocation.
inline DeltaColumns<double> deltaWork(std::vector<double> &storage, std::size_t width) {
  if (storage.size() < deltaStorage(width)) {
    storage.resize(deltaStorage(width));
  }
  return {storage.data(), width};
}

} // namespace gen

#endif // SEAMS_DELTA_ROW_HPP_
