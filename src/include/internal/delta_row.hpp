// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_DELTA_ROW_HPP_
#define SEAMS_DELTA_ROW_HPP_

#include <algorithm>
#include <cstddef>
#include <limits>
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
    if (!box_.triclinic) {
      rgsafemath::lanes::wrap(cell_, px, py, pz, x, y, z, n, dx, dy, dz, square);
      return;
    }
    tilted(px, py, pz, x, y, z, n, dx, dy, dz, square);
    for (std::size_t k = 0; k < n; ++k) {
      if (!smithInside(box_, square[k])) {
        put(dx, dy, dz, square, k, refineCertified(box_, {dx[k], dy[k], dz[k]}));
      }
    }
  }

private:
  void tilted(double px, double py, double pz, const double *x, const double *y, const double *z,
              std::size_t n, double *dx, double *dy, double *dz, double *square) const;

  static void put(double *dx, double *dy, double *dz, double *square, std::size_t k,
                  const std::array<double, 3> &dr) {
    dx[k] = dr[0];
    dy[k] = dr[1];
    dz[k] = dr[2];
    square[k] = seams::vec3::squared(dr);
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

  // For edges with different origins, subtract the reverse gap from zero.
  template <class Point>
  void edge(std::size_t k, const Point &from, const Point &to) const {
    x[k] = from.x - to.x;
    y[k] = from.y - to.y;
    z[k] = from.z - to.z;
  }

  // Filtering a row can leave fewer active sites than its allocated width.
  void wrap(const DeltaRow &row, std::size_t count, double px = 0.0, double py = 0.0,
            double pz = 0.0) const {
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

// A block of directed cutoff rows. Index it by the position in the
// original column array so every harmonic sees the same bond order.
struct DeltaBlock {
  struct Bond {
    double x, y, z, square;
  };

  int first;
  DeltaColumns<double> d;

  Bond operator[](int column) const {
    const int k = column - first;
    return {d.dx[k], d.dy[k], d.dz[k], d.r[k]};
  }
};

// Columns of bonds: the squared length, the atom at the far end and the
// vector from it to the centre.
struct BondColumns {
  double *square, *atom, *x, *y, *z;
};

// The rows of consecutive atoms. offsets[0] opens the row of the first.
struct CsrRows {
  const int *offsets, *cols;
};

// Directed bonds of a few atoms at a time, from the original coordinates.
// The rows can belong to a list or be read from the cells for this block.
class RowDisplacements {
  using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

public:
  explicit RowDisplacements(const Cloud &cloud) : cloud_(cloud), wraps_(cloud) {}

  // Gather short rows together to fill the lanes. The block borrows
  // work until the caller requests the next group of atoms. A column that
  // names no atom gives a bond of length zero, which no kernel counts.
  DeltaBlock operator()(int begin, int end, CsrRows rows, std::vector<double> &work) const {
    const int first = rows.offsets[0];
    const auto count = static_cast<std::size_t>(rows.offsets[end - begin] - first);
    const auto d = deltaWork(work, count + past);
    for (int i = begin; i < end; ++i) {
      const auto &p = cloud_.pts[static_cast<std::size_t>(i)];
      const int *row = rows.offsets + (i - begin);
      for (int k = row[0]; k < row[1]; ++k) {
        const int j = rows.cols[k];
        const bool listed = j >= 0 && j < cloud_.nop;
        d.edge(static_cast<std::size_t>(k - first),
               listed ? cloud_.pts[static_cast<std::size_t>(j)] : p, p);
      }
    }
    d.wrap(wraps_, count);
    return {first, d};
  }

  // The same bonds for lanes, which read a row in whole packs: each column has
  // `past` zeros after its last bond. There is no column of atoms.
  BondColumns vectors(int begin, int end, CsrRows rows, std::vector<double> &work) const {
    const DeltaBlock bonds = (*this)(begin, end, rows, work);
    const int count = rows.offsets[end - begin] - bonds.first;
    for (double *column : {bonds.d.r, bonds.d.dx, bonds.d.dy, bonds.d.dz}) {
      std::fill_n(column + count, past, 0.0);
    }
    return {bonds.d.r, nullptr, bonds.d.dx, bonds.d.dy, bonds.d.dz};
  }

  // With the atoms at the far ends. A column of the list that names no atom
  // ends at no number.
  BondColumns columns(int begin, int end, CsrRows rows, std::vector<double> &work) const {
    BondColumns bonds = vectors(begin, end, rows, work);
    const int *const cols = rows.cols + rows.offsets[0];
    const int count = rows.offsets[end - begin] - rows.offsets[0];
    // The gaps along x are first in work, and nothing reads them after the wrap.
    bonds.atom = work.data();
    for (int k = 0; k < count; ++k) {
      bonds.atom[k] = cols[k] >= 0 && cols[k] < cloud_.nop
                          ? static_cast<double>(cols[k])
                          : std::numeric_limits<double>::quiet_NaN();
    }
    std::fill_n(bonds.atom + count, past, 0.0);
    return bonds;
  }

private:
  // The widest lanes.
  static constexpr std::size_t past = 8;

  const Cloud &cloud_;
  DeltaRow wraps_;
};

// The same blocks for a list that covers the whole frame.
class CsrDisplacements {
  using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

public:
  CsrDisplacements(const Cloud &cloud, const std::vector<int> &offsets,
                   const std::vector<int> &cols)
      : bonds_(cloud), offsets_(offsets), cols_(cols) {}

  DeltaBlock block(int begin, int end, std::vector<double> &work) const {
    return bonds_(begin, end, {offsets_.data() + begin, cols_.data()}, work);
  }

private:
  RowDisplacements bonds_;
  const std::vector<int> &offsets_, &cols_;
};

} // namespace gen

#endif // SEAMS_DELTA_ROW_HPP_
