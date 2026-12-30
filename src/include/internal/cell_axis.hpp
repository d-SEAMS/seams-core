//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#ifndef SEAMS_CELL_AXIS_H_
#define SEAMS_CELL_AXIS_H_

#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>

#include <array>
#include <cstddef>

/** @file cell_axis.hpp
 *  @brief The way across a cell, for layers and planar fronts.
 *
 *  Of the planes across an axis only those that the other two edges span
 *  repeat with the cell. Layers are cut parallel to them, and a place along
 *  the axis is measured along their normal. With right angles that is the
 *  coordinate itself. In a tilted cell the normal of x or y leans, and the two
 *  faces are closer together than the bounds of the cell; z is always normal
 *  to its faces.
 */

namespace seams {

struct CellAxis {
  int axis = 2;
  /// Whether the normal differs from the coordinate axis.
  bool leans = false;
  std::array<double, 3> normal{0.0, 0.0, 1.0};
  /// Place of the lower face along the normal.
  double origin = 0.0;
  /// Distance of the two faces, zero in a frame without a cell.
  double length = 0.0;

  /// Place of a point along the normal, or the length of a displacement
  /// along it.
  [[nodiscard]] double along(double x, double y, double z) const {
    if (leans) {
      return normal[0] * x + normal[1] * y + normal[2] * z;
    }
    return axis == 0 ? x : axis == 1 ? y : z;
  }

  [[nodiscard]] double along(const molSys::Point<double> &p) const {
    return along(p.x, p.y, p.z);
  }
};

/// The way across @a cloud along @a axis: 0, 1, and 2 for any other number.
/// Where the faces stand upright, and in a frame without a cell, the origin and
/// the length are the numbers of `boxLow` and `box`.
inline CellAxis cellAxis(const molSys::PointCloud<molSys::Point<double>, double> &cloud, int axis) {
  CellAxis way;
  way.axis = axis == 0 || axis == 1 ? axis : 2;
  const auto at = static_cast<std::size_t>(way.axis);
  way.normal = {way.axis == 0 ? 1.0 : 0.0, way.axis == 1 ? 1.0 : 0.0, way.axis == 2 ? 1.0 : 0.0};
  way.origin = cloud.boxLow.size() > at ? cloud.boxLow[at] : 0.0;
  way.length = cloud.box.size() > at ? cloud.box[at] : 0.0;
  if (cloud.box.size() < 6 || way.axis == 2) {
    return way;
  }
  const gen::FracBox cell = gen::makeFracBox(cloud);
  const bool upright = way.axis == 0 ? cell.xy == 0.0 && cell.xz == 0.0 : cell.yz == 0.0;
  if (upright || !cell.ok) {
    return way;
  }
  // The normal stands on b = (xy, ly, 0) and c = (xz, yz, lz) for x, and on
  // a = (lx, 0, 0) and c for y. Its part along the axis is the distance of
  // the faces over the edge.
  way.leans = true;
  const double c = cell.yz / cell.lz;
  if (way.axis == 0) {
    const double b = cell.xy / cell.ly;
    const double part = cell.wx / cell.lx;
    way.normal = {part, -b * part, (b * c - cell.xz / cell.lz) * part};
    way.length = cell.wx;
  } else {
    const double part = cell.wy / cell.ly;
    way.normal = {0.0, part, -c * part};
    way.length = cell.wy;
  }
  way.origin = way.along(cell.ox, cell.oy, cell.oz);
  return way;
}

/// The axis with the largest distance between its faces, the first of equal
/// ones. With right angles that is the longest edge.
inline int widestAxis(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  const double lengths[3] = {cellAxis(cloud, 0).length, cellAxis(cloud, 1).length,
                             cellAxis(cloud, 2).length};
  return nneigh::longestAxis(lengths);
}

} // namespace seams

#endif // SEAMS_CELL_AXIS_H_
