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

#ifndef DSEAMS_TURNED_CELL_HPP
#define DSEAMS_TURNED_CELL_HPP

#include <algorithm>
#include <cmath>

#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <rgsafemath_geometry.hpp>

// A periodic cell whose edges have any direction. The engine keeps every cell
// with the edge a along x and b in the xy plane, so a reader of such a frame
// turns the cell there and its atoms with it. This header is not installed.

namespace seams {

/** @brief A cell turned into the frame of the engine. */
class TurnedCell {
public:
  using Matrix = double[3][3];

  /** @brief Find the turn. The rows are the edges a, b and c. */
  explicit TurnedCell(const Matrix &edges) {
    namespace geometry = rgsafemath::geometry;
    unit(edges[0], turn_[0]);
    double normal[3];
    geometry::cross3(edges[0], edges[1], normal);
    unit(normal, turn_[2]);
    geometry::cross3(turn_[2], turn_[0], turn_[1]);
    // A right angle that has gone through a rotation and the digits of a file
    // is off by a rounding, and the cell stays an orthorhombic one.
    double longest = 0.0;
    for (const auto &edge : edges) {
      longest = std::max(longest, geometry::norm3(edge[0], edge[1], edge[2]));
    }
    for (int k = 0; k < 3; ++k) {
      double turned[3];
      geometry::apply3(turn_, edges[k], turned);
      for (int row = 0; row < 3; ++row) {
        edges_[row][k] = std::abs(turned[row]) < 1e-10 * longest ? 0.0 : turned[row];
      }
    }
  }

  /** @brief The rotation from the frame of the file to the one of the engine. */
  const Matrix &turn() const { return turn_; }

  /** @brief The edges as columns, in the frame of the engine. */
  const Matrix &edges() const { return edges_; }

  /** @brief Store the cell in a cloud.
   *  @return False, with no cell stored, when the edges are not those of a
   *  right-handed cell
   */
  bool giveTo(molSys::PointCloud<molSys::Point<double>, double> &cloud,
              const double *origin) const {
    return nneigh::setBoxFromLammpsEdges(cloud, origin[0], origin[1], origin[2],
                                         edges_[0][0], edges_[1][1], edges_[2][2],
                                         edges_[0][1], edges_[0][2], edges_[1][2]);
  }

private:
  // The unit vector along v, or v when its length is zero.
  static void unit(const double *v, double *out) {
    const double length = rgsafemath::geometry::norm3(v[0], v[1], v[2]);
    for (int k = 0; k < 3; ++k) {
      out[k] = length > 0.0 ? v[k] / length : v[k];
    }
  }

  Matrix turn_;
  Matrix edges_;
};

} // namespace seams

#endif // DSEAMS_TURNED_CELL_HPP
