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

#include <Eigen/Geometry>

#include <mol_sys.hpp>
#include <neighbours.hpp>

// A periodic cell whose edges have any direction. The engine keeps every cell
// with the edge a along x and b in the xy plane, so a reader of such a frame
// turns the cell there and its atoms with it. This header is not installed.

namespace seams {

/** @brief A cell turned into the frame of the engine. */
class TurnedCell {
public:
  /** @brief Find the turn. The columns of the matrix are the edges a, b and c. */
  explicit TurnedCell(const Eigen::Matrix3d &edges) {
    const Eigen::Vector3d x = edges.col(0).normalized();
    const Eigen::Vector3d z = edges.col(0).cross(edges.col(1)).normalized();
    turn_.row(0) = x;
    turn_.row(1) = z.cross(x);
    turn_.row(2) = z;
    edges_ = turn_ * edges;
    // A right angle that has gone through a rotation and the digits of a file
    // is off by a rounding, and the cell stays an orthorhombic one.
    const double least = 1e-10 * edges.colwise().norm().maxCoeff();
    edges_ = (edges_.array().abs() < least).select(0.0, edges_);
  }

  /** @brief The rotation from the frame of the file to the one of the engine. */
  const Eigen::Matrix3d &turn() const { return turn_; }

  /** @brief The edges as columns, in the frame of the engine. */
  const Eigen::Matrix3d &edges() const { return edges_; }

  /** @brief Store the cell in a cloud.
   *  @return False, with no cell stored, when the edges are not those of a
   *  right-handed cell
   */
  bool giveTo(molSys::PointCloud<molSys::Point<double>, double> &cloud,
              const Eigen::Vector3d &origin) const {
    return nneigh::setBoxFromLammpsEdges(cloud, origin[0], origin[1], origin[2],
                                         edges_(0, 0), edges_(1, 1), edges_(2, 2),
                                         edges_(0, 1), edges_(0, 2), edges_(1, 2));
  }

private:
  Eigen::Matrix3d turn_;
  Eigen::Matrix3d edges_;
};

} // namespace seams

#endif // DSEAMS_TURNED_CELL_HPP
