// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
// Lower-triangular cells as the nine LAMMPS numbers ox,oy,oz,lx,ly,lz,xy,xz,yz.
//
// GROMACS and PLUMED both store the lattice vectors as rows. A
// lower-triangular cell (a along x, b in the xy plane, c with all three
// components) keeps the upper triangle at zero, which GROMACS requires:
//   xy = box[1][0], xz = box[2][0], yz = box[2][1].
// PLUMED passes on whatever cell it is given. A cell with entries above the
// diagonal, such as that of a crystal turned in another program, has no place
// in the nine numbers, so the frame is turned until it is lower-triangular.

#pragma once

#include <cmath>

inline void gromacs_box_to_lammps(const double box[3][3], double out[9], double scale) {
  out[0] = 0.0;
  out[1] = 0.0;
  out[2] = 0.0;
  out[3] = box[0][0] * scale;
  out[4] = box[1][1] * scale;
  out[5] = box[2][2] * scale;
  out[6] = box[1][0] * scale;
  out[7] = box[2][0] * scale;
  out[8] = box[2][1] * scale;
}

// Three perpendicular unit vectors that serve as the x, y and z axes of a
// turned frame.
struct FrameAxes {
  double unit[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

  // The components of v along the three axes.
  void turn(const double v[3], double out[3]) const {
    for (int k = 0; k < 3; k++) {
      out[k] = unit[k][0] * v[0] + unit[k][1] * v[1] + unit[k][2] * v[2];
    }
  }

  // The vector with the components v along the three axes.
  void turnBack(const double v[3], double out[3]) const {
    for (int k = 0; k < 3; k++) {
      out[k] = unit[0][k] * v[0] + unit[1][k] * v[1] + unit[2][k] * v[2];
    }
  }
};

// The nine numbers of a cell of any orientation, and the axes along which its
// a points to x and its b lies in the xy plane. The atoms have to be turned to
// the same axes. They are x, y and z for a cell that lies that way, and its
// numbers are then copied. A left-handed cell gets left-handed axes, that is a
// mirrored frame, which has the same distances and angles. The length across
// a flat cell, or a missing one, is zero, and seams_system_set_frame refuses it.
inline FrameAxes plumed_box_to_lammps(const double box[3][3], double out[9]) {
  out[0] = 0.0;
  out[1] = 0.0;
  out[2] = 0.0;
  out[3] = box[0][0];
  out[4] = box[1][1];
  out[5] = box[2][2];
  out[6] = box[1][0];
  out[7] = box[2][0];
  out[8] = box[2][1];
  FrameAxes axes;
  const bool lies = box[0][1] == 0.0 && box[0][2] == 0.0 && box[1][2] == 0.0 &&
                    !(box[0][0] < 0.0) && !(box[1][1] < 0.0) && !(box[2][2] < 0.0);
  if (lies) {
    return axes;
  }
  const auto dot = [](const double p[3], const double q[3]) {
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
  };
  for (int k = 0; k < 3; k++) {
    // What is left of the edge across the axes before it. The second pass
    // takes off what rounding leaves along them when the edges are almost
    // parallel.
    double rest[3] = {box[k][0], box[k][1], box[k][2]};
    for (int pass = 0; pass < 2; pass++) {
      for (int j = 0; j < k; j++) {
        const double along = dot(rest, axes.unit[j]);
        for (int m = 0; m < 3; m++) {
          rest[m] -= along * axes.unit[j][m];
        }
      }
    }
    const double length = std::sqrt(dot(rest, rest));
    if (!(length > 1e-12 * std::sqrt(dot(box[k], box[k])))) {
      out[3 + k] = 0.0;
      return axes;
    }
    for (int m = 0; m < 3; m++) {
      axes.unit[k][m] = rest[m] / length;
    }
    out[3 + k] = length;
  }
  out[6] = dot(box[1], axes.unit[0]);
  out[7] = dot(box[2], axes.unit[0]);
  out[8] = dot(box[2], axes.unit[1]);
  return axes;
}
