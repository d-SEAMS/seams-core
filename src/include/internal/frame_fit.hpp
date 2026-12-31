#ifndef __FRAME_FIT_H_
#define __FRAME_FIT_H_

//! @file frame_fit.hpp
//! The rotation that brings one centered frame onto another.

#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

namespace seams::fit {

//! Rotation for column vectors that brings the mobile points closest to the
//! fixed ones, from h[i][j] = sum fixed_i mobile_j over the pairs. Returns the
//! trace of h with the rotation, so the squared error is the sum of the
//! squared lengths of both frames less twice that trace.
inline double rotation(const double h[3][3], double turn[3][3]) {
  const rgsafemath::FrameAlign fit = rgsafemath::frame_kabsch_rotation(h);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      turn[i][j] = fit.rotation[j][i];
    }
  }
  return fit.lambda;
}

//! The same map from one Jacobi sweep over Horn's matrix. It turns about the
//! right axis by nearly the right angle. The four point gates of the ice shell
//! match are set on it.
inline double firstRotation(const double h[3][3], double turn[3][3]) {
  double matrix[4][4];
  double value[4];
  double vector[4][4];
  rgsafemath::geometry::horn_matrix(h, matrix);
  rgsafemath::geometry::symmetric_eigen(matrix, value, vector, 1);
  const int best = rgsafemath::geometry::largest_of(value);
  // Horn's quaternion turns the fixed frame onto the mobile one.
  const double *q = vector[best];
  const double inverse[4] = {q[0], -q[1], -q[2], -q[3]};
  double turned[3][3];
  rgsafemath::geometry::quaternion_matrix(inverse, turned);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      turn[i][j] = turned[i][j];
    }
  }
  return value[best];
}

} // namespace seams::fit

#endif // __FRAME_FIT_H_
