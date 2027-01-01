#ifndef __FRAME_FIT_H_
#define __FRAME_FIT_H_

//! @file frame_fit.hpp
//! The rotation that brings one centered frame onto another.

#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

namespace seams::fit {

// The covariance has mobile coordinates on the rows and fixed coordinates
// on the columns. Each row of vector is a quaternion in (w, x, y, z) order.
struct Spectrum {
  double value[4];
  double vector[4][4];
  int largest;

  explicit Spectrum(const double covariance[3][3], int sweeps = 32) noexcept {
    double matrix[4][4];
    rgsafemath::geometry::horn_matrix(covariance, matrix);
    rgsafemath::geometry::symmetric_eigen(matrix, value, vector, sweeps);
    largest = rgsafemath::geometry::largest_of(value);
  }

  void quaternion(int index, double *q) const noexcept {
    const double *row = vector[index];
    const double norm = rgsafemath::sqrt_inline(rgsafemath::dot_fixed<4>(row, row));
    for (int i = 0; i < 4; ++i) {
      q[i] = row[i] / norm;
    }
  }

  void rotation(int index, double (&r)[3][3]) const noexcept {
    double q[4];
    quaternion(index, q);
    rgsafemath::geometry::quaternion_matrix(q, r);
  }
};

// The two shells have the same number of atoms, in correspondence order.
struct Centers {
  double fixed[3] = {};
  double mobile[3] = {};

  Centers(const double p[][3], const double q[][3], int n) noexcept {
    for (int i = 0; i < n; ++i) {
      for (int k = 0; k < 3; ++k) {
        fixed[k] += p[i][k];
        mobile[k] += q[i][k];
      }
    }
    for (int k = 0; k < 3; ++k) {
      fixed[k] /= n;
      mobile[k] /= n;
    }
  }
};

inline double dist2(const double *a, const double *b) noexcept {
  return rgsafemath::geometry::squared3(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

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
  const Spectrum fit(h, 1);
  // Horn's quaternion turns the fixed frame onto the mobile one.
  const double *q = fit.vector[fit.largest];
  const double inverse[4] = {q[0], -q[1], -q[2], -q[3]};
  double turned[3][3];
  rgsafemath::geometry::quaternion_matrix(inverse, turned);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      turn[i][j] = turned[i][j];
    }
  }
  return fit.value[fit.largest];
}

} // namespace seams::fit

#endif // __FRAME_FIT_H_
