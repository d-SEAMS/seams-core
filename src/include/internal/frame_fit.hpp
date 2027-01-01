#ifndef __FRAME_FIT_H_
#define __FRAME_FIT_H_

//! @file frame_fit.hpp
//! The rotation that brings one centered frame onto another.

#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

namespace seams::fit {

// For H = from^T to, each row of vector is a quaternion (w, x, y, z).
// The largest eigenvalue gives the best rotation from the first frame to the second.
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

  // Every improper map is the negative of a proper rotation. Negation
  // reverses the objective, so both optima belong to this one spectrum.
  // Keep the proper map on a tie.
  void orthogonal(double (&r)[3][3]) const noexcept {
    int least = 0;
    for (int i = 1; i < 4; ++i) {
      if (value[i] < value[least]) {
        least = i;
      }
    }
    const bool mirror = -value[least] > value[largest];
    double q[4];
    quaternion(mirror ? least : largest, q);
    rgsafemath::geometry::quaternion_matrix(q, r);
    if (mirror) {
      for (auto &row : r) {
        for (auto &entry : row) {
          entry = -entry;
        }
      }
    }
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

// Accumulate the two powers in the covariance pass. The tetrahedron
// needs a rotation, the complete shell also the best scale.
struct ShellMoments {
  Centers center;
  double h[3][3] = {};
  double fixedPower = 0;
  double mobilePower = 0;

  ShellMoments(const double fixed[][3], const double mobile[][3], int n)
      : center(fixed, mobile, n) {
    for (int i = 0; i < n; ++i) {
      double p[3], q[3];
      for (int k = 0; k < 3; ++k) {
        p[k] = fixed[i][k] - center.fixed[k];
        q[k] = mobile[i][k] - center.mobile[k];
      }
      rgsafemath::geometry::add_outer3(h, p, q);
      fixedPower += rgsafemath::geometry::dot3(p, p);
      mobilePower += rgsafemath::geometry::dot3(q, q);
    }
  }
};

// Fraction of the template norm left after translation, proper rotation
// and uniform scaling. Subtracting the squared correlation from one
// would report a perfect match for small displacements.
inline double scaleFreeError(const double fixed[][3], const double mobile[][3], int n) {
  const ShellMoments m(fixed, mobile, n);
  if (!(m.fixedPower > 1e-18 && m.mobilePower > 1e-18)) {
    return 1.0;
  }
  double turn[3][3];
  const double scale = rotation(m.h, turn) / m.mobilePower;
  rgsafemath::Sum2 residual;
  for (int i = 0; i < n; ++i) {
    double q[3], error[3];
    for (int k = 0; k < 3; ++k) {
      q[k] = mobile[i][k] - m.center.mobile[k];
    }
    rgsafemath::geometry::apply3(turn, q, error);
    for (int k = 0; k < 3; ++k) {
      error[k] = (fixed[i][k] - m.center.fixed[k]) - scale * error[k];
    }
    residual.add(rgsafemath::geometry::dot3(error, error));
  }
  return rgsafemath::sqrt_inline(residual.value() / m.fixedPower);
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
