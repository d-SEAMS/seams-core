#ifndef __FRAME_FIT_H_
#define __FRAME_FIT_H_

//! @file frame_fit.hpp
//! The rotation that brings one centered frame onto another.

#include <exact_sum.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

#include <algorithm>
#include <cmath>

namespace seams::fit {

// H = mobile^T fixed. The optimal orthogonal map has the sign of det(H).
// Negating H reverses the Horn spectrum, so one proper fit gives either
// extreme. The row map from fixed to mobile is the column map back to fixed.
struct Spectrum {
  const double (*h)[3];

  explicit Spectrum(const double covariance[3][3]) noexcept : h(covariance) {}

  bool reflected() const noexcept {
    double peak = 0.0;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        peak = std::max(peak, std::abs(h[i][j]));
      }
    }
    // Each of the six signed terms is at most peak^3 and sees at most
    // five roundings. Allow 64 unit roundoffs for the sum and its bound.
    if (peak >= 0x1p-300 && peak <= 0x1p300) {
      const double det = rgsafemath::geometry::triple3(h[0], h[1], h[2]);
      if (std::abs(det) > 0x1p-47 * peak * peak * peak) {
        return det < 0.0;
      }
    }
    // A tie in the rounded eigenvalues need not be a tie in the data.
    // Keep the proper map only when the determinant is exactly zero.
    return seams::exact::exactDetSign(h) < 0;
  }

  void orthogonal(double (&turn)[3][3]) const noexcept {
    const bool mirror = reflected();
    double negative[3][3];
    if (mirror) {
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          negative[i][j] = -h[i][j];
        }
      }
    }
    const auto fit = rgsafemath::frame_kabsch_rotation(mirror ? negative : h);
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        turn[i][j] = mirror ? -fit.rotation[i][j] : fit.rotation[i][j];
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
  double matrix[4][4], value[4], vector[4][4];
  rgsafemath::geometry::horn_matrix(h, matrix);
  rgsafemath::geometry::symmetric_eigen(matrix, value, vector, 1);
  const int largest = rgsafemath::geometry::largest_of(value);
  // Horn's quaternion turns the fixed frame onto the mobile one.
  const double *q = vector[largest];
  const double inverse[4] = {q[0], -q[1], -q[2], -q[3]};
  double turned[3][3];
  rgsafemath::geometry::quaternion_matrix(inverse, turned);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      turn[i][j] = turned[i][j];
    }
  }
  return value[largest];
}

} // namespace seams::fit

#endif // __FRAME_FIT_H_
