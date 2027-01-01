//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <absOrientation.hpp>
#include <frame_fit.hpp>
#include <ozaki.hpp>

#include <citations_registry.hpp>
#include <rgsafemath.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
using Columns = Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic,
                                               Eigen::Dynamic, Eigen::ColMajor>>;

double scaledNorm(const double *x, Eigen::Index n) {
  if (n == 0) return 0.0;
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  return rgsafemath::blue_norm2(x, static_cast<std::size_t>(n));
}

template <class Points>
double normRatio(const Points &fixed, const Points &mobile) {
  return scaledNorm(fixed.data(), fixed.size()) / scaledNorm(mobile.data(), mobile.size());
}

template <class Points>
void center(Points &out) {
  if (out.rows() == 0) {
    return;
  }
  const auto sum = seams::product::reduction();
  const int n = static_cast<int>(out.rows());
  for (Eigen::Index j = 0; j < out.cols(); ++j) {
    auto column = out.col(j);
    // Near a distant origin the mean need not be representable. Subtract
    // an anchor only when Sterbenz's lemma makes every subtraction exact.
    const double anchor = column[0];
    if (anchor != 0.0 &&
        (column.array() - anchor).abs().maxCoeff() <= 0.5 * std::abs(anchor)) {
      column.array() -= anchor;
    }
    const Eigen::Ref<const Eigen::VectorXd> values(column);
    const double total = sum == seams::product::Reduction::Left
                             ? rgsafemath::sum_plain(values.data(), static_cast<std::size_t>(n))
                             : seams::product::reduce(values.data(), n, sum);
    column.array() -= total / n;
  }
}

// Keep the covariance and its trace in range. A binary rescaling is exact
// for normal results and does not change the rotation.
template <class Points>
bool centeredForFit(const Eigen::MatrixXd &points, Points &out, int &exponent) {
  const double peak = points.cwiseAbs().maxCoeff<Eigen::PropagateNaN>();
  if (!std::isfinite(peak)) {
    return false;
  }
  exponent = 0;
  if (peak > 0 && (peak < 0x1p-400 || peak > 0x1p400)) {
    std::frexp(peak, &exponent);
    out = points.unaryExpr([exponent](double x) { return std::ldexp(x, -exponent); });
  } else {
    out = points;
  }
  center(out);
  return true;
}

// The public matrix builder and the fixed-size Horn solve use identical
// column products. A row-major build packs each input once through Ref.
template <class Matrix>
void covariance(const Columns &left, const Columns &right, int n, Matrix &out,
                seams::product::Mode mode) {
  for (Eigen::Index j = 0; j < out.cols(); ++j) {
    for (Eigen::Index i = 0; i < out.rows(); ++i) {
      const double *x = left.col(i).data(), *y = right.col(j).data();
      out(i, j) = mode == seams::product::Mode::Fp64
                      ? rgsafemath::dot_plain(x, y, static_cast<std::size_t>(n))
                      : seams::product::realDotValue(x, y, n, mode);
    }
  }
}

template <class Points>
double residuals(const Points &fixed, const Points &mobile, const double *quat,
                 std::vector<double> &errors, int n, double scale, seams::product::Mode mode) {
  namespace geo = rgsafemath::geometry;
  double turn[3][3];
  geo::quaternion_matrix(quat, turn);
  errors.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const double point[3] = {mobile(i, 0), mobile(i, 1), mobile(i, 2)};
    double error[3];
    geo::apply3(turn, point, error);
    for (int k = 0; k < 3; ++k) {
      error[k] = fixed(i, k) - scale * error[k];
    }
    const double sq = mode == seams::product::Mode::Fp64
                          ? geo::squared3(error[0], error[1], error[2])
                          : seams::product::realDotValue(error, error, 3, mode);
    errors[static_cast<std::size_t>(i)] =
        sq >= std::numeric_limits<double>::min() && std::isfinite(sq)
            ? rgsafemath::sqrt_inline(sq)
            : scaledNorm(error, 3);
  }
  return scaledNorm(errors.data(), n) / rgsafemath::sqrt_inline(static_cast<double>(n));
}
} // namespace

/**
 * @details Get the absolute orientation using Horn's algorithm (with
 *  quaternions). The algorithm is described in the [linked
 *  paper](http://people.csail.mit.edu/bkph/papers/Absolute_Orientation.pdf).
 *  @param[in] refPoints The point set of the reference system (or right
 *   system). This is a @f$ (n \times 3) @f$ Eigen matrix. Here, @f$ n @f$ is
 *   the number of particles.
 *  @param[in] targetPoints @f$ (n \times 3) @f$ Eigen matrix of the
 *   candidate/test system (or left system).
 *  @param[in, out] quat The quaternion for the optimum rotation of the left
 *   system into the right system.
 *  @param[in, out] scale The scale factor obtained from Horn's algorithm.
 */
int absor::hornAbsOrientation(const Eigen::MatrixXd &refPoints,
                              const Eigen::MatrixXd &targetPoints,
                              std::vector<double> &quat, double &rmsd,
                              std::vector<double> &rmsdList, double &scale) {
  const int nop = static_cast<int>(refPoints.rows());
  // Callers can inspect the outputs on failure. A negative RMSD denotes
  // an invalid fit, and the default motion is the identity.
  quat.assign(4, 0.0);
  quat[0] = 1.0; // identity rotation
  rmsd = -1.0;
  rmsdList.assign(static_cast<std::size_t>(nop > 0 ? nop : 0), -1.0);
  scale = 1.0;
  if (nop <= 0 || refPoints.cols() != 3 || refPoints.rows() != targetPoints.rows() ||
      targetPoints.cols() != 3) {
    return 1;
  }

  int refExponent, targetExponent;
  // Both centered shells fit on the stack for all built-in templates.
  using Cloud = Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::ColMajor>>;
  constexpr int localCapacity = 32;
  double local[6 * localCapacity];
  const auto count = static_cast<std::size_t>(nop);
  std::vector<double> large(nop > localCapacity ? 6 * count : 0);
  double *rows = large.empty() ? local : large.data();
  Cloud ref(rows, nop, 3), target(rows + 3 * count, nop, 3);
  if (!centeredForFit(refPoints, ref, refExponent) ||
      !centeredForFit(targetPoints, target, targetExponent)) {
    return 1;
  }
  const auto mode = seams::product::mode();
  double h[3][3];
  Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> matrix(h[0]);
  // The frame solver takes fixed^T mobile. calcMatrixS exposes its
  // transpose for callers that construct Horn's matrix directly.
  covariance(ref, target, nop, matrix, mode);
  double turn[3][3];
  const double trace = seams::fit::rotation(h, turn);
  const double ratio = normRatio(ref, target);
  if (!std::isfinite(trace) || !std::isfinite(ratio)) {
    return 1;
  }
  const double originalScale =
      refExponent == targetExponent ? ratio : std::ldexp(ratio, refExponent - targetExponent);
  if (!std::isfinite(originalScale)) {
    return 1;
  }
  double unit[4];
  rgsafemath::geometry::matrix_quaternion(turn, unit);
  std::copy_n(unit, 4, quat.begin());
  scale = originalScale;
  rmsd = residuals(ref, target, quat.data(), rmsdList, nop, ratio, mode);
  if (refExponent != 0) {
    rmsd = std::ldexp(rmsd, refExponent);
    for (double &error : rmsdList) {
      error = std::ldexp(error, refExponent);
    }
  }
  return 0;
} // end of function

/**
 * @details Compute the matrix S, or M, whose elements are the sums of products
 *  of coordinates measured in the left and right systems. The matrix S is :
 *  S=[Sxx  Sxy      Sxz;...
 *     Syx  Syy      Syz;...
 *     Szx  Szy      Szz];
 *  @param[in] centeredRefPnts The point set of the reference system (or right
 *   system), centered with respect to the centroid. This is a @f$ (n \times 3)
 *   @f$ Eigen matrix. Here, @f$ n @f$ is the number of particles.
 *  @param[in] centeredTargetPnts @f$ (n \times 3) @f$ Eigen matrix of the
 *   candidate/test system (or left system), centered with respect to the
 *   centroid.
 *  @param[in] nop The number of particles.
 *  @param[in] dim The number of dimensions = 3.
 *  @return a @f$ (3 \times 3) @f$ Eigen matrix, or S.
 */
Eigen::MatrixXd absor::calcMatrixS(const Eigen::MatrixXd &centeredRefPnts,
                                   const Eigen::MatrixXd &centeredTargetPnts,
                                   int nop, int dim) {
  if (nop <= 0 || dim <= 0) {
    return Eigen::MatrixXd::Zero(centeredTargetPnts.cols(), centeredRefPnts.cols());
  }
  Eigen::MatrixXd S(dim, dim);
  covariance(centeredTargetPnts, centeredRefPnts, nop, S, seams::product::mode());
  return S;
} // end of function

/**
 * @details Compute the matrix @f$(4 \times 4)@f$ N, whose largest eigenvector
 *  corresponds to the optimal rotation. It is calculated from the elements of
 *  the @f$(3 \times 3)@f$ matrix S. The matrix N is:
 *
 * N=[(Sxx+Syy+Szz)  (Syz-Szy) (Szx-Sxz) (Sxy-Syx);...
 *
 *    (Syz-Szy)      (Sxx-Syy-Szz)  (Sxy+Syx)      (Szx+Sxz);...
 *
 *    (Szx-Sxz)      (Sxy+Syx)     (-Sxx+Syy-Szz)  (Syz+Szy);...
 *
 *    (Sxy-Syx)      (Szx+Sxz)      (Syz+Szy)      (-Sxx-Syy+Szz)];
 *
 *  @param[in] S (3 \times 3) Eigen matrix whose elements are the sums of
 *   products of the coordinates measured in the left and right systems.
 *  @return a @f$ (4 \times 4) @f$ Eigen matrix, or N.
 */
Eigen::MatrixXd absor::calcMatrixN(const Eigen::MatrixXd &S) {
  double h[3][3], n[4][4];
  Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> matrix(h[0]);
  matrix = S.topLeftCorner<3, 3>();
  rgsafemath::geometry::horn_matrix(h, n);
  return Eigen::Map<const Eigen::Matrix<double, 4, 4, Eigen::RowMajor>>(n[0]);
} // end of function

/**
 *  @details Centers a point set (which is an Eigen matrix),
 *   with respect to the centroid.
 *  @param[in] pointSet @f$ (n \times 3) @f$ Eigen matrix for the point set.
 *   Here @f$ n @f$ is the number of points.
 *  @return a @f$ (n \times 3) @f$ Eigen matrix of the same size as the input
 *   point set.
 */
Eigen::MatrixXd absor::centerWRTcentroid(const Eigen::MatrixXd &pointSet) {
  Eigen::MatrixXd out = pointSet;
  center(out);
  return out;
} // end of function

/**
 *  @details Calculate the scale factor from the centered right
 *   and left point sets.
 *  @param[in] centeredRefPnts The point set of the reference system (or right
 *   system), centered with respect to the centroid. This is a @f$ (n \times 3)
 *   @f$ Eigen matrix. Here, @f$ n @f$ is the number of particles.
 *  @param[in] centeredTargetPnts @f$ (n \times 3) @f$ Eigen matrix of the
 *   candidate/test system (or left system), centered with respect to the
 *   centroid.
 *  @param[in] n The number of points.
 *  @return the scale factor.
 */
double absor::calcScaleFactor(const Eigen::MatrixXd &rightSys,
                              const Eigen::MatrixXd &leftSys, int n) {
  // Form the ratio of norms. Squaring a finite coordinate can overflow
  // or underflow even when both norms and their ratio are representable.
  return normRatio(rightSys, leftSys);
} // end of function

/**
 *  @details Get a \f$ (3 \times 3) \f$ rotation matrix from
 *   a unit quaternion.
 *  @param[in] quat The Eigen vector of length 4, for the input quaternion.
 *  @return the rotation matrix.
 */
Eigen::MatrixXd absor::quat2RotMatrix(const Eigen::VectorXd &quat) {
  double rows[3][3];
  rgsafemath::geometry::quaternion_matrix(quat.data(), rows);
  return Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(rows[0]);
} // end of function

/**
 *  @details Get the root mean square of the errors from Horn's absolute
 *   orientation algorithm.
 *  @param[in] quat The Eigen vector of length 4, for the input quaternion.
 *  @param[in] centeredRefPnts The point set of the reference system (or right
 *   system), centered with respect to the centroid. This is a @f$ (n \times 3)
 *   @f$ Eigen matrix. Here, @f$ n @f$ is the number of particles.
 *  @param[in] centeredTargetPnts @f$ (n \times 3) @f$ Eigen matrix of the
 *   candidate/test system (or left system), centered with respect to the
 *   centroid.
 *  @param[in] quat The Eigen vector of length 4, for the quaternion denoting
 *   the rotation.
 *  @param[in] nop The number of particles.
 *  @param[in] scale The scale factor
 *  @return the least RMSD.
 */
double absor::getRMSD(const Eigen::MatrixXd &centeredRefPnts,
                      const Eigen::MatrixXd &centeredTargetPnts,
                      const Eigen::VectorXd &quat,
                      std::vector<double> &rmsdList, int nop, double scale) {
  return residuals(centeredRefPnts, centeredTargetPnts, quat.data(), rmsdList, nop, scale,
                   seams::product::mode());
} // end of function
