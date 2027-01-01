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
#include <eigen_products.hpp>
#include <frame_fit.hpp>
#include <ozaki.hpp>

#include <citations_registry.hpp>
#include <rgsafemath.hpp>

#include <cmath>
#include <limits>
#include <vector>

namespace {
using Columns = Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic,
                                               Eigen::Dynamic, Eigen::ColMajor>>;

double scaledNorm(const double *x, Eigen::Index n) {
  if (n == 0) return 0.0;
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  return rgsafemath_blue_norm2(x, static_cast<std::size_t>(n));
}

// Keep the covariance and its trace in range. A binary rescaling is exact
// for normal results and does not change the rotation.
Eigen::MatrixXd centeredForFit(const Eigen::MatrixXd &points, int &exponent) {
  const double peak = points.cwiseAbs().maxCoeff();
  exponent = 0;
  if (peak > 0 && (peak < 0x1p-400 || peak > 0x1p400)) {
    std::frexp(peak, &exponent);
    return absor::centerWRTcentroid(
        points.unaryExpr([exponent](double x) { return std::ldexp(x, -exponent); }));
  }
  return absor::centerWRTcentroid(points);
}

void copyCovariance(const Eigen::MatrixXd &s, double (&h)[3][3]) {
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      h[i][j] = s(i, j);
    }
  }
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
      targetPoints.cols() != 3 || !refPoints.allFinite() || !targetPoints.allFinite()) {
    return 1;
  }

  int refExponent, targetExponent;
  const Eigen::MatrixXd ref = centeredForFit(refPoints, refExponent);
  const Eigen::MatrixXd target = centeredForFit(targetPoints, targetExponent);
  double h[3][3];
  copyCovariance(calcMatrixS(ref, target, nop, 3), h);
  const seams::fit::Spectrum fit(h);
  const double ratio = calcScaleFactor(ref, target, nop);
  if (!std::isfinite(fit.value[fit.largest]) || !std::isfinite(ratio)) {
    return 1;
  }
  const double originalScale = std::ldexp(ratio, refExponent - targetExponent);
  if (!std::isfinite(originalScale)) {
    return 1;
  }
  fit.quaternion(fit.largest, quat.data());
  scale = originalScale;
  rmsd = getRMSD(ref, target, Eigen::Map<const Eigen::Vector4d>(quat.data()),
                 rmsdList, nop, ratio);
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
  // The default layout exposes each input column as a contiguous dot
  // operand. A row-major build packs each matrix once through Eigen::Ref.
  const auto productMode = seams::product::mode();
  if (nop <= 0 || dim <= 0) {
    return Eigen::MatrixXd::Zero(centeredTargetPnts.cols(), centeredRefPnts.cols());
  }
  const Columns left(centeredTargetPnts), right(centeredRefPnts);
  Eigen::MatrixXd S(dim, dim);
  for (int j = 0; j < dim; ++j) {
    for (int i = 0; i < dim; ++i) {
      S(i, j) = seams::product::realDotValue(left.col(i).data(), right.col(j).data(),
                                             nop, productMode);
    }
  }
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
  copyCovariance(S, h);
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
  if (pointSet.rows() == 0) {
    return pointSet;
  }
  Eigen::MatrixXd out = pointSet;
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
    column.array() -= seams::product::reduce(values.data(), n, sum) / n;
  }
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
  return scaledNorm(rightSys.data(), rightSys.size()) /
         scaledNorm(leftSys.data(), leftSys.size());
} // end of function

/**
 *  @details Get a \f$ (3 \times 3) \f$ rotation matrix from
 *   a unit quaternion.
 *  @param[in] quat The Eigen vector of length 4, for the input quaternion.
 *  @return the rotation matrix.
 */
Eigen::MatrixXd absor::quat2RotMatrix(const Eigen::VectorXd &quat) {
  //
  const double unit[4] = {quat(0), quat(1), quat(2), quat(3)};
  double rows[3][3];
  rgsafemath::geometry::quaternion_matrix(unit, rows);
  Eigen::MatrixXd R(3, 3);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      R(i, j) = rows[i][j];
    }
  }

  // return the rotation matrix
  return R;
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
  const Eigen::Matrix3d rotation = absor::quat2RotMatrix(quat);
  const auto product = seams::product::mode();
  rmsdList.resize(static_cast<std::size_t>(nop));
  for (int i = 0; i < nop; ++i) {
    const Eigen::Vector3d target = centeredTargetPnts.row(i).transpose();
    const Eigen::Vector3d error =
        centeredRefPnts.row(i).transpose() - scale * seams::eigen3::times(rotation, target);
    const double sq = product == seams::product::Mode::Fp64
                          ? seams::eigen3::squared(error)
                          : seams::product::realDotValue(error.data(), error.data(), 3, product);
    rmsdList[static_cast<std::size_t>(i)] =
        sq >= std::numeric_limits<double>::min() && std::isfinite(sq) ? rgsafemath::sqrt_inline(sq)
                                                                      : scaledNorm(error.data(), 3);
  }
  return scaledNorm(rmsdList.data(), nop) / rgsafemath::sqrt_inline(static_cast<double>(nop));
} // end of function
