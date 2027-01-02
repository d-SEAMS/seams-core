// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_EIGEN_PRODUCTS_HPP_
#define SEAMS_EIGEN_PRODUCTS_HPP_

//! @file eigen_products.hpp
//! Products of three-vectors that Eigen stores, on the kernels of rgsafemath.

#include <Eigen/Core>
#include <rgsafemath_geometry.hpp>

namespace seams::eigen3 {

inline double squared(const Eigen::Vector3d &v) {
  return rgsafemath::geometry::squared3(v[0], v[1], v[2]);
}

inline double norm(const Eigen::Vector3d &v) {
  return rgsafemath::geometry::norm3(v[0], v[1], v[2]);
}

//! m times v. Eigen stores m by columns, which are the rows of its transpose.
inline Eigen::Vector3d times(const Eigen::Matrix3d &m, const Eigen::Vector3d &v) {
  double columns[3][3];
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      columns[j][i] = m(i, j);
    }
  }
  Eigen::Vector3d out;
  rgsafemath::geometry::apply_transposed3(columns, v.data(), out.data());
  return out;
}

} // namespace seams::eigen3

#endif // SEAMS_EIGEN_PRODUCTS_HPP_
