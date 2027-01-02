// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <local_symmetry.hpp>
#include <rgsafemath.hpp>

#include <array>
#include <cstddef>

namespace symm {

using Tetrahedron = Eigen::Matrix<double, 4, 3, Eigen::ColMajor>;

// Vertex zero shares a positive coordinate with each of the other
// vertices in axis order. The ice matcher uses that correspondence.
inline Tetrahedron idealTetrahedron(double radius) {
  const double s = radius / rgsafemath::sqrt_inline(3.0);
  Tetrahedron vertices;
  vertices << s, s, s, s, -s, -s, -s, s, -s, -s, -s, s;
  return vertices;
}

// Both matchers read the same templates. Constructing a cage just to
// compare its atom count costs more than matching a small ring.
inline const Eigen::MatrixXd &idealShell(Kind kind) {
  static const auto table = [] {
    std::array<Eigen::MatrixXd, kTemplateCount> rows;
    for (std::size_t i = 0; i < rows.size(); ++i) {
      rows[i] = points(static_cast<Kind>(i));
    }
    return rows;
  }();
  return table[static_cast<std::size_t>(kind)];
}

} // namespace symm
