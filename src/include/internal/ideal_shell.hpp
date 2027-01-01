// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <local_symmetry.hpp>

#include <array>
#include <cstddef>

namespace symm {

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
