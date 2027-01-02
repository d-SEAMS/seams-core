// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <linkcell.hpp>
#include <mol_sys.hpp>

#include <string_view>
#include <vector>

namespace nneigh {

// The row-grid API returns a typed status. The pair CSR call returns
// 1 for every failure, with the reason in the exception message.
inline constexpr char kBadCell[] = "singular or non-positive cell";

inline bool badCell(const linkcell::Error &error) noexcept {
  return error.status() == LC_STATUS_BAD_CELL || std::string_view(error.what()) == kBadCell;
}

// Each selected contact appears once, on the lower cloud index. A
// missing box leaves no edges. The mask has one flag per cloud point.
linkcell::PairCsr selectedHalfPairs(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    double cutoff, const std::vector<int> &mask);

// The CV rebuild needs self-first rows even for unselected atoms.
// It can retry a bad cell, but must report a mesh that is too fine.
void refillSelectedRows(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                        double cutoff, std::vector<std::vector<int>> &rows,
                        const std::vector<int> &mask, int width);

} // namespace nneigh
