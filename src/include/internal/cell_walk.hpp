//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
//-----------------------------------------------------------------------------------
#pragma once

#include <cutoff_frame.hpp>
#include <exact_predicate.hpp>
#include <index_range.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#include <rgsafemath_geometry.hpp>

// The neighbours of one atom at a time, for a frame with more pairs than the
// 32-bit offsets of a list can count.

namespace seams::exact {

// Rows of an orthorhombic frame, read from the cells around an atom and not
// kept. They hold the pairs that nneigh::orthoFullCsr lists: the points are
// folded into the box in the same way, and CutoffTest settles what rounding
// leaves open.
class CellWalk {
public:
  // which names the atoms that take part, all of them when it is null. The box
  // has three positive edges. The points stay where they are while rows are
  // read.
  CellWalk(const Cloud &cloud, const std::vector<int> *which, double cutoff)
      : pts_(cloud.pts.data()), edge_{cloud.box[0], cloud.box[1], cloud.box[2]},
        test_(cutoff, Lattice{edge_[0], edge_[1], edge_[2]},
              std::max({edge_[0], edge_[1], edge_[2]}), pts_) {
    const int n = which == nullptr ? cloud.nop : static_cast<int>(which->size());
    // No more cells than atoms, so memory follows the atoms however large the
    // box is. A small frame may still fill a grid of kSmallGrid cells. Three
    // counts of kMaxAxis multiply without overflow.
    const int most = std::max(n, kSmallGrid);
    for (std::size_t d = 0; d < 3; ++d) {
      cells_[d] = test_.cellsAlong(edge_[d], std::min(most, kMaxAxis));
    }
    seams::coarsenUntilFits(cells_[0], cells_[1], cells_[2], 1, most);

    const auto eachAtom = [&](auto &&take) {
      for (int k = 0; k < n; ++k) {
        const int id = which == nullptr ? k : (*which)[static_cast<std::size_t>(k)];
        const Vec r = folded(id);
        take(id, r, cellAt(along(r, 0), along(r, 1), along(r, 2)));
      }
    };
    // A counting sort by cell. begin_[c] first counts the atoms of cell c, then
    // holds the end of their slots, and comes down to the first of them as each
    // atom takes one.
    begin_.assign(cellAt(cells_[0] - 1, cells_[1] - 1, cells_[2] - 1) + 2, 0);
    eachAtom([&](int, const Vec &, std::size_t c) { ++begin_[c]; });
    std::partial_sum(begin_.begin(), begin_.end(), begin_.begin());
    ids_.resize(static_cast<std::size_t>(n));
    xyz_.resize(static_cast<std::size_t>(n));
    eachAtom([&](int id, const Vec &r, std::size_t c) {
      const auto slot = static_cast<std::size_t>(--begin_[c]);
      ids_[slot] = id;
      xyz_[slot] = r;
    });
  }

  // The neighbours of atom i, each once and in no particular order.
  void row(int i, std::vector<int> &out) const {
    out.clear();
    const Vec r = folded(i);
    // The cells next to that of i along each edge, and its own. With two along
    // an edge the other one lies on both sides, and with one there is no other,
    // so each is read once. The nearest image of an atom decides.
    std::array<std::array<int, 3>, 3> near{};
    std::array<std::size_t, 3> width{};
    for (std::size_t d = 0; d < 3; ++d) {
      const int count = cells_[d];
      const int before = along(r, d) + count - 1;
      width[d] = static_cast<std::size_t>(std::min(count, 3));
      for (std::size_t k = 0; k < width[d]; ++k) {
        near[d][k] = (before + static_cast<int>(k)) % count;
      }
    }
    for (std::size_t x = 0; x < width[0]; ++x) {
      for (std::size_t y = 0; y < width[1]; ++y) {
        for (std::size_t z = 0; z < width[2]; ++z) {
          const std::size_t c = cellAt(near[0][x], near[1][y], near[2][z]);
          for (int slot = begin_[c]; slot < begin_[c + 1]; ++slot) {
            const Vec &s = xyz_[static_cast<std::size_t>(slot)];
            double nearest[3];
            for (std::size_t d = 0; d < 3; ++d) {
              const double apart = std::fabs(r[d] - s[d]);
              nearest[d] = std::min(apart, edge_[d] - apart);
            }
            const double d2 = rgsafemath::geometry::dot3(nearest, nearest);
            if (test_.hit(d2, ids_.data(), i, slot)) {
              const int j = ids_[static_cast<std::size_t>(slot)];
              if (j != i) {
                out.push_back(j);
              }
            }
          }
        }
      }
    }
  }

private:
  using Vec = std::array<double, 3>;

  static constexpr int kSmallGrid = 4096;
  static constexpr int kMaxAxis = 1 << 20;

  Vec folded(int i) const noexcept {
    const auto &p = pts_[static_cast<std::size_t>(i)];
    return {fold(p.x, edge_[0]), fold(p.y, edge_[1]), fold(p.z, edge_[2])};
  }

  // The cell of a folded point along one edge. The far face belongs to the
  // last cell. A coordinate that is not a number is in no pair and may sit
  // anywhere.
  int along(const Vec &r, std::size_t d) const noexcept {
    const double at = std::min(r[d] / edge_[d] * static_cast<double>(cells_[d]),
                               static_cast<double>(cells_[d] - 1));
    return at > 0.0 ? static_cast<int>(at) : 0;
  }

  std::size_t cellAt(int x, int y, int z) const noexcept {
    return (static_cast<std::size_t>(x) * static_cast<std::size_t>(cells_[1]) +
            static_cast<std::size_t>(y)) *
               static_cast<std::size_t>(cells_[2]) +
           static_cast<std::size_t>(z);
  }

  const molSys::Point<double> *pts_;
  Vec edge_;
  CutoffTest test_;
  std::array<int, 3> cells_{};
  std::vector<int> begin_;
  std::vector<int> ids_;
  std::vector<Vec> xyz_;
};

} // namespace seams::exact

namespace chill {

// chillPlusPublishedCutoff with the rows of a CellWalk in place of a list, as
// it classifies a frame that no list can hold. For tests, which compare the
// two on frames of any size. False for a tilted box.
bool chillPlusRowByRow(seams::exact::Cloud &yCloud, double cutoff, int typeI);

} // namespace chill
