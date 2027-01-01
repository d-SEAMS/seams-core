// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>

#include <cstddef>
#include <utility>
#include <vector>

namespace clump {

// Roots store the negative size. Every other entry points to a parent.
class Components {
public:
  explicit Components(std::size_t n) : tree_(n, -1) {}

  int root(int i) {
    int r = i;
    while (tree_[static_cast<std::size_t>(r)] >= 0) {
      r = tree_[static_cast<std::size_t>(r)];
    }
    while (i != r) {
      i = std::exchange(tree_[static_cast<std::size_t>(i)], r);
    }
    return r;
  }

  // Equal sizes keep the root of the first argument.
  int join(int a, int b) {
    a = root(a);
    b = root(b);
    if (a != b) {
      if (tree_[static_cast<std::size_t>(a)] > tree_[static_cast<std::size_t>(b)]) {
        std::swap(a, b);
      }
      tree_[static_cast<std::size_t>(a)] += tree_[static_cast<std::size_t>(b)];
      tree_[static_cast<std::size_t>(b)] = a;
    }
    return a;
  }

  int sizeIfRoot(int i) const {
    const int entry = tree_[static_cast<std::size_t>(i)];
    return entry < 0 ? -entry : 0;
  }

private:
  std::vector<int> tree_;
};

struct Domain;

// Count the largest domain among the selected in-slice atoms. The
// selection contains cloud indices, regardless of the atom IDs.
Domain cutoffDomain(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                    double cutoff, const std::vector<int> &selection);

// Full symmetric CSR, one row per mask entry, in cloud indices. The
// largest masked component comes back in increasing cloud order.
std::vector<int> largestComponent(const std::vector<int> &offsets,
                                  const std::vector<int> &cols,
                                  const std::vector<char> &mask);

} // namespace clump
