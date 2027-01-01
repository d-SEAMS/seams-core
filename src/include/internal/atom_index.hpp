// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace molSys {

// The cloud index of an atom ID, or -1. The IDs of a frame go to a table when
// none is negative and the largest is below limit.
class AtomIndex {
  using Cloud = PointCloud<Point<double>, double>;

public:
  AtomIndex(const Cloud &cloud, std::int64_t limit, [[maybe_unused]] bool wide) : cloud_(cloud) {
    int least = 0;
    int most = 0;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) reduction(min : least) reduction(max : most) if (wide)
#endif
    for (int i = 0; i < cloud.nop; ++i) {
      const int id = cloud.pts[static_cast<std::size_t>(i)].atomID;
      least = std::min(least, id);
      most = std::max(most, id);
    }
    if (least == 0 && most > 0 && most < limit) {
      index_.assign(static_cast<std::size_t>(most) + 1, -1);
      for (int i = 0; i < cloud.nop; ++i) {
        index_[static_cast<std::size_t>(cloud.pts[static_cast<std::size_t>(i)].atomID)] = i;
      }
    }
  }

  int operator()(int id) const {
    if (!index_.empty()) {
      const auto i = static_cast<std::size_t>(id);
      return i < index_.size() ? index_[i] : -1;
    }
    const auto it = cloud_.idIndexMap.find(id);
    return it == cloud_.idIndexMap.end() ? -1 : it->second;
  }

private:
  const Cloud &cloud_;
  std::vector<int> index_;
};

} // namespace molSys
