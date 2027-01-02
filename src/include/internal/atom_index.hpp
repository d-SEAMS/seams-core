// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>
#include <team_run.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace molSys {

// Whether a mask of atoms takes atom i. Without a mask every atom is taken.
inline bool taken(const std::vector<char> *mask, int i) {
  const auto at = static_cast<std::size_t>(i);
  return mask == nullptr || (at < mask->size() && (*mask)[at] != 0);
}

// The cloud index of an atom ID, or -1. The IDs of a frame go to a table when
// none is negative and the largest is below limit.
class AtomIndex {
  using Cloud = PointCloud<Point<double>, double>;

public:
  // With wide a team looks for the largest ID.
  AtomIndex(const Cloud &cloud, std::int64_t limit, bool wide) : cloud_(cloud) {
    const auto atoms = static_cast<std::size_t>(std::max(cloud.nop, 0));
    const seams::team::Chunks chunks(atoms, wide ? 2048 : atoms);
    std::vector<std::pair<int, int>> ranges(chunks.count());
    seams::team::run({ranges.size()}, [&](std::size_t, std::size_t chunk, int) {
      std::pair<int, int> range;
      const std::size_t end = chunks.end(chunk);
      for (std::size_t i = chunks.begin(chunk); i < end; ++i) {
        const int id = cloud.pts[i].atomID;
        range = {std::min(range.first, id), std::max(range.second, id)};
      }
      ranges[chunk] = range;
    });
    int least = 0;
    int most = 0;
    for (const auto &[lowest, highest] : ranges) {
      least = std::min(least, lowest);
      most = std::max(most, highest);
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
