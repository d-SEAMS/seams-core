// Copyright (c) d-SEAMS developers
#pragma once

#include <mol_sys.hpp>

#include <algorithm>

namespace dseams_test {

// Whether two clouds have the same frame, cell and atoms, bit for bit.
inline bool sameCloud(const molSys::PointCloud<molSys::Point<double>, double> &a,
                      const molSys::PointCloud<molSys::Point<double>, double> &b) {
  return a.nop == b.nop && a.currentFrame == b.currentFrame && a.box == b.box &&
         a.boxLow == b.boxLow && a.boxEdges == b.boxEdges &&
         std::equal(a.pts.begin(), a.pts.end(), b.pts.begin(), b.pts.end(),
                    [](const auto &p, const auto &q) {
                      return p.x == q.x && p.y == q.y && p.z == q.z && p.type == q.type &&
                             p.atomID == q.atomID && p.molID == q.molID;
                    });
}

} // namespace dseams_test
