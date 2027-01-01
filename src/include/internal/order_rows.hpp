// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <bop.hpp>

namespace chill {

// Full, directed rows for all atoms of this frame at the given cutoff.
// A species restriction may require its own list.
SteinhardtQl q6FromFullCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud, double cutoff,
    int typeI, const std::vector<int> &offsets, const std::vector<int> &cols);

} // namespace chill
