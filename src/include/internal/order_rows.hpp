// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <bop.hpp>

namespace chill {

// Compute local q4 and q6, with a separate request for each average.
// Unrequested averages need no storage in the C interfaces.
void q4q6Columns(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                 double cutoff, int typeI, bool bar4, bool bar6,
                 SteinhardtQl &q4, SteinhardtQl &q6);

// Full, directed rows for all atoms of this frame at the given cutoff.
// A species restriction may require its own list.
SteinhardtQl q6FromFullCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud, double cutoff,
    int typeI, const std::vector<int> &offsets, const std::vector<int> &cols);

} // namespace chill
