// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <bop.hpp>

namespace chill {

// Labels along the interface comparison. Each column changes one part
// of the published rule, ending at the open-edge whole-shell rule.
struct RuleLabels {
  int shell = 0;
  molSys::atom_state_type published = molSys::atom_state_type::water;
  molSys::atom_state_type noTest = molSys::atom_state_type::water;
  molSys::atom_state_type shellClosed = molSys::atom_state_type::water;
  molSys::atom_state_type ovito = molSys::atom_state_type::water;
};

std::vector<RuleLabels> compareChillPlus(
    molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<std::vector<int>> &rows);

// Published CHILL+ on the rows of a list by atom ID, with the bonds. A site at
// the place of its atom does not count, as in chillPlusFromCsr.
void chillPlusFromRows(molSys::PointCloud<molSys::Point<double>, double> &cloud,
                       const std::vector<std::vector<int>> &rows);

// Store the published labels in the cloud and return the OVITO labels.
// Only the published rule writes bonds, and only on request.
std::vector<molSys::atom_state_type> bothChillPlusCsr(
    molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<int> &offsets, const std::vector<int> &cols, bool keepBonds);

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
