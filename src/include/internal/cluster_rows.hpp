// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <mol_sys.hpp>

#include <vector>

namespace clump {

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
