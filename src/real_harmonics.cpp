// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

#include <real_harmonics.hpp>

#include <cstddef>
#include <vector>

#include <rgsafemath_lanes.hpp>

#define RGSAFEMATH_LANES_EACH "real_rows_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

void seams::harmonics::RealRows::operator()(const double *x, const double *y, const double *z,
                                            std::size_t n, std::vector<double> &scratch,
                                            double *rows) const {
  scratch.resize(degrees_ * degrees_ * rgsafemath::lanes::widest);
  RGSAFEMATH_LANES_PICK(seams::harmonics,
                        realRows(degrees_, rise_.data(), drop_.data(), sector_.data(), x, y, z, n,
                                 scratch.data(), rows))
}
