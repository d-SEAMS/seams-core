// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_CENTRED_HPP_
#define SEAMS_CENTRED_HPP_

//! @file centred.hpp
//! A series less its mean, for the sums of a variance or a line fit.

#include <utility>
#include <vector>

#include <rgsafemath.hpp>

namespace seams::rows {

//! The differences from the mean of a series that is not empty, and the mean.
inline std::pair<std::vector<double>, double> centred(const std::vector<double> &series) {
  const double mean =
      rgsafemath::sum_plain(series.data(), series.size()) / static_cast<double>(series.size());
  std::vector<double> apart(series.size());
  for (std::size_t i = 0; i < series.size(); ++i) {
    apart[i] = series[i] - mean;
  }
  return {std::move(apart), mean};
}

} // namespace seams::rows

#endif // SEAMS_CENTRED_HPP_
