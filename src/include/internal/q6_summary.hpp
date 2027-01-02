// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
#pragma once

#include <percentile.hpp>
#include <rgsafemath.hpp>

#include <cmath>
#include <cstddef>
#include <vector>

namespace seams::rows {

// Consume the q6-bar row only after the caller has saved any per-site
// results. Capture membership before compaction and median selection.
inline void q6Summary(std::vector<double> &values, double cut, double *mean,
                      double *p50, int *ice, std::vector<char> *mask = nullptr) {
  if (mask) {
    mask->resize(values.size());
  }
  int count = 0;
  std::size_t kept = 0;
  for (std::size_t i = 0; i < values.size(); ++i) {
    const double q = values[i];
    const bool finite = std::isfinite(q);
    const bool solid = finite && q > cut;
    count += solid;
    if (mask) {
      (*mask)[i] = solid;
    }
    if (finite) {
      values[kept++] = q;
    }
  }
  if (ice) {
    *ice = count;
  }
  if (mean) {
    *mean = kept == 0 ? 0.0 : rgsafemath::mean2(values.data(), kept);
  }
  if (p50) {
    values.resize(kept);
    *p50 = median(values);
  }
}

} // namespace seams::rows
