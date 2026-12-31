//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <density.hpp>

#include <generic.hpp>
#include <neighbours.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>

#include <algorithm>
#include <cmath>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

double axisCoord(const molSys::Point<double> &p, int axis) {
  if (axis == 0) {
    return p.x;
  }
  if (axis == 1) {
    return p.y;
  }
  return p.z;
}

// Face area conjugate to axis: |det H| / L_axis, i.e. ly*lz for x.
double faceArea(const Cloud &yCloud, int axis) {
  double lengths[3] = {0.0, 0.0, 0.0};
  nneigh::dumpCellLengths(yCloud, lengths);
  if (axis < 0 || axis > 2 || lengths[axis] == 0.0) {
    return 0.0;
  }
  return nneigh::dumpVolume(yCloud) / lengths[axis];
}

site::DensityZ fillHistogram(const Cloud &yCloud,
                             const std::vector<double> &coords, int nbin,
                             int axis, int type) {
  site::DensityZ out;
  out.type = type;
  if (nbin < 1) {
    nbin = 1;
  }
  if (axis < 0 || axis > 2) {
    axis = 2;
  }

  double lo = 0.0;
  double span = 0.0;
  if (static_cast<int>(yCloud.boxLow.size()) > axis) {
    lo = yCloud.boxLow[static_cast<std::size_t>(axis)];
  }
  if (static_cast<int>(yCloud.box.size()) > axis) {
    span = yCloud.box[static_cast<std::size_t>(axis)];
  }
  if (span < 0.0) {
    span = 0.0;
  }
  const double dz = span / static_cast<double>(nbin);
  const double area = faceArea(yCloud, axis);
  const double slab = area * dz;

  out.z.assign(static_cast<std::size_t>(nbin), 0.0);
  out.rho.assign(static_cast<std::size_t>(nbin), 0.0);
  for (int ibin = 0; ibin < nbin; ++ibin) {
    out.z[static_cast<std::size_t>(ibin)] =
        lo + dz * (static_cast<double>(ibin) + 0.5);
  }

  if (dz <= 0.0) {
    return out;
  }

  // One bin before the first and one past the last take what lies outside.
  std::vector<int> count(static_cast<std::size_t>(nbin) + 2, 0);
  constexpr int kBatch = 512;
  int bins[kBatch];
  for (std::size_t first = 0; first < coords.size(); first += kBatch) {
    const int n = static_cast<int>(std::min<std::size_t>(kBatch, coords.size() - first));
    rgsafemath::lanes::line_bins(coords.data() + first, n, lo, dz, nbin, bins);
    for (int k = 0; k < n; ++k) {
      ++count[static_cast<std::size_t>(bins[k] + 1)];
    }
  }
  if (count.back() > 0) {
    // The quotient of a coordinate on the upper face can round up to nbin.
    const double top = lo + span;
    count[static_cast<std::size_t>(nbin)] +=
        static_cast<int>(std::count_if(coords.begin(), coords.end(), [&](double c) {
          return c <= top && rgsafemath::floor_inline((c - lo) / dz) >= nbin;
        }));
  }

  if (slab <= 0.0) {
    return out;
  }
  for (int ibin = 0; ibin < nbin; ++ibin) {
    out.rho[static_cast<std::size_t>(ibin)] =
        static_cast<double>(count[static_cast<std::size_t>(ibin) + 1]) / slab;
  }
  return out;
}

} // namespace

site::DensityZ site::densityZ(const Cloud &yCloud, int typeI, int nbin,
                              int axis) {
  if (axis < 0 || axis > 2) {
    axis = 2;
  }
  std::vector<double> coords;
  coords.reserve(yCloud.pts.size());
  for (const auto &pt : yCloud.pts) {
    if (typeI != 0 && pt.type != typeI) {
      continue;
    }
    coords.push_back(axisCoord(pt, axis));
  }
  return fillHistogram(yCloud, coords, nbin, axis, typeI);
}

site::DensityZ site::densityZ(const Cloud &yCloud, const Table &table,
                              Kind kind, int nbin, int axis) {
  if (axis < 0 || axis > 2) {
    axis = 2;
  }
  const auto idx = indicesOf(yCloud, table, kind);
  std::vector<double> coords;
  coords.reserve(idx.size());
  for (int i : idx) {
    if (i < 0 || i >= static_cast<int>(yCloud.pts.size())) {
      continue;
    }
    coords.push_back(axisCoord(yCloud.pts[static_cast<std::size_t>(i)], axis));
  }
  return fillHistogram(yCloud, coords, nbin, axis, 0);
}
