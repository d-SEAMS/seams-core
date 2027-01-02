//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <rdf.hpp>

#include <generic.hpp>
#include <image_row.hpp>
#include <neighbours.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>

#include <algorithm>
#include <vector>

namespace {

// Volume between two spheres. A difference of cubes loses the digits of a
// thin shell, and r1 - r0 carries the rounding of both radii, so the caller
// passes the width.
double shellVolume(double r0, double r1, double width) {
  return 4.0 * gen::pi * width * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
}

} // namespace

/**
 * @details Partial g_IJ(r) for one frame. Distances are the dump
 *  minimum image. Each unordered I-J pair is counted once. The
 *  spherical-shell ideal-gas count uses nneigh::dumpVolume.
 */
rdf::PartialRdf rdf::partialRdf(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeI,
    int typeJ, double rmax, int nbins) {
  PartialRdf out;
  out.rmax = rmax;
  out.typeI = typeI;
  out.typeJ = typeJ;
  if (nbins < 1) {
    nbins = 1;
  }
  out.binwidth = (rmax > 0.0) ? rmax / static_cast<double>(nbins) : 0.0;
  out.volume = nneigh::dumpVolume(yCloud);
  out.r.assign(static_cast<std::size_t>(nbins), 0.0);
  out.g.assign(static_cast<std::size_t>(nbins), 0.0);
  out.count.assign(static_cast<std::size_t>(nbins), 0);
  for (int ibin = 0; ibin < nbins; ++ibin) {
    out.r[static_cast<std::size_t>(ibin)] =
        out.binwidth * (static_cast<double>(ibin) + 0.5);
  }

  for (const auto &pt : yCloud.pts) {
    if (pt.type == typeI) {
      ++out.nI;
    }
    if (pt.type == typeJ) {
      ++out.nJ;
    }
  }

  if (rmax <= 0.0 || yCloud.box.size() < 3 || yCloud.nop == 0) {
    return out;
  }

  linkcell::PairCsr pairs;
  nneigh::halfPairs(rmax, yCloud, typeI, typeJ, pairs);
  const gen::ImageRow images(yCloud);
  std::vector<int> partners;
  std::vector<double> xyz;
  std::vector<double> row;
  std::vector<int> bin;
  for (std::size_t i = 0; i + 1 < pairs.offsets.size(); ++i) {
    const auto &pi = yCloud.pts[i];
    if (pi.type != typeI && pi.type != typeJ) {
      continue;
    }
    const int other = pi.type == typeI ? typeJ : typeI;
    const auto first = pairs.cols.begin() + pairs.offsets[i];
    const auto last = pairs.cols.begin() + pairs.offsets[i + 1];
    partners.resize(static_cast<std::size_t>(last - first));
    std::size_t n = 0;
    for (auto partner = first; partner != last; ++partner) {
      partners[n] = *partner;
      n += yCloud.pts[static_cast<std::size_t>(*partner)].type == other ? 1 : 0;
    }
    if (n == 0) {
      continue;
    }
    xyz.resize(3 * n);
    for (std::size_t k = 0; k < n; ++k) {
      const auto &p = yCloud.pts[static_cast<std::size_t>(partners[k])];
      xyz[3 * k] = p.x;
      xyz[3 * k + 1] = p.y;
      xyz[3 * k + 2] = p.z;
    }
    row.resize(n);
    bin.resize(n + 8);
    const double at[3] = {pi.x, pi.y, pi.z};
    if (!images.squared(at, xyz.data(), n, row.data())) {
      for (std::size_t k = 0; k < n; ++k) {
        row[k] = gen::periodicDistSq(images.box(), yCloud, static_cast<int>(i), partners[k]);
      }
    }
    for (double &d : row) {
      d = rgsafemath::sqrt_inline(d);
    }
    rgsafemath::lanes::line_bins(row.data(), static_cast<int>(n), 0.0, out.binwidth, nbins,
                                 bin.data());
    for (std::size_t k = 0; k < n; ++k) {
      if (row[k] <= rmax) {
        out.count[static_cast<std::size_t>(std::min(bin[k], nbins - 1))] += 1;
      }
    }
  }

  for (int ibin = 0; ibin < nbins; ++ibin) {
    const double r0 = out.binwidth * static_cast<double>(ibin);
    const double r1 = out.binwidth * static_cast<double>(ibin + 1);
    const double shell = shellVolume(r0, r1, out.binwidth);
    if (shell <= 0.0 || out.volume <= 0.0) {
      continue;
    }
    double denom = 0.0;
    if (typeI == typeJ) {
      if (out.nI < 2) {
        continue;
      }
      denom = 0.5 * static_cast<double>(out.nI) *
              static_cast<double>(out.nI - 1);
    } else {
      if (out.nI < 1 || out.nJ < 1) {
        continue;
      }
      denom = static_cast<double>(out.nI) * static_cast<double>(out.nJ);
    }
    const double ideal = denom * shell / out.volume;
    if (ideal <= 0.0) {
      continue;
    }
    out.g[static_cast<std::size_t>(ibin)] =
        static_cast<double>(out.count[static_cast<std::size_t>(ibin)]) / ideal;
  }
  return out;
}

namespace {

double typeJDensity(const rdf::PartialRdf &h) {
  if (h.volume <= 0.0) {
    return 0.0;
  }
  return static_cast<double>(h.nJ) / h.volume;
}

double neighbourDensity(const rdf::PartialRdf &h, double rhoJ) {
  if (h.typeI != h.typeJ) {
    return rhoJ;
  }
  if (h.nJ < 2) {
    return 0.0;
  }
  return rhoJ * (static_cast<double>(h.nJ - 1) / static_cast<double>(h.nJ));
}

} // namespace

/**
 * @details Discrete running integral 4 pi rho_J int_0^r s^2 g(s) ds
 *  with rho_J = nJ / volume for unlike species and (nJ - 1) / volume
 *  for like species. Each bin is a spherical shell of width
 *  binwidth, the same shell used to normalize g. The value at bin i
 *  is the CN at the outer edge of that bin. Unlike I-J with one
 *  unordered pair therefore integrates to 1 / nI at rmax.
 */
std::vector<double> rdf::runningCN(const PartialRdf &h) {
  return runningCN(h, typeJDensity(h));
}

/**
 * @details Discrete running integral 4 pi rho_J int_0^r s^2 g(s) ds.
 *  Each bin contributes a spherical shell of width binwidth. The
 *  value at bin i is the CN at the outer edge of that bin.
 */
std::vector<double> rdf::runningCN(const PartialRdf &h, double rhoJ) {
  std::vector<double> cn(h.g.size(), 0.0);
  const double density = neighbourDensity(h, rhoJ);
  if (h.binwidth <= 0.0 || density == 0.0) {
    return cn;
  }
  double acc = 0.0;
  for (std::size_t i = 0; i < h.g.size(); ++i) {
    const double r0 = h.binwidth * static_cast<double>(i);
    const double r1 = h.binwidth * static_cast<double>(i + 1);
    acc += density * h.g[i] * shellVolume(r0, r1, h.binwidth);
    cn[i] = acc;
  }
  return cn;
}

/**
 * @details First local maximum of g, then the first local minimum after
 *  that peak. A confirmed minimum needs a descent and a later rise.
 *  Monotonic or empty histograms return -1. No default radius.
 */
int rdf::firstMinimumBin(const PartialRdf &h) {
  const int n = static_cast<int>(h.g.size());
  if (n < 3) {
    return -1;
  }
  int i = 0;
  while (i + 1 < n && h.g[static_cast<std::size_t>(i + 1)] >=
                           h.g[static_cast<std::size_t>(i)]) {
    ++i;
  }
  const int imax = i;
  if (imax >= n - 1) {
    return -1;
  }
  i = imax;
  while (i + 1 < n && h.g[static_cast<std::size_t>(i + 1)] <=
                           h.g[static_cast<std::size_t>(i)]) {
    ++i;
  }
  if (i == imax || i + 1 >= n) {
    return -1;
  }
  return i;
}

/**
 * @details Site-site CN up to rMax. Partial last bins are cut at rMax.
 *  rMax is a caller input; this function does not pick a first
 *  minimum. The density uses the neighbour population of the RDF.
 */
double rdf::coordinationNumber(const PartialRdf &h, double rMax) {
  return coordinationNumber(h, rMax, typeJDensity(h));
}

/**
 * @details Site-site CN up to rMax. Partial last bins are cut at rMax.
 */
double rdf::coordinationNumber(const PartialRdf &h, double rMax,
                               double rhoJ) {
  const double density = neighbourDensity(h, rhoJ);
  if (rMax <= 0.0 || h.binwidth <= 0.0 || density == 0.0 || h.g.empty()) {
    return 0.0;
  }
  double cn = 0.0;
  for (std::size_t i = 0; i < h.g.size(); ++i) {
    const double r0 = h.binwidth * static_cast<double>(i);
    if (r0 >= rMax) {
      break;
    }
    double r1 = h.binwidth * static_cast<double>(i + 1);
    double width = h.binwidth;
    if (r1 > rMax) {
      r1 = rMax;
      width = rMax - r0;
    }
    cn += density * h.g[i] * shellVolume(r0, r1, width);
  }
  return cn;
}
