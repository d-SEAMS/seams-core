//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <brine_front.hpp>
#include <cell_axis.hpp>
#include <cluster_rows.hpp>

#include <franzblau.hpp>
#include <generic.hpp>
#include <neighbours.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>

#include <centred.hpp>
#include <rgsafemath.hpp>

namespace site {
namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

double fold(double z, double origin, double length) {
  if (length <= 0) {
    return z;
  }
  double u = (z - origin) / length;
  if (!(u >= 0 && u < 1)) {
    u -= rgsafemath::floor_inline(u);
  }
  if (u < 0) {
    u += 1;
  }
  if (u >= 1) {
    u = 0;
  }
  return origin + u * length;
}

double molalityOf(int nIon, int nWater, int ionsPerFormula) {
  if (nWater <= 0 || ionsPerFormula <= 0) {
    return 0;
  }
  const double formulas = static_cast<double>(nIon) / static_cast<double>(ionsPerFormula);
  const double kg = static_cast<double>(nWater) * kWaterMolarMassKg;
  return formulas / kg;
}

// The marked atoms near each other through the periodic cell, as rows of cloud
// indices in ascending order. A row can hold an atom a hair past the cutoff,
// so the caller tests the distance. Without a cell that repeats along all
// three axes a row holds every marked atom.
class Near {
public:
  Near(const Cloud &cloud, const std::vector<char> &marked, double cutoff) {
    for (std::size_t i = 0; i < marked.size(); ++i) {
      if (marked[i] != 0) {
        members_.push_back(static_cast<int>(i));
      }
    }
    listed_ = nneigh::orthoFullCsr(cloud, &members_, cutoff * (1.0 + 1e-9) + 1e-9, offsets_, cols_);
  }

  template <typename Visit> void each(int index, Visit visit) const {
    if (!listed_) {
      for (int other : members_) {
        if (other != index) {
          visit(other);
        }
      }
      return;
    }
    const auto row = static_cast<std::size_t>(index);
    for (int k = offsets_[row]; k < offsets_[row + 1]; ++k) {
      visit(cols_[static_cast<std::size_t>(k)]);
    }
  }

private:
  std::vector<int> members_;
  std::vector<int> offsets_;
  std::vector<int> cols_;
  bool listed_ = false;
};

} // namespace

ConcentrationProfile concentrationProfile(const Cloud &cloud, const std::vector<bool> &iceFlag,
                                          const std::vector<int> &waterIndices,
                                          const std::vector<int> &ionIndices, int nBins, int axis,
                                          int ionsPerFormula) {
  ConcentrationProfile profile;
  if (nBins < 1) {
    nBins = 1;
  }
  const seams::CellAxis across = seams::cellAxis(cloud, axis);
  const double origin = across.origin;
  const double length = across.length;
  profile.zOrigin = origin;
  profile.length = length;
  profile.binWidth = length > 0 ? length / static_cast<double>(nBins) : 0;
  profile.bins.resize(static_cast<std::size_t>(nBins));
  for (int i = 0; i < nBins; ++i) {
    auto &bin = profile.bins[static_cast<std::size_t>(i)];
    bin.zLo = origin + profile.binWidth * i;
    bin.zHi = bin.zLo + profile.binWidth;
    bin.zMid = 0.5 * (bin.zLo + bin.zHi);
  }
  auto place = [&](int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= cloud.pts.size()) {
      return -1;
    }
    if (profile.binWidth <= 0) {
      return 0;
    }
    const double z = fold(across.along(cloud.pts[static_cast<std::size_t>(index)]), origin, length);
    int bin = static_cast<int>(rgsafemath::floor_inline((z - origin) / profile.binWidth));
    if (bin < 0) {
      bin = 0;
    }
    if (bin >= nBins) {
      bin = nBins - 1;
    }
    return bin;
  };
  for (int water : waterIndices) {
    const int bin = place(water);
    if (bin < 0) {
      continue;
    }
    auto &slot = profile.bins[static_cast<std::size_t>(bin)];
    slot.nWater += 1;
    if (static_cast<std::size_t>(water) < iceFlag.size() && iceFlag[static_cast<std::size_t>(water)]) {
      slot.nIceWater += 1;
    }
  }
  for (int ion : ionIndices) {
    const int bin = place(ion);
    if (bin < 0) {
      continue;
    }
    profile.bins[static_cast<std::size_t>(bin)].nIon += 1;
  }
  for (auto &bin : profile.bins) {
    bin.iceFraction = bin.nWater > 0 ? static_cast<double>(bin.nIceWater) / static_cast<double>(bin.nWater)
                                     : 0;
    bin.molality = molalityOf(bin.nIon, bin.nWater, ionsPerFormula);
  }
  return profile;
}

FrontPair locateFronts(const ConcentrationProfile &profile, double cut) {
  FrontPair fronts;
  const int n = static_cast<int>(profile.bins.size());
  if (n == 0 || profile.length <= 0) {
    return fronts;
  }
  // Bins with no water are gaps between crystal planes, not liquid.
  // The front is located on the occupied bins only.
  std::vector<int> occupied;
  occupied.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    if (profile.bins[static_cast<std::size_t>(i)].nWater > 0) {
      occupied.push_back(i);
    }
  }
  const int m = static_cast<int>(occupied.size());
  if (m == 0) {
    return fronts;
  }
  std::vector<char> solid(static_cast<std::size_t>(m), 0);
  int nSolid = 0;
  for (int i = 0; i < m; ++i) {
    const auto &bin = profile.bins[static_cast<std::size_t>(occupied[static_cast<std::size_t>(i)])];
    solid[static_cast<std::size_t>(i)] = bin.iceFraction >= cut;
    nSolid += solid[static_cast<std::size_t>(i)] ? 1 : 0;
  }
  if (nSolid == 0) {
    return fronts;
  }
  const double origin = profile.zOrigin;
  const double length = profile.length;
  if (nSolid == m) {
    fronts.found = true;
    fronts.wrapped = true;
    fronts.thickness = length;
    fronts.zEnter = origin;
    fronts.zExit = origin;
    return fronts;
  }
  int bestStart = 0;
  int bestLen = -1;
  for (int i = 0; i < m; ++i) {
    const int prev = (i + m - 1) % m;
    if (!solid[static_cast<std::size_t>(i)] || solid[static_cast<std::size_t>(prev)]) {
      continue;
    }
    int len = 0;
    while (len < m && solid[static_cast<std::size_t>((i + len) % m)]) {
      ++len;
    }
    if (len > bestLen) {
      bestLen = len;
      bestStart = i;
    }
  }
  auto crossing = [&](int left, int right) {
    const int leftBin = occupied[static_cast<std::size_t>(left)];
    const int rightBin = occupied[static_cast<std::size_t>(right)];
    double zLeft = profile.bins[static_cast<std::size_t>(leftBin)].zMid;
    double zRight = profile.bins[static_cast<std::size_t>(rightBin)].zMid;
    if (zRight < zLeft) {
      zRight += length;
    }
    const double fLeft = profile.bins[static_cast<std::size_t>(leftBin)].iceFraction;
    const double fRight = profile.bins[static_cast<std::size_t>(rightBin)].iceFraction;
    const double denom = fRight - fLeft;
    double frac = std::abs(denom) < 1e-12 ? 0.5 : (cut - fLeft) / denom;
    if (frac < 0) {
      frac = 0;
    }
    if (frac > 1) {
      frac = 1;
    }
    return fold(zLeft + frac * (zRight - zLeft), origin, length);
  };
  const int enterSolid = bestStart;
  const int enterLiquid = (bestStart + m - 1) % m;
  const int exitSolid = (bestStart + bestLen - 1) % m;
  const int exitLiquid = (exitSolid + 1) % m;
  fronts.zEnter = crossing(enterLiquid, enterSolid);
  fronts.zExit = crossing(exitSolid, exitLiquid);
  fronts.wrapped = bestStart + bestLen > m;
  fronts.found = true;
  if (fronts.wrapped) {
    fronts.thickness = (origin + length - fronts.zEnter) + (fronts.zExit - origin);
  } else {
    fronts.thickness = fronts.zExit - fronts.zEnter;
    if (fronts.thickness < 0) {
      fronts.thickness += length;
    }
  }
  return fronts;
}

RejectionCoefficient rejectionCoefficient(const ConcentrationProfile &profile, double bulkIce,
                                          double bulkLiquid) {
  RejectionCoefficient out;
  for (const auto &bin : profile.bins) {
    if (bin.nWater <= 0) {
      continue;
    }
    if (bin.iceFraction >= bulkIce) {
      out.nIceWater += bin.nWater;
      out.nIceIon += bin.nIon;
    } else if (bin.iceFraction <= bulkLiquid) {
      out.nLiquidWater += bin.nWater;
      out.nLiquidIon += bin.nIon;
    }
  }
  constexpr int kFormula = 2;
  out.cIce = molalityOf(out.nIceIon, out.nIceWater, kFormula);
  out.cLiquid = molalityOf(out.nLiquidIon, out.nLiquidWater, kFormula);
  if (out.nLiquidWater > 0 && out.cLiquid > 0) {
    out.k = out.cIce / out.cLiquid;
    out.defined = true;
  } else if (out.nIceIon == 0) {
    out.k = 0;
    out.defined = out.nLiquidWater > 0 || out.nIceWater > 0;
  }
  return out;
}

LinearFit linearFit(const std::vector<double> &time, const std::vector<double> &value) {
  LinearFit fit;
  const int n = static_cast<int>(time.size());
  fit.n = n;
  if (n < 2 || value.size() != time.size()) {
    fit.n = 0;
    return fit;
  }
  const auto [x, y] = seams::rows::ScaledSeries::pair(time.data(), value.data(), time.size());
  const int exponent = y.exponent() - x.exponent();
  seams::rows::FitRows rows(time.size());
  const auto [ssxx, ssxy] = rows.line(x.data(), y.data(), time.size());
  if (ssxx <= 0) {
    fit.intercept = y.restore(rows.y.first + rows.y.shift);
    return fit;
  }
  const double slope = ssxy / ssxx;
  fit.slope = rgsafemath::ldexp_inline(slope, exponent);
  const double origin = rows.x.first == 0.0 ? rows.y.first
                                            : std::fma(-slope, rows.x.first, rows.y.first);
  fit.intercept = y.restore(origin + std::fma(-slope, rows.x.shift, rows.y.shift));
  if (n < 3) {
    return fit;
  }
  const double sse = rows.residualSquares(x.data(), y.data(), slope);
  // The squared error can overflow or vanish even when the error fits.
  // ScaledSeries leaves room for both factors in the denominator.
  const double scale = rgsafemath::sqrt_inline(static_cast<double>(n - 2) * ssxx);
  fit.slopeStdErr = rgsafemath::ldexp_inline(rgsafemath::sqrt_inline(sse) / scale, exponent);
  return fit;
}

PocketCensus brinePockets(const Cloud &cloud, const std::vector<bool> &iceFlag,
                          const std::vector<int> &waterIndices, const std::vector<int> &ionIndices,
                          double cutoff) {
  PocketCensus census;
  std::vector<int> liquid;
  bool haveIce = false;
  for (int water : waterIndices) {
    if (water < 0 || static_cast<std::size_t>(water) >= std::min(iceFlag.size(), cloud.pts.size())) {
      continue;
    }
    if (iceFlag[static_cast<std::size_t>(water)]) {
      haveIce = true;
    } else {
      liquid.push_back(water);
    }
  }
  if (!haveIce) {
    census.reservoirWaters = static_cast<int>(liquid.size());
    return census;
  }
  const int n = static_cast<int>(liquid.size());
  clump::Components groups(liquid.size());
  const double cut2 = cutoff * cutoff;
  const gen::FracBox frame = gen::makeFracBox(cloud);
  // Cloud index to the liquid slot, and the atoms to search among.
  std::vector<int> slot(cloud.pts.size(), -1);
  std::vector<char> marked(cloud.pts.size(), 0);
  for (int i = 0; i < n; ++i) {
    const auto water = static_cast<std::size_t>(liquid[static_cast<std::size_t>(i)]);
    // A water that is listed twice is in one pocket with itself.
    if (slot[water] >= 0) {
      groups.join(slot[water], i);
    }
    slot[water] = i;
    marked[water] = 1;
  }
  for (int ion : ionIndices) {
    if (ion >= 0 && static_cast<std::size_t>(ion) < cloud.pts.size()) {
      marked[static_cast<std::size_t>(ion)] = 1;
    }
  }
  const Near nearby(cloud, marked, cutoff);
  for (int i = 0; i < n; ++i) {
    nearby.each(liquid[static_cast<std::size_t>(i)], [&](int other) {
      const int j = slot[static_cast<std::size_t>(other)];
      if (j > i && gen::periodicDistSq(frame, cloud, liquid[static_cast<std::size_t>(i)], other) <= cut2) {
        groups.join(i, j);
      }
    });
  }
  // Visit waters in input order. A tie goes to the first water,
  // independently of which root a merge retains.
  int reservoir = -1;
  for (int i = 0; i < n; ++i) {
    const int root = groups.root(i);
    const int size = groups.sizeIfRoot(root);
    if (size > census.reservoirWaters) {
      census.reservoirWaters = size;
      reservoir = root;
    }
  }
  // Reuse the cloud lookup for membership. Zero is the reservoir,
  // positive numbers index pockets from one and -1 stays non-liquid.
  std::vector<int> pocketOf(liquid.size(), 0);
  for (int i = 0; i < n; ++i) {
    const int root = groups.root(i);
    const int water = liquid[static_cast<std::size_t>(i)];
    int &id = pocketOf[static_cast<std::size_t>(root)];
    if (root != reservoir) {
      if (id == 0) {
        auto &pocket = census.pockets.emplace_back();
        pocket.waters.reserve(static_cast<std::size_t>(groups.sizeIfRoot(root)));
        id = static_cast<int>(census.pockets.size());
      }
      census.pockets[static_cast<std::size_t>(id - 1)].waters.push_back(water);
    }
    slot[static_cast<std::size_t>(water)] = id;
  }
  for (int ion : ionIndices) {
    if (ion < 0 || static_cast<std::size_t>(ion) >= cloud.pts.size()) {
      continue;
    }
    // Of two waters as near as each other the later one holds the ion. An atom
    // that is listed as a liquid water too is its own nearest one.
    int nearest = slot[static_cast<std::size_t>(ion)] >= 0 ? ion : -1;
    double best = nearest < 0 ? cut2 : 0.0;
    nearby.each(ion, [&](int other) {
      if (slot[static_cast<std::size_t>(other)] < 0) {
        return;
      }
      const double r2 = gen::periodicDistSq(frame, cloud, ion, other);
      if (r2 <= best) {
        best = r2;
        nearest = other;
      }
    });
    if (nearest < 0) {
      continue;
    }
    const int id = slot[static_cast<std::size_t>(nearest)];
    if (id > 0) {
      ++census.pockets[static_cast<std::size_t>(id - 1)].nIons;
    }
  }
  for (const auto &pocket : census.pockets) {
    census.sizes.push_back(static_cast<int>(pocket.waters.size()));
  }
  std::sort(census.sizes.begin(), census.sizes.end());
  census.nPockets = static_cast<int>(census.pockets.size());
  return census;
}

FrontLayerReport frontLayer(const Cloud &cloud, const std::vector<int> &waterIndices,
                            const FrontPair &fronts, double halfWidth, double cutoff, int maxRing,
                            int axis) {
  FrontLayerReport report;
  report.coordination.assign(static_cast<std::size_t>(std::max(maxRing, 4)) + 1, 0);
  report.ringCensus.assign(static_cast<std::size_t>(std::max(maxRing, 0)) + 1, 0);
  if (!fronts.found || halfWidth <= 0) {
    return report;
  }
  const seams::CellAxis across = seams::cellAxis(cloud, axis);
  const double length = across.length;
  auto nearFront = [&](int index) {
    const double z = fold(across.along(cloud.pts[static_cast<std::size_t>(index)]), across.origin, length);
    auto gap = [&](double plane) {
      double d = z - plane;
      if (length > 0) {
        d -= length * rgsafemath::round_inline(d / length);
      }
      return std::abs(d);
    };
    return gap(fronts.zEnter) <= halfWidth || gap(fronts.zExit) <= halfWidth;
  };
  std::vector<char> marked(cloud.pts.size(), 0);
  for (int water : waterIndices) {
    if (water < 0 || static_cast<std::size_t>(water) >= cloud.pts.size()) {
      continue;
    }
    marked[static_cast<std::size_t>(water)] = 1;
    if (nearFront(water)) {
      report.waters.push_back(water);
    }
  }
  const Near nearby(cloud, marked, cutoff);
  const double cut2 = cutoff * cutoff;
  const gen::FracBox frame = gen::makeFracBox(cloud);
  // Rings are searched on the front layer only. A row per atom in the
  // whole cell made the primitive-ring walk pay for the bulk ice.
  std::vector<int> localOf(cloud.pts.size(), -1);
  for (int i = 0; i < static_cast<int>(report.waters.size()); ++i) {
    localOf[static_cast<std::size_t>(report.waters[static_cast<std::size_t>(i)])] = i;
  }
  std::vector<std::vector<int>> rows(report.waters.size());
  for (int i = 0; i < static_cast<int>(rows.size()); ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
  }
  auto addCoord = [&](int count) {
    const int cap = static_cast<int>(report.coordination.size()) - 1;
    const int bin = std::min(std::max(count, 0), cap);
    report.coordination[static_cast<std::size_t>(bin)] += 1;
    if (count == 4) {
      report.nFour += 1;
    } else {
      report.nDefect += 1;
    }
  };
  for (int water : report.waters) {
    int neighbours = 0;
    nearby.each(water, [&](int other) {
      if (!(gen::periodicDistSq(frame, cloud, water, other) <= cut2)) {
        return;
      }
      neighbours += 1;
      const int local = localOf[static_cast<std::size_t>(other)];
      if (local >= 0) {
        rows[static_cast<std::size_t>(localOf[static_cast<std::size_t>(water)])].push_back(local);
      }
    });
    addCoord(neighbours);
    if (static_cast<std::size_t>(water) < cloud.pts.size()) {
      const auto label = cloud.pts[static_cast<std::size_t>(water)].iceType;
      if (label == molSys::atom_state_type::hexagonal || label == molSys::atom_state_type::reHex) {
        report.nHexagonal += 1;
      } else if (label == molSys::atom_state_type::cubic || label == molSys::atom_state_type::reCubic) {
        report.nCubic += 1;
      } else if (label == molSys::atom_state_type::interfacial ||
                 label == molSys::atom_state_type::interClathrate) {
        report.nInterfacial += 1;
      } else if (label == molSys::atom_state_type::clathrate) {
        report.nClathrate += 1;
      } else if (label == molSys::atom_state_type::water) {
        report.nLiquidLabel += 1;
      }
    }
  }
  if (maxRing >= 3 && !report.waters.empty()) {
    const auto rings = primitive::ringNetwork(rows, maxRing + 1);
    for (const auto &ring : rings) {
      if (ring.empty()) {
        continue;
      }
      const int size = static_cast<int>(ring.size());
      if (size >= 0 && size < static_cast<int>(report.ringCensus.size())) {
        report.ringCensus[static_cast<std::size_t>(size)] += 1;
      }
    }
  }
  return report;
}

std::vector<TrapEvent> trappingTransitions(const IonEnvironment &before, const IonEnvironment &after) {
  std::vector<TrapEvent> events;
  const std::size_t n = std::min(before.state.size(), after.state.size());
  events.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (before.state[i] == after.state[i]) {
      continue;
    }
    TrapEvent event;
    event.ion = static_cast<int>(i);
    event.from = before.state[i];
    event.to = after.state[i];
    events.push_back(event);
  }
  return events;
}

FrontSnapshot analyseFront(const Cloud &cloud, const std::vector<bool> &iceFlag,
                           const std::vector<int> &waterIndices, const std::vector<int> &ionIndices,
                           const FrontOptions &options) {
  FrontSnapshot snap;
  snap.profile = concentrationProfile(cloud, iceFlag, waterIndices, ionIndices, options.nBins,
                                      options.axis, options.ionsPerFormula);
  snap.fronts = locateFronts(snap.profile, options.frontCut);
  snap.rejection = rejectionCoefficient(snap.profile, options.bulkIce, options.bulkLiquid);
  snap.ions = ionEnvironment(cloud, iceFlag, ionIndices, 0, options.shellCutoff);
  // ionEnvironment's waterType 0 counts every non-ion. Restrict the flag
  // array so hydrogens are not a second species in the shell: pass a cloud
  // view by clearing ice flags of non-waters and letting waterType 0 skip
  // ions only. Callers that include hydrogens should pass oxygen indices
  // and a cloud of oxygens plus ions. The shell cutoff still uses whatever
  // atoms are not listed as ions.
  snap.pockets = brinePockets(cloud, iceFlag, waterIndices, ionIndices, options.shellCutoff);
  snap.layer = frontLayer(cloud, waterIndices, snap.fronts, options.layerHalfWidth,
                          options.shellCutoff, options.maxRing, options.axis);
  return snap;
}

} // namespace site
