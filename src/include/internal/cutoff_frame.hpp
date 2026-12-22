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
//-----------------------------------------------------------------------------------
#pragma once

#include <exact_predicate.hpp>
#include <generic.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// CutoffTest on the cell and points of a cloud, the test that filters a
// candidate list, and the rule for using such a list again in a later frame.

namespace seams::exact {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

inline Lattice latticeOf(const gen::FracBox &b) noexcept {
  return {b.lx, b.ly, b.lz, b.xy, b.xz, b.yz};
}

// A point with a coordinate that is not finite has no place and is in no pair.
inline bool hasPlace(double x, double y, double z) noexcept {
  return std::isfinite(x) && std::isfinite(y) && std::isfinite(z);
}

inline bool hasPlace(const molSys::Point<double> &p) noexcept { return hasPlace(p.x, p.y, p.z); }

// Bound on every number in a distance measured from stored points whose
// largest coordinate is peak: the points, the box origin and the edges.
inline double spanOf(double peak, const gen::FracBox &b) noexcept {
  return peak + std::max({std::fabs(b.ox), std::fabs(b.oy), std::fabs(b.oz)}) +
         latticeOf(b).longest();
}

// The same for the points of a cloud that have a place.
inline double spanOf(const Cloud &yCloud, const gen::FracBox &b) {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  for (int i = 0; i < yCloud.nop; ++i) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
    if (hasPlace(p)) {
      x = std::max(x, std::fabs(p.x));
      y = std::max(y, std::fabs(p.y));
      z = std::max(z, std::fabs(p.z));
    }
  }
  return spanOf(std::max({x, y, z}), b);
}

// Is a pair of a candidate list inside the cutoff of test now? test takes its
// span from spanOf(yCloud, b). The answer is that of a new list. Throws
// gen::mic::RangeError where a new list would.
inline bool pairInside(const CutoffTest &test, const gen::FracBox &b, const Cloud &yCloud, int i,
                       int j) {
  const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
  const auto &q = yCloud.pts[static_cast<std::size_t>(j)];
  const double wrapped = gen::fracDistSq(b, p.x, p.y, p.z, q.x, q.y, q.z);
  // At right angles the wrap is the nearest image.
  if (!b.triclinic) {
    return test(wrapped, i, j);
  }
  if (wrapped < test.lo2()) {
    return true;
  }
  // In a tilted cell another image can be nearer than one past the band.
  if (wrapped > test.hi2()) {
    try {
      return test(gen::periodicDistSq(b, yCloud, i, j), i, j);
    } catch (const gen::mic::RangeError &) {
      // Doubles do not reach that image from here. The stored points decide.
    }
  }
  return test.stored(i, j);
}

// The frame a candidate list was built from.
struct ListFrame {
  const std::vector<double> &x;
  const std::vector<double> &y;
  const std::vector<double> &z;
  const std::vector<double> &box;
  const std::vector<double> &boxLow;
};

// The list holds every pair closer than reach in the old frame. Out to which
// distance does it hold every pair of the new one? listed(point) is false for
// the points the list leaves out. Minus infinity when the frames do not
// compare.
//
// Let 1 + F take the old cell to the new one. It carries the old points along
// with the cell. If each point is now within d of an image of its carried
// position, a pair r apart now was at most (r + 2 d) / (1 - |F|) apart then, so
// the list holds every pair closer than reach (1 - |F|) - 2 d. d is measured to
// any image: a wrap that misses the nearest one makes the answer smaller, never
// larger.
template <typename Listed>
double coveredRadius(const ListFrame &old, const Cloud &now, double reach, Listed &&listed) {
  constexpr double kNone = -std::numeric_limits<double>::infinity();
  const auto n = static_cast<std::size_t>(std::max(now.nop, 0));
  if (old.x.size() != n || old.box.size() != now.box.size() ||
      old.boxLow.size() != now.boxLow.size()) {
    return kNone;
  }
  const gen::FracBox h0 = gen::makeFracBox(old.box, old.boxLow);
  const gen::FracBox h = gen::makeFracBox(now);
  if (!h0.ok || !h.ok) {
    return kNone;
  }
  const double fxx = (h.lx - h0.lx) / h0.lx;
  const double fyy = (h.ly - h0.ly) / h0.ly;
  const double fzz = (h.lz - h0.lz) / h0.lz;
  const double fxy = (h.xy - h0.xy - fxx * h0.xy) / h0.ly;
  const double fyz = (h.yz - h0.yz - fyy * h0.yz) / h0.lz;
  const double fxz = (h.xz - h0.xz - fxx * h0.xz - fxy * h0.yz) / h0.lz;
  const double strain = std::sqrt(fxx * fxx + fyy * fyy + fzz * fzz + fxy * fxy + fyz * fyz +
                                  fxz * fxz);
  // A point that has not moved in a cell that has not changed costs nothing,
  // so the same frame again needs no skin.
  const bool sameCell = old.box == now.box && old.boxLow == now.boxLow;
  bool moved = false;
  double most2 = 0x1p-1000; // the square of a shorter move may underflow
  double peak = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto &p = now.pts[i];
    if (!listed(p)) {
      continue;
    }
    const double x = old.x[i];
    const double y = old.y[i];
    const double z = old.z[i];
    const bool here = hasPlace(p);
    if (here != hasPlace(x, y, z)) {
      return kNone;
    }
    if (!here) {
      continue; // in no pair, then or now
    }
    // The distances of a point that stays carry its rounding as well.
    peak = std::max({peak, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z), std::fabs(x),
                     std::fabs(y), std::fabs(z)});
    if (sameCell && p.x == x && p.y == y && p.z == z) {
      continue;
    }
    const double cx = x - h0.ox;
    const double cy = y - h0.oy;
    const double cz = z - h0.oz;
    const auto dr = gen::fracDelta(h, p.x, p.y, p.z,
                                   x + (fxx * cx + fxy * cy + fxz * cz + (h.ox - h0.ox)),
                                   y + (fyy * cy + fyz * cz + (h.oy - h0.oy)),
                                   z + (fzz * cz + (h.oz - h0.oz)));
    const double d2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
    if (!(d2 <= std::numeric_limits<double>::max())) {
      return kNone;
    }
    moved = true;
    most2 = std::max(most2, d2);
  }
  const double covered = reach * (1.0 - strain);
  if (!moved) {
    return covered;
  }
  // Rounding above is some tens of unit roundoffs of the numbers involved,
  // times the skew of the cell. The allowance is 2048.
  const double grain = 0x1p-42 * std::max(latticeOf(h0).skew(), latticeOf(h).skew());
  const double fixed = std::max({std::fabs(h0.ox), std::fabs(h0.oy), std::fabs(h0.oz),
                                 std::fabs(h.ox), std::fabs(h.oy), std::fabs(h.oz)}) +
                       std::max(latticeOf(h0).longest(), latticeOf(h).longest());
  return covered - 2.0 * (std::sqrt(most2) + grain * (reach + fixed + peak));
}

// Does a list of every pair closer than rcutoff + skin in the old frame hold
// every pair closer than rcutoff now?
template <typename Listed>
bool skinCovers(const ListFrame &old, const Cloud &now, double rcutoff, double skin,
                Listed &&listed) {
  return coveredRadius(old, now, rcutoff + skin, listed) >= rcutoff;
}

} // namespace seams::exact
