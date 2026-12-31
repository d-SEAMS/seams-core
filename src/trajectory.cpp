//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <citations_registry.hpp>
#include <trajectory.hpp>

#include <generic.hpp>
#include <vec3.hpp>

#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <utility>

#define RGSAFEMATH_LANES_EACH "cosine_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

namespace traj {

namespace {

void addCosines(const double *a, const double *b, std::size_t n, std::size_t row, double &sum,
                double &square) {
  RGSAFEMATH_LANES_PICK(traj, addCosines(a, b, n, row, sum, square))
}

// d less the nearest multiple of len, a tie taking the even multiple.
double nearestTo(double d, double len) noexcept {
  if (std::fabs(d) <= 0.5 * len) {
    return d;
  }
  constexpr double shift = 0x1.8p52;
  const double q = d / len;
  return d - len * (std::fabs(q) < 0x1p51 ? (q + shift) - shift : rgsafemath::rint_inline(q));
}

// BoxCell::micDelta. Most steps and most bonds are shorter than any image of
// them, and those need no wrap.
inline std::array<double, 3> imageOf(const BoxCell &cell, double dx, double dy, double dz) {
  const bool near = cell.triclinic
                        ? cell.ok && seams::vec3::squared(dx, dy, dz) < gen::smithSqOf(cell.halfMin)
                        : std::fabs(dx) <= 0.5 * cell.lx && std::fabs(dy) <= 0.5 * cell.ly &&
                              std::fabs(dz) <= 0.5 * cell.lz;
  return near ? std::array<double, 3>{dx, dy, dz} : cell.micDelta(dx, dy, dz);
}

// The rows of molecules in the order their IDs first appear. IDs that lie
// close together index a table, and others go through a map.
class MoleculeRows {
  int low_ = 0;
  int count_ = 0;
  std::vector<int> table_;
  std::unordered_map<int, int> map_;

public:
  template <class IdOf> MoleculeRows(std::size_t atoms, const IdOf &idOf) {
    if (atoms == 0) {
      return;
    }
    int low = idOf(std::size_t{0});
    int high = low;
    for (std::size_t i = 1; i < atoms; ++i) {
      low = std::min(low, idOf(i));
      high = std::max(high, idOf(i));
    }
    const auto span = static_cast<std::int64_t>(high) - low;
    if (span < 4 * static_cast<std::int64_t>(atoms)) {
      low_ = low;
      table_.assign(static_cast<std::size_t>(span) + 1, -1);
    }
  }

  int operator()(int id) {
    int &row = table_.empty() ? map_.try_emplace(id, -1).first->second
                              : table_[static_cast<std::size_t>(id - low_)];
    if (row < 0) {
      row = count_++;
    }
    return row;
  }
};

// The natural logarithms of a column, in place.
void logs(std::vector<double> &column) {
  const std::vector<double> x = column;
  rgsafemath::ln_certified_slice(x.data(), column.data(), x.size());
}

bool finiteArray(const double *ptr, std::size_t n) noexcept {
  if (n > 0 && ptr == nullptr) {
    return false;
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(ptr[i])) {
      return false;
    }
  }
  return true;
}

std::uint64_t packEdge(int u, int v, bool directed) noexcept {
  if (!directed && u > v) {
    std::swap(u, v);
  }
  const auto uu = static_cast<std::uint32_t>(u);
  const auto vv = static_cast<std::uint32_t>(v);
  return (static_cast<std::uint64_t>(uu) << 32) | static_cast<std::uint64_t>(vv);
}

std::size_t sortedIntersectionCount(const std::vector<std::uint64_t> &a,
                                    const std::vector<std::uint64_t> &b) noexcept {
  std::size_t ia = 0;
  std::size_t ib = 0;
  std::size_t count = 0;
  while (ia < a.size() && ib < b.size()) {
    if (a[ia] == b[ib]) {
      ++count;
      ++ia;
      ++ib;
    } else if (a[ia] < b[ib]) {
      ++ia;
    } else {
      ++ib;
    }
  }
  return count;
}

void inplaceSortedIntersection(std::vector<std::uint64_t> &alive,
                               const std::vector<std::uint64_t> &cur) noexcept {
  std::size_t ia = 0;
  std::size_t ic = 0;
  std::size_t write = 0;
  while (ia < alive.size() && ic < cur.size()) {
    if (alive[ia] == cur[ic]) {
      alive[write++] = alive[ia];
      ++ia;
      ++ic;
    } else if (alive[ia] < cur[ic]) {
      ++ia;
    } else {
      ++ic;
    }
  }
  alive.resize(write);
}

// Vectors of a block of particles, which stays in the first level cache.
constexpr std::size_t kBlock = 256;

struct LinearRegression {
  double intercept = 0.0;
  double slope = 0.0;
  double r2 = 0.0;
  bool ok = false;
};

LinearRegression fitWeightedLine(const std::vector<double> &x, const std::vector<double> &y,
                                 const std::vector<double> &w) {
  LinearRegression res;
  if (x.size() < 2 || x.size() != y.size() || x.size() != w.size()) {
    return res;
  }
  std::vector<double> weight, dx, dy;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (w[i] > 0.0 && std::isfinite(x[i]) && std::isfinite(y[i])) {
      weight.push_back(w[i]);
      dx.push_back(x[i]);
      dy.push_back(y[i]);
    }
  }
  const std::size_t n = weight.size();
  const double sw = rgsafemath::sum_plain(weight.data(), n);
  if (!(sw > 0.0)) {
    return res;
  }
  const double mx = rgsafemath::dot_plain(weight.data(), dx.data(), n) / sw;
  const double my = rgsafemath::dot_plain(weight.data(), dy.data(), n) / sw;
  std::vector<double> wdx(n), wdy(n);
  for (std::size_t i = 0; i < n; ++i) {
    dx[i] -= mx;
    dy[i] -= my;
    wdx[i] = weight[i] * dx[i];
    wdy[i] = weight[i] * dy[i];
  }
  const double sxx = rgsafemath::dot_plain(wdx.data(), dx.data(), n);
  const double sxy = rgsafemath::dot_plain(wdx.data(), dy.data(), n);
  const double syy = rgsafemath::dot_plain(wdy.data(), dy.data(), n);
  if (!(sxx > 0.0) || !std::isfinite(sxx)) {
    return res;
  }
  res.slope = sxy / sxx;
  res.intercept = my - res.slope * mx;
  if (!std::isfinite(res.slope) || !std::isfinite(res.intercept)) {
    return res;
  }
  if (syy > 0.0) {
    // The residuals of the centred points. The intercept is my - slope mx.
    for (std::size_t i = 0; i < n; ++i) {
      dy[i] -= res.slope * dx[i];
      wdy[i] = weight[i] * dy[i];
    }
    const double ssRes = rgsafemath::dot_plain(wdy.data(), dy.data(), n);
    res.r2 = std::max(0.0, 1.0 - ssRes / syy);
  } else {
    res.r2 = 1.0;
  }
  res.ok = true;
  return res;
}

bool resolveTimeWindow(const std::vector<double> &lagTime, double tStart,
                       double tEnd, double &loOut, double &hiOut) noexcept {
  if (lagTime.size() < 2) {
    return false;
  }
  const double tMax = lagTime.back();
  if (!(tMax > 0.0) || !std::isfinite(tMax)) {
    return false;
  }
  if (!std::isfinite(tStart) || !std::isfinite(tEnd)) {
    return false;
  }
  if (tStart == 0.0 && tEnd == 0.0) {
    loOut = 0.1 * tMax;
    hiOut = 0.5 * tMax;
    std::size_t count = 0;
    for (double t : lagTime) {
      if (t >= loOut && t <= hiOut) {
        ++count;
      }
    }
    if (count < 2) {
      loOut = lagTime[1];
      hiOut = tMax;
    }
    return true;
  }
  if (tStart < 0.0 || tEnd <= tStart) {
    return false;
  }
  loOut = tStart;
  hiOut = tEnd;
  return true;
}

} // namespace

BoxCell BoxCell::fromBox9(const double box9[9]) noexcept {
  BoxCell c;
  if (box9 == nullptr || !finiteArray(box9, 9)) {
    return c;
  }
  c.ox = box9[0];
  c.oy = box9[1];
  c.oz = box9[2];
  c.lx = box9[3];
  c.ly = box9[4];
  c.lz = box9[5];
  c.xy = box9[6];
  c.xz = box9[7];
  c.yz = box9[8];
  const double vol = c.lx * c.ly * c.lz;
  if (!(c.lx > 0.0 && c.ly > 0.0 && c.lz > 0.0) || !(vol > 0.0) ||
      !std::isfinite(vol)) {
    return c;
  }
  c.triclinic = (std::abs(c.xy) > 0.0 || std::abs(c.xz) > 0.0 ||
                 std::abs(c.yz) > 0.0);
  const auto width = gen::faceSeparations(c.lx, c.ly, c.lz, c.xy, c.xz, c.yz);
  c.halfMin = 0.5 * std::min({width[0], width[1], width[2]});
  if (!(c.halfMin > 0.0)) {
    return c;
  }
  c.ok = true;
  return c;
}

BoxCell BoxCell::fromCloud(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud) noexcept {
  const gen::FracBox fb = gen::makeFracBox(cloud);
  if (!fb.ok) {
    return BoxCell{};
  }
  const double b9[9] = {fb.ox, fb.oy, fb.oz, fb.lx, fb.ly,
                        fb.lz, fb.xy, fb.xz, fb.yz};
  return fromBox9(b9);
}

void BoxCell::toBox9(double out[9]) const noexcept {
  out[0] = ox;
  out[1] = oy;
  out[2] = oz;
  out[3] = lx;
  out[4] = ly;
  out[5] = lz;
  out[6] = xy;
  out[7] = xz;
  out[8] = yz;
}

std::array<double, 3> BoxCell::micDelta(double dx, double dy, double dz) const {
  if (!triclinic) {
    return {nearestTo(dx, lx), nearestTo(dy, ly), nearestTo(dz, lz)};
  }
  const std::array<double, 3> raw = {dx, dy, dz};
  const double smithSq = gen::smithSqOf(halfMin);
  if (ok && seams::vec3::squared(raw) < smithSq) {
    return raw;
  }
  gen::FracBox frame;
  frame.lx = lx;
  frame.ly = ly;
  frame.lz = lz;
  frame.xy = xy;
  frame.xz = xz;
  frame.yz = yz;
  frame.halfMin = halfMin;
  frame.smithSq = smithSq;
  frame.triclinic = true;
  frame.ok = ok;
  const auto wrapped = gen::fracDelta(frame, dx, dy, dz, 0.0, 0.0, 0.0);
  const double r2 = seams::vec3::squared(wrapped);
  const double span = std::max({std::abs(dx), std::abs(dy), std::abs(dz)});
  frame.certifiedSpan = gen::certifiedSpanOf(frame);
  if (gen::smithInside(frame, r2) && gen::plainWrapCertifies(frame, span)) {
    return wrapped;
  }
  // The search starts from raw, which has no rounding. In a cell with a tilt
  // of many edges the wrap carries the rounding of those edges.
  return gen::refineEuclidean(lx, ly, lz, xy, xz, yz, raw, raw);
}

std::array<double, 3> BoxCell::micDeltaSearch(double dx, double dy,
                                              double dz) const noexcept {
  if (!triclinic) {
    return {dx - lx * rgsafemath::rint_inline(dx / lx), dy - ly * rgsafemath::rint_inline(dy / ly),
            dz - lz * rgsafemath::rint_inline(dz / lz)};
  }
  const auto [sx, sy, sz] = seams::vec3::fractions(*this, dx, dy, dz);
  const double dsx = sx - rgsafemath::rint_inline(sx);
  const double dsy = sy - rgsafemath::rint_inline(sy);
  const double dsz = sz - rgsafemath::rint_inline(sz);
  auto [rx, ry, rz] = seams::vec3::fromFractions(*this, dsx, dsy, dsz);
  double r2 = seams::vec3::squared(rx, ry, rz);
  // The minimum image v = H t is no longer than the fractional image r, and
  // |t_i| <= |v| / w_i with w_i the separation of the faces across edge i,
  // which bounds every lattice shift to try.
  const auto width = gen::faceSeparations(lx, ly, lz, xy, xz, yz);
  const double rmax = rgsafemath::sqrt_inline(r2) * (1.0 + 1e-12);
  const auto lo = [](double ds, double span) {
    return static_cast<long>(rgsafemath::ceil_inline(ds - span));
  };
  const auto hi = [](double ds, double span) {
    return static_cast<long>(rgsafemath::floor_inline(ds + span));
  };
  const long ix0 = lo(dsx, rmax / width[0]), ix1 = hi(dsx, rmax / width[0]);
  const long iy0 = lo(dsy, rmax / width[1]), iy1 = hi(dsy, rmax / width[1]);
  const long iz0 = lo(dsz, rmax / width[2]), iz1 = hi(dsz, rmax / width[2]);
  for (long ix = ix0; ix <= ix1; ++ix) {
    for (long iy = iy0; iy <= iy1; ++iy) {
      for (long iz = iz0; iz <= iz1; ++iz) {
        const double tx = dsx - static_cast<double>(ix);
        const double ty = dsy - static_cast<double>(iy);
        const double tz = dsz - static_cast<double>(iz);
        const auto [cx, cy, cz] = seams::vec3::fromFractions(*this, tx, ty, tz);
        const double c2 = seams::vec3::squared(cx, cy, cz);
        if (c2 < r2) {
          r2 = c2;
          rx = cx;
          ry = cy;
          rz = cz;
        }
      }
    }
  }
  return {rx, ry, rz};
}

TrajectoryUnwrapper::TrajectoryUnwrapper(std::size_t nParticles) {
  reset(nParticles);
}

void TrajectoryUnwrapper::reset(std::size_t nParticles) {
  framesSeen_ = 0;
  if (nParticles > kMaxTriples) {
    nParticles_ = 0;
    currentUnwrapped_.clear();
    return;
  }
  nParticles_ = nParticles;
  currentUnwrapped_.assign(3 * nParticles, 0.0);
}

bool TrajectoryUnwrapper::pushFrame(const double *xyz, std::size_t nParticles,
                                    const BoxCell &cell, double *unwrappedOut) {
  if (!cell.ok || nParticles == 0 || nParticles > kMaxTriples ||
      xyz == nullptr) {
    return false;
  }
  if (!finiteArray(xyz, 3 * nParticles)) {
    return false;
  }
  if (framesSeen_ == 0 && nParticles_ == 0) {
    reset(nParticles);
  }
  if (nParticles != nParticles_) {
    return false;
  }
  if (framesSeen_ == 0) {
    std::copy_n(xyz, 3 * nParticles_, currentUnwrapped_.data());
  } else {
    nextUnwrapped_.resize(3 * nParticles_);
    for (std::size_t i = 0; i < nParticles_; ++i) {
      const std::size_t base = 3 * i;
      const double dx = xyz[base] - currentUnwrapped_[base];
      const double dy = xyz[base + 1] - currentUnwrapped_[base + 1];
      const double dz = xyz[base + 2] - currentUnwrapped_[base + 2];
      const auto step = imageOf(cell, dx, dy, dz);
      nextUnwrapped_[base] = currentUnwrapped_[base] + step[0];
      nextUnwrapped_[base + 1] = currentUnwrapped_[base + 1] + step[1];
      nextUnwrapped_[base + 2] = currentUnwrapped_[base + 2] + step[2];
    }
    currentUnwrapped_.swap(nextUnwrapped_);
  }
  if (unwrappedOut != nullptr) {
    std::copy_n(currentUnwrapped_.data(), 3 * nParticles_, unwrappedOut);
  }
  ++framesSeen_;
  return true;
}

bool unwrapPositions(const double *xyzFrames, std::size_t nFrames,
                     std::size_t nAtoms, const double *boxes,
                     std::size_t nBoxes, double *unwrappedOut) {
  if (xyzFrames == nullptr || boxes == nullptr || unwrappedOut == nullptr) {
    return false;
  }
  std::size_t total = 0;
  if (nFrames == 0 || nAtoms == 0 || nAtoms > kMaxTriples ||
      !checkedMul(nFrames, 3 * nAtoms, total) ||
      (nBoxes != 1 && nBoxes != nFrames) || nBoxes > kMaxBoxes) {
    return false;
  }
  TrajectoryUnwrapper unwrapper(nAtoms);
  const std::size_t stride = 3 * nAtoms;
  for (std::size_t f = 0; f < nFrames; ++f) {
    const double *b9 = boxes + 9 * (nBoxes == 1 ? 0 : f);
    const BoxCell cell = BoxCell::fromBox9(b9);
    if (!unwrapper.pushFrame(xyzFrames + f * stride, nAtoms, cell,
                             unwrappedOut + f * stride)) {
      return false;
    }
  }
  return true;
}

bool moleculeCentres(const double *xyz, std::size_t nAtoms, const BoxCell &cell,
                     const int *molIds, const double *masses,
                     std::vector<int> &uniqueMolIds,
                     std::vector<double> &centresOut) {
  uniqueMolIds.clear();
  centresOut.clear();
  if (!cell.ok || nAtoms == 0 || xyz == nullptr || molIds == nullptr) {
    return false;
  }
  if (!finiteArray(xyz, 3 * nAtoms)) {
    return false;
  }
  if (masses != nullptr) {
    for (std::size_t i = 0; i < nAtoms; ++i) {
      if (!std::isfinite(masses[i]) || !(masses[i] > 0.0)) {
        return false;
      }
    }
  }
  std::unordered_map<int, std::size_t> molToIdx;
  molToIdx.reserve(nAtoms);
  std::vector<std::size_t> anchorAtom;
  std::vector<double> weightSums;

  for (std::size_t i = 0; i < nAtoms; ++i) {
    const int mid = molIds[i];
    const double w = (masses != nullptr) ? masses[i] : 1.0;
    auto [it, inserted] = molToIdx.emplace(mid, uniqueMolIds.size());
    if (inserted) {
      uniqueMolIds.push_back(mid);
      anchorAtom.push_back(i);
      weightSums.push_back(w);
      centresOut.push_back(w * xyz[3 * i]);
      centresOut.push_back(w * xyz[3 * i + 1]);
      centresOut.push_back(w * xyz[3 * i + 2]);
    } else {
      const std::size_t m = it->second;
      const std::size_t a0 = anchorAtom[m];
      const double rx0 = xyz[3 * a0];
      const double ry0 = xyz[3 * a0 + 1];
      const double rz0 = xyz[3 * a0 + 2];
      const auto dr = imageOf(cell, xyz[3 * i] - rx0, xyz[3 * i + 1] - ry0, xyz[3 * i + 2] - rz0);
      weightSums[m] += w;
      const double at[3] = {rx0 + dr[0], ry0 + dr[1], rz0 + dr[2]};
      rgsafemath::geometry::move_along3(&centresOut[3 * m], w, at, &centresOut[3 * m]);
    }
  }

  for (std::size_t m = 0; m < uniqueMolIds.size(); ++m) {
    const double invW = 1.0 / weightSums[m];
    centresOut[3 * m] *= invW;
    centresOut[3 * m + 1] *= invW;
    centresOut[3 * m + 2] *= invW;
  }
  return true;
}

bool moleculeCentres(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const double *masses, std::vector<int> &uniqueMolIds,
    std::vector<double> &centresOut) {
  const BoxCell cell = BoxCell::fromCloud(cloud);
  if (!cell.ok || cloud.nop <= 0 ||
      cloud.pts.size() < static_cast<std::size_t>(cloud.nop)) {
    uniqueMolIds.clear();
    centresOut.clear();
    return false;
  }
  const auto n = static_cast<std::size_t>(cloud.nop);
  std::vector<double> xyz(3 * n);
  std::vector<int> mols(n);
  for (std::size_t i = 0; i < n; ++i) {
    xyz[3 * i] = cloud.pts[i].x;
    xyz[3 * i + 1] = cloud.pts[i].y;
    xyz[3 * i + 2] = cloud.pts[i].z;
    mols[i] = cloud.pts[i].molID;
  }
  return moleculeCentres(xyz.data(), n, cell, mols.data(), masses, uniqueMolIds,
                         centresOut);
}

bool unwrapMoleculeCentres(const double *xyzFrames, std::size_t nFrames,
                           std::size_t nAtoms, const double *boxes,
                           std::size_t nBoxes, const int *molIds,
                           const double *masses,
                           std::vector<int> &uniqueMolIds,
                           std::vector<double> &unwrappedCentresOut) {
  uniqueMolIds.clear();
  unwrappedCentresOut.clear();
  if (xyzFrames == nullptr || boxes == nullptr || molIds == nullptr) {
    return false;
  }
  std::size_t total = 0;
  if (nFrames == 0 || nAtoms == 0 || nAtoms > kMaxTriples ||
      !checkedMul(nFrames, 3 * nAtoms, total) ||
      (nBoxes != 1 && nBoxes != nFrames) || nBoxes > kMaxBoxes) {
    return false;
  }

  std::vector<int> frameMols;
  std::vector<double> frameCentres;
  TrajectoryUnwrapper unwrapper;
  const std::size_t atomStride = 3 * nAtoms;

  for (std::size_t f = 0; f < nFrames; ++f) {
    const double *b9 = boxes + 9 * (nBoxes == 1 ? 0 : f);
    const BoxCell cell = BoxCell::fromBox9(b9);
    if (!moleculeCentres(xyzFrames + f * atomStride, nAtoms, cell, molIds,
                         masses, frameMols, frameCentres)) {
      uniqueMolIds.clear();
      unwrappedCentresOut.clear();
      return false;
    }
    const std::size_t nMols = frameMols.size();
    if (f == 0) {
      uniqueMolIds = frameMols;
      unwrappedCentresOut.resize(nFrames * 3 * nMols);
      unwrapper.reset(nMols);
    }
    if (!unwrapper.pushFrame(frameCentres.data(), nMols, cell,
                             unwrappedCentresOut.data() + f * 3 * nMols)) {
      uniqueMolIds.clear();
      unwrappedCentresOut.clear();
      return false;
    }
  }
  return true;
}

bool waterOrientationVectors(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    int oxygenType, int hydrogenType, WaterVectorsResult &out,
    double covalentCutoff) {
  out = WaterVectorsResult{};
  if (oxygenType == hydrogenType || !(covalentCutoff > 0.0) ||
      !std::isfinite(covalentCutoff)) {
    return false;
  }
  const BoxCell cell = BoxCell::fromCloud(cloud);
  if (!cell.ok || cloud.nop <= 0 ||
      cloud.pts.size() < static_cast<std::size_t>(cloud.nop)) {
    return false;
  }
  const auto n = static_cast<std::size_t>(cloud.nop);
  std::vector<std::size_t> oxygens;
  std::vector<std::size_t> hydrogens;
  struct Molecule {
    int oxygens = 0;
    int hydrogens = 0;
    std::array<std::size_t, 2> h{};
    [[nodiscard]] bool water() const { return oxygens == 1 && hydrogens == 2; }
  };
  std::vector<Molecule> molecules;
  std::vector<int> rowOf;
  oxygens.reserve(n);
  hydrogens.reserve(n);
  rowOf.reserve(n);
  MoleculeRows rows(n, [&](std::size_t i) { return cloud.pts[i].molID; });

  for (std::size_t i = 0; i < n; ++i) {
    const auto &pt = cloud.pts[i];
    if (!std::isfinite(pt.x) || !std::isfinite(pt.y) || !std::isfinite(pt.z)) {
      return false;
    }
    if (pt.type != oxygenType && pt.type != hydrogenType) {
      continue;
    }
    const int row = rows(pt.molID);
    if (static_cast<std::size_t>(row) == molecules.size()) {
      molecules.emplace_back();
    }
    Molecule &molecule = molecules[static_cast<std::size_t>(row)];
    if (pt.type == oxygenType) {
      oxygens.push_back(i);
      rowOf.push_back(row);
      ++molecule.oxygens;
    } else {
      hydrogens.push_back(i);
      if (molecule.hydrogens < 2) {
        molecule.h[static_cast<std::size_t>(molecule.hydrogens)] = i;
      }
      ++molecule.hydrogens;
    }
  }
  if (oxygens.empty()) {
    return true;
  }
  out.molIds.reserve(oxygens.size());
  out.oxygenIndices.reserve(oxygens.size());
  for (auto *column : {&out.ohMidVectors, &out.bisectorUnit, &out.hhVectors, &out.hhUnit}) {
    column->reserve(3 * oxygens.size());
  }

  const bool hasMolGrouping =
      std::any_of(molecules.begin(), molecules.end(), [](const Molecule &m) { return m.water(); });

  auto appendWater = [&](std::size_t oi, std::size_t h1, std::size_t h2) {
    const auto &po = cloud.pts[oi];
    const auto &p1 = cloud.pts[h1];
    const auto &p2 = cloud.pts[h2];
    const auto d1 = imageOf(cell, p1.x - po.x, p1.y - po.y, p1.z - po.z);
    const auto d2 = imageOf(cell, p2.x - po.x, p2.y - po.y, p2.z - po.z);

    const double mx = 0.5 * (d1[0] + d2[0]);
    const double my = 0.5 * (d1[1] + d2[1]);
    const double mz = 0.5 * (d1[2] + d2[2]);
    const double mNorm = seams::vec3::norm({mx, my, mz});

    const double hx = d2[0] - d1[0];
    const double hy = d2[1] - d1[1];
    const double hz = d2[2] - d1[2];
    const double hNorm = seams::vec3::norm({hx, hy, hz});

    out.molIds.push_back(po.molID);
    out.oxygenIndices.push_back(static_cast<int>(oi));
    out.ohMidVectors.insert(out.ohMidVectors.end(), {mx, my, mz});
    if (mNorm > 1e-15) {
      out.bisectorUnit.insert(out.bisectorUnit.end(),
                              {mx / mNorm, my / mNorm, mz / mNorm});
    } else {
      out.bisectorUnit.insert(out.bisectorUnit.end(), {0.0, 0.0, 0.0});
    }
    out.hhVectors.insert(out.hhVectors.end(), {hx, hy, hz});
    if (hNorm > 1e-15) {
      out.hhUnit.insert(out.hhUnit.end(),
                        {hx / hNorm, hy / hNorm, hz / hNorm});
    } else {
      out.hhUnit.insert(out.hhUnit.end(), {0.0, 0.0, 0.0});
    }
  };

  if (hasMolGrouping) {
    for (std::size_t k = 0; k < oxygens.size(); ++k) {
      const Molecule &molecule = molecules[static_cast<std::size_t>(rowOf[k])];
      if (!molecule.water()) {
        continue;
      }
      auto [h1, h2] = molecule.h;
      if (cloud.pts[h1].atomID > cloud.pts[h2].atomID) {
        std::swap(h1, h2);
      }
      appendWater(oxygens[k], h1, h2);
    }
    return true;
  }

  const double cut2 = covalentCutoff * covalentCutoff;
  std::vector<std::uint8_t> hUsed(hydrogens.size(), 0);
  for (std::size_t oi : oxygens) {
    const auto &po = cloud.pts[oi];
    double best1 = cut2;
    double best2 = cut2;
    std::size_t idx1 = hydrogens.size();
    std::size_t idx2 = hydrogens.size();
    for (std::size_t k = 0; k < hydrogens.size(); ++k) {
      if (hUsed[k] != 0) {
        continue;
      }
      const auto &ph = cloud.pts[hydrogens[k]];
      const auto dr = imageOf(cell, ph.x - po.x, ph.y - po.y, ph.z - po.z);
      const double r2 = seams::vec3::squared(dr);
      if (r2 < best1) {
        best2 = best1;
        idx2 = idx1;
        best1 = r2;
        idx1 = k;
      } else if (r2 < best2) {
        best2 = r2;
        idx2 = k;
      }
    }
    if (idx1 < hydrogens.size() && idx2 < hydrogens.size()) {
      hUsed[idx1] = 1;
      hUsed[idx2] = 1;
      std::size_t h1 = hydrogens[idx1];
      std::size_t h2 = hydrogens[idx2];
      if (cloud.pts[h1].atomID > cloud.pts[h2].atomID) {
        std::swap(h1, h2);
      }
      appendWater(oi, h1, h2);
    }
  }
  return true;
}

bool moleculeDipoleVectors(const double *xyz, std::size_t nAtoms,
                           const BoxCell &cell, const int *molIds,
                           const double *charges, DipoleVectorsResult &out) {
  out = DipoleVectorsResult{};
  if (!cell.ok || nAtoms == 0 || xyz == nullptr || molIds == nullptr) {
    return false;
  }
  if (!finiteArray(xyz, 3 * nAtoms)) {
    return false;
  }
  if (charges != nullptr && !finiteArray(charges, nAtoms)) {
    return false;
  }

  // The atoms of each molecule, one after the other.
  MoleculeRows rows(nAtoms, [&](std::size_t i) { return molIds[i]; });
  std::vector<int> rowOf(nAtoms);
  std::vector<std::size_t> start;
  for (std::size_t i = 0; i < nAtoms; ++i) {
    const int row = i > 0 && molIds[i] == molIds[i - 1] ? rowOf[i - 1] : rows(molIds[i]);
    rowOf[i] = row;
    if (static_cast<std::size_t>(row) == out.molIds.size()) {
      out.molIds.push_back(molIds[i]);
      start.push_back(0);
    }
    ++start[static_cast<std::size_t>(row)];
  }
  std::exclusive_scan(start.begin(), start.end(), start.begin(), std::size_t{0});
  std::vector<std::size_t> grouped(nAtoms);
  {
    std::vector<std::size_t> next = start;
    for (std::size_t i = 0; i < nAtoms; ++i) {
      grouped[next[static_cast<std::size_t>(rowOf[i])]++] = i;
    }
  }
  start.push_back(nAtoms);

  const std::size_t nMols = out.molIds.size();
  out.dipoles.resize(3 * nMols, 0.0);
  out.unitVectors.resize(3 * nMols, 0.0);
  out.magnitudes.resize(nMols, 0.0);

  std::vector<std::array<double, 3>> relCoords;
  for (std::size_t m = 0; m < nMols; ++m) {
    const std::size_t *atoms = grouped.data() + start[m];
    const std::size_t k = start[m + 1] - start[m];
    const std::size_t a0 = atoms[0];
    const double x0 = xyz[3 * a0];
    const double y0 = xyz[3 * a0 + 1];
    const double z0 = xyz[3 * a0 + 2];

    relCoords.resize(k);
    relCoords[0] = {0.0, 0.0, 0.0};
    double cx = 0.0;
    double cy = 0.0;
    double cz = 0.0;
    for (std::size_t j = 1; j < k; ++j) {
      const std::size_t aj = atoms[j];
      relCoords[j] = imageOf(cell, xyz[3 * aj] - x0, xyz[3 * aj + 1] - y0, xyz[3 * aj + 2] - z0);
      cx += relCoords[j][0];
      cy += relCoords[j][1];
      cz += relCoords[j][2];
    }

    double dipole[3] = {0.0, 0.0, 0.0};
    if (charges != nullptr) {
      const double invK = 1.0 / static_cast<double>(k);
      cx *= invK;
      cy *= invK;
      cz *= invK;
      for (std::size_t j = 0; j < k; ++j) {
        const double q = charges[atoms[j]];
        const double arm[3] = {relCoords[j][0] - cx, relCoords[j][1] - cy, relCoords[j][2] - cz};
        rgsafemath::geometry::move_along3(dipole, q, arm, dipole);
      }
    } else if (k > 1) {
      const double invOther = 1.0 / static_cast<double>(k - 1);
      dipole[0] = cx * invOther;
      dipole[1] = cy * invOther;
      dipole[2] = cz * invOther;
    }

    const double norm = seams::vec3::norm(dipole);
    std::copy_n(dipole, 3, &out.dipoles[3 * m]);
    out.magnitudes[m] = norm;
    if (norm > 1e-15) {
      for (std::size_t c = 0; c < 3; ++c) {
        out.unitVectors[3 * m + c] = dipole[c] / norm;
      }
    }
  }
  return true;
}

bool moleculeDipoleVectors(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const int *molIdsOverride, const double *charges,
    DipoleVectorsResult &out) {
  const BoxCell cell = BoxCell::fromCloud(cloud);
  if (!cell.ok || cloud.nop <= 0 ||
      cloud.pts.size() < static_cast<std::size_t>(cloud.nop)) {
    out = DipoleVectorsResult{};
    return false;
  }
  const auto n = static_cast<std::size_t>(cloud.nop);
  std::vector<double> xyz(3 * n);
  std::vector<int> storedMols;
  if (molIdsOverride == nullptr) {
    storedMols.resize(n);
  }
  for (std::size_t i = 0; i < n; ++i) {
    xyz[3 * i] = cloud.pts[i].x;
    xyz[3 * i + 1] = cloud.pts[i].y;
    xyz[3 * i + 2] = cloud.pts[i].z;
    if (molIdsOverride == nullptr) {
      storedMols[i] = cloud.pts[i].molID;
    }
  }
  const int *mols =
      (molIdsOverride != nullptr) ? molIdsOverride : storedMols.data();
  return moleculeDipoleVectors(xyz.data(), n, cell, mols, charges, out);
}

bool axisOrderParameters(const double *vectors, std::size_t nVectors,
                         const double axis[3], OrientationOrderResult &out) {
  out = OrientationOrderResult{};
  if (axis == nullptr || !finiteArray(axis, 3)) {
    return false;
  }
  const double aNorm = seams::vec3::norm(axis);
  if (!(aNorm > 0.0) || !std::isfinite(aNorm)) {
    return false;
  }
  if (nVectors == 0) {
    return true;
  }
  if (vectors == nullptr || !finiteArray(vectors, 3 * nVectors)) {
    return false;
  }

  const double ex = axis[0] / aNorm;
  const double ey = axis[1] / aNorm;
  const double ez = axis[2] / aNorm;
  const double nan = std::numeric_limits<double>::quiet_NaN();

  out.cosTheta.assign(nVectors, nan);
  out.p2.assign(nVectors, nan);
  double sumP1 = 0.0;
  double sumP2 = 0.0;
  std::size_t validCount = 0;

  for (std::size_t i = 0; i < nVectors; ++i) {
    const double vx = vectors[3 * i];
    const double vy = vectors[3 * i + 1];
    const double vz = vectors[3 * i + 2];
    const double vNorm = seams::vec3::norm(vectors + 3 * i);
    if (!(vNorm > 1e-15)) {
      continue;
    }
    const double c = std::clamp(seams::vec3::dot({vx, vy, vz}, {ex, ey, ez}) / vNorm, -1.0, 1.0);
    const double p2Val = 0.5 * (3.0 * c * c - 1.0);
    out.cosTheta[i] = c;
    out.p2[i] = p2Val;
    sumP1 += c;
    sumP2 += p2Val;
    ++validCount;
  }

  out.nValid = validCount;
  if (validCount > 0) {
    const double inv = 1.0 / static_cast<double>(validCount);
    out.meanP1 = sumP1 * inv;
    out.meanP2 = sumP2 * inv;
  } else {
    out.meanP1 = nan;
    out.meanP2 = nan;
  }
  return true;
}

bool fitDiffusionCurve(const std::vector<double> &lagTime,
                       const std::vector<double> &msdTotal,
                       const std::vector<double> &msdAxial,
                       const std::vector<double> &msdLateral, double tStart,
                       double tEnd, DiffusionFitResult &out) {
  out = DiffusionFitResult{};
  const std::size_t n = lagTime.size();
  if (n < 2 || msdTotal.size() != n || msdAxial.size() != n ||
      msdLateral.size() != n) {
    return false;
  }
  double lo = 0.0;
  double hi = 0.0;
  if (!resolveTimeWindow(lagTime, tStart, tEnd, lo, hi)) {
    return false;
  }

  std::vector<double> tx;
  std::vector<double> yTot;
  std::vector<double> yAx;
  std::vector<double> yLat;
  std::vector<double> ones;
  std::vector<double> logT;
  std::vector<double> logMsd;
  std::vector<double> logW;

  for (std::size_t i = 0; i < n; ++i) {
    const double t = lagTime[i];
    if (t < lo - 1e-12 * hi || t > hi + 1e-12 * hi) {
      continue;
    }
    if (!std::isfinite(t) || !std::isfinite(msdTotal[i]) ||
        !std::isfinite(msdAxial[i]) || !std::isfinite(msdLateral[i])) {
      continue;
    }
    tx.push_back(t);
    yTot.push_back(msdTotal[i]);
    yAx.push_back(msdAxial[i]);
    yLat.push_back(msdLateral[i]);
    ones.push_back(1.0);
    if (t > 0.0 && msdTotal[i] > 1e-20) {
      logT.push_back(t);
      logMsd.push_back(msdTotal[i]);
      logW.push_back(1.0);
    }
  }

  if (tx.size() < 2) {
    return false;
  }
  const auto regTot = fitWeightedLine(tx, yTot, ones);
  const auto regAx = fitWeightedLine(tx, yAx, ones);
  const auto regLat = fitWeightedLine(tx, yLat, ones);
  if (!regTot.ok || !regAx.ok || !regLat.ok) {
    return false;
  }
  out.dTotal = regTot.slope / 6.0;
  out.dAxial = regAx.slope / 2.0;
  out.dLateral = regLat.slope / 4.0;
  out.r2Total = regTot.r2;

  if (logT.size() >= 2) {
    logs(logT);
    logs(logMsd);
    const auto regAlpha = fitWeightedLine(logT, logMsd, logW);
    if (regAlpha.ok) {
      out.alpha = regAlpha.slope;
      out.alphaFitted = true;
    }
  }
  return true;
}

bool fitCorrelationDecay(const std::vector<double> &lagTime,
                         const std::vector<double> &corr, double tStart,
                         double tEnd, DecayFitResult &out) {
  out = DecayFitResult{};
  const std::size_t n = lagTime.size();
  if (n < 2 || corr.size() != n) {
    return false;
  }
  double lo = 0.0;
  double hi = 0.0;
  if (tStart == 0.0 && tEnd == 0.0) {
    lo = 0.0;
    hi = lagTime.back();
    if (!(hi > 0.0) || !std::isfinite(hi)) {
      return false;
    }
  } else if (!resolveTimeWindow(lagTime, tStart, tEnd, lo, hi)) {
    return false;
  }

  // Trapezoidal integral up to first non-positive crossing.
  double integral = 0.0;
  for (std::size_t i = 1; i < n; ++i) {
    if (!std::isfinite(lagTime[i - 1]) || !std::isfinite(lagTime[i]) ||
        !std::isfinite(corr[i - 1]) || !std::isfinite(corr[i])) {
      break;
    }
    const double dtStep = lagTime[i] - lagTime[i - 1];
    if (!(dtStep > 0.0)) {
      break;
    }
    if (corr[i - 1] <= 0.0) {
      break;
    }
    if (corr[i] <= 0.0) {
      const double frac = corr[i - 1] / (corr[i - 1] - corr[i]);
      integral += 0.5 * corr[i - 1] * (dtStep * frac);
      break;
    }
    integral += 0.5 * (corr[i - 1] + corr[i]) * dtStep;
  }
  out.tauIntegral = integral;

  std::vector<double> tx;
  std::vector<double> logC;
  std::vector<double> weights;
  for (std::size_t i = 0; i < n; ++i) {
    const double t = lagTime[i];
    const double c = corr[i];
    if (t < lo - 1e-12 * std::max(1.0, hi) ||
        t > hi + 1e-12 * std::max(1.0, hi)) {
      continue;
    }
    if (!std::isfinite(t) || !std::isfinite(c)) {
      continue;
    }
    if (c <= 1e-6) {
      if (t > lo) {
        break;
      }
      continue;
    }
    tx.push_back(t);
    logC.push_back(c);
    weights.push_back(c * c);
  }

  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (tx.size() >= 2) {
    logs(logC);
    const auto reg = fitWeightedLine(tx, logC, weights);
    if (reg.ok && reg.slope < -1e-15) {
      out.tauExp = -1.0 / reg.slope;
      out.amplitude = rgsafemath::exp_certified(reg.intercept);
      out.r2 = reg.r2;
    } else {
      out.tauExp = nan;
      out.amplitude = nan;
      out.r2 = reg.r2;
    }
  } else {
    out.tauExp = nan;
    out.amplitude = nan;
    out.r2 = 0.0;
  }
  return true;
}

MsdAccumulator::MsdAccumulator(std::size_t nParticles, std::size_t maxLag,
                               std::size_t originStride, double dt,
                               const double axis[3])
    : nParticles_(nParticles), maxLag_(maxLag), originStride_(originStride),
      dt_(dt) {
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  if (nParticles == 0 || nParticles > kMaxTriples || maxLag > kMaxLag ||
      originStride == 0 || !(dt > 0.0) || !std::isfinite(dt) ||
      axis == nullptr || !finiteArray(axis, 3)) {
    return;
  }
  unwrapper_.reset(nParticles);
  const double aNorm = seams::vec3::norm(axis);
  if (!(aNorm > 0.0) || !std::isfinite(aNorm)) {
    return;
  }
  axisUnit_ = {axis[0] / aNorm, axis[1] / aNorm, axis[2] / aNorm};
  scratchUnwrapped_.resize(3 * nParticles, 0.0);
  if (maxLag_ > 0) {
    sumTotal_.assign(maxLag_ + 1, 0.0);
    sumAxial_.assign(maxLag_ + 1, 0.0);
    sumLateral_.assign(maxLag_ + 1, 0.0);
    originCounts_.assign(maxLag_ + 1, 0);
  }
  valid_ = true;
}

std::size_t MsdAccumulator::numLags() const noexcept {
  if (!valid_ || framesSeen_ == 0) {
    return 0;
  }
  if (maxLag_ > 0) {
    return std::min(framesSeen_, maxLag_ + 1);
  }
  return framesSeen_;
}

bool MsdAccumulator::push(const double *xyz, std::size_t nParticles,
                          const double *box9OrNull) {
  if (!valid_ || xyz == nullptr || nParticles != nParticles_) {
    return false;
  }
  if (!finiteArray(xyz, 3 * nParticles_)) {
    return false;
  }

  const double *coords = xyz;
  if (box9OrNull != nullptr) {
    if (framesSeen_ > 0 && !usedBox_) {
      return false;
    }
    const BoxCell cell = BoxCell::fromBox9(box9OrNull);
    if (!unwrapper_.pushFrame(xyz, nParticles_, cell,
                              scratchUnwrapped_.data())) {
      return false;
    }
    usedBox_ = true;
    coords = scratchUnwrapped_.data();
  } else if (framesSeen_ > 0 && usedBox_) {
    return false;
  }

  const std::size_t curFrame = framesSeen_;
  if (maxLag_ == 0) {
    sumTotal_.resize(curFrame + 1, 0.0);
    sumAxial_.resize(curFrame + 1, 0.0);
    sumLateral_.resize(curFrame + 1, 0.0);
    originCounts_.resize(curFrame + 1, 0);
  } else {
    while (!activeOrigins_.empty() &&
           curFrame - activeOrigins_.front().frameIndex > maxLag_) {
      activeOrigins_.pop_front();
    }
  }

  const double ex = axisUnit_[0];
  const double ey = axisUnit_[1];
  const double ez = axisUnit_[2];

  for (const auto &origin : activeOrigins_) {
    const std::size_t lag = curFrame - origin.frameIndex;
    if (maxLag_ > 0 && lag > maxLag_) {
      continue;
    }
    // The axis is a unit vector, so the lateral sum is the total less the
    // axial one.
    double tot = 0.0;
    double ax = 0.0;
    const double *orig = origin.coords.data();
    const double axis[3] = {ex, ey, ez};
    for (std::size_t first = 0; first < nParticles_; first += kBlock) {
      const std::size_t n = std::min(kBlock, nParticles_ - first);
      double step[3 * kBlock];
      double proj[kBlock];
      for (std::size_t k = 0; k < 3 * n; ++k) {
        step[k] = coords[3 * first + k] - orig[3 * first + k];
      }
      for (std::size_t i = 0; i < n; ++i) {
        proj[i] = rgsafemath::geometry::dot3(step + 3 * i, axis);
      }
      tot += rgsafemath::dot_plain_simd(step, step, 3 * n);
      ax += rgsafemath::dot_plain_simd(proj, proj, n);
    }
    sumTotal_[lag] += tot;
    sumAxial_[lag] += ax;
    sumLateral_[lag] += std::max(0.0, tot - ax);
    originCounts_[lag] += 1;
  }

  if (curFrame % originStride_ == 0) {
    OriginSlot slot;
    slot.frameIndex = curFrame;
    slot.coords.assign(coords, coords + 3 * nParticles_);
    activeOrigins_.push_back(std::move(slot));
    originCounts_[0] += 1;
  }

  ++framesSeen_;
  return true;
}

void MsdAccumulator::curve(std::vector<double> &lagTime,
                           std::vector<double> &total,
                           std::vector<double> &axial,
                           std::vector<double> &lateral,
                           std::vector<std::size_t> &nOrigins) const {
  const std::size_t m = numLags();
  lagTime.resize(m);
  total.resize(m);
  axial.resize(m);
  lateral.resize(m);
  nOrigins.resize(m);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < m; ++k) {
    lagTime[k] = static_cast<double>(k) * dt_;
    nOrigins[k] = originCounts_[k];
    if (k == 0) {
      total[k] = originCounts_[0] > 0 ? 0.0 : nan;
      axial[k] = originCounts_[0] > 0 ? 0.0 : nan;
      lateral[k] = originCounts_[0] > 0 ? 0.0 : nan;
    } else if (originCounts_[k] > 0) {
      const double inv =
          1.0 / (static_cast<double>(originCounts_[k]) *
                 static_cast<double>(nParticles_));
      total[k] = sumTotal_[k] * inv;
      axial[k] = sumAxial_[k] * inv;
      lateral[k] = sumLateral_[k] * inv;
    } else {
      total[k] = nan;
      axial[k] = nan;
      lateral[k] = nan;
    }
  }
}

bool MsdAccumulator::fit(double tStart, double tEnd,
                         DiffusionFitResult &out) const {
  std::vector<double> lag;
  std::vector<double> tot;
  std::vector<double> ax;
  std::vector<double> lat;
  std::vector<std::size_t> counts;
  curve(lag, tot, ax, lat, counts);
  return fitDiffusionCurve(lag, tot, ax, lat, tStart, tEnd, out);
}

HbondLifetimeAccumulator::HbondLifetimeAccumulator(std::size_t maxLag,
                                                   std::size_t originStride,
                                                   double dt, bool directed)
    : maxLag_(maxLag), originStride_(originStride), dt_(dt),
      directed_(directed) {
  if (maxLag > kMaxLag || originStride == 0 || !(dt > 0.0) ||
      !std::isfinite(dt)) {
    return;
  }
  if (maxLag_ > 0) {
    intermittentNum_.assign(maxLag_ + 1, 0.0);
    continuousNum_.assign(maxLag_ + 1, 0.0);
    denom_.assign(maxLag_ + 1, 0.0);
    originCounts_.assign(maxLag_ + 1, 0);
  }
  valid_ = true;
}

std::size_t HbondLifetimeAccumulator::numLags() const noexcept {
  if (!valid_ || framesSeen_ == 0) {
    return 0;
  }
  if (maxLag_ > 0) {
    return std::min(framesSeen_, maxLag_ + 1);
  }
  return framesSeen_;
}

bool HbondLifetimeAccumulator::push(const int *donors, const int *acceptors,
                                    std::size_t nEdges) {
  if (!valid_) {
    return false;
  }
  if (nEdges > 0 && (donors == nullptr || acceptors == nullptr)) {
    return false;
  }

  curEdges_.clear();
  curEdges_.reserve(nEdges);
  for (std::size_t i = 0; i < nEdges; ++i) {
    curEdges_.push_back(packEdge(donors[i], acceptors[i], directed_));
  }
  std::sort(curEdges_.begin(), curEdges_.end());
  curEdges_.erase(std::unique(curEdges_.begin(), curEdges_.end()),
                  curEdges_.end());

  const std::size_t curFrame = framesSeen_;
  if (maxLag_ == 0) {
    intermittentNum_.resize(curFrame + 1, 0.0);
    continuousNum_.resize(curFrame + 1, 0.0);
    denom_.resize(curFrame + 1, 0.0);
    originCounts_.resize(curFrame + 1, 0);
  } else {
    while (!activeOrigins_.empty() &&
           curFrame - activeOrigins_.front().frameIndex > maxLag_) {
      activeOrigins_.pop_front();
    }
  }

  for (auto &origin : activeOrigins_) {
    const std::size_t lag = curFrame - origin.frameIndex;
    if (maxLag_ > 0 && lag > maxLag_) {
      continue;
    }
    const std::size_t nInter =
        (origin.initialEdges.empty() || curEdges_.empty())
            ? 0
            : sortedIntersectionCount(origin.initialEdges, curEdges_);
    if (!origin.survivingEdges.empty()) {
      if (curEdges_.empty()) {
        origin.survivingEdges.clear();
      } else {
        inplaceSortedIntersection(origin.survivingEdges, curEdges_);
      }
    }
    const std::size_t nCont = origin.survivingEdges.size();

    intermittentNum_[lag] += static_cast<double>(nInter);
    continuousNum_[lag] += static_cast<double>(nCont);
    denom_[lag] += static_cast<double>(origin.initialEdges.size());
    originCounts_[lag] += 1;
  }

  if (curFrame % originStride_ == 0) {
    OriginSlot slot;
    slot.frameIndex = curFrame;
    slot.initialEdges = curEdges_;
    slot.survivingEdges = curEdges_;
    const auto nInit = static_cast<double>(slot.initialEdges.size());
    intermittentNum_[0] += nInit;
    continuousNum_[0] += nInit;
    denom_[0] += nInit;
    originCounts_[0] += 1;
    activeOrigins_.push_back(std::move(slot));
  }

  ++framesSeen_;
  return true;
}

void HbondLifetimeAccumulator::curve(std::vector<double> &lagTime,
                                     std::vector<double> &cIntermittent,
                                     std::vector<double> &sContinuous,
                                     std::vector<std::size_t> &nOrigins) const {
  const std::size_t m = numLags();
  lagTime.resize(m);
  cIntermittent.resize(m);
  sContinuous.resize(m);
  nOrigins.resize(m);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < m; ++k) {
    lagTime[k] = static_cast<double>(k) * dt_;
    nOrigins[k] = originCounts_[k];
    if (denom_[k] > 0.0) {
      cIntermittent[k] = intermittentNum_[k] / denom_[k];
      sContinuous[k] = continuousNum_[k] / denom_[k];
    } else {
      cIntermittent[k] = nan;
      sContinuous[k] = nan;
    }
  }
}

bool HbondLifetimeAccumulator::fit(double tStart, double tEnd,
                                   DecayFitResult &intermittentFit,
                                   DecayFitResult &continuousFit) const {
  std::vector<double> lag;
  std::vector<double> cHb;
  std::vector<double> sHb;
  std::vector<std::size_t> counts;
  curve(lag, cHb, sHb, counts);
  if (!fitCorrelationDecay(lag, cHb, tStart, tEnd, intermittentFit)) {
    return false;
  }
  return fitCorrelationDecay(lag, sHb, tStart, tEnd, continuousFit);
}

ReorientationAccumulator::ReorientationAccumulator(std::size_t nVectors,
                                                   std::size_t maxLag,
                                                   std::size_t originStride,
                                                   double dt)
    : nVectors_(nVectors), maxLag_(maxLag), originStride_(originStride),
      dt_(dt) {
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  if (nVectors == 0 || nVectors > kMaxTriples || maxLag > kMaxLag ||
      originStride == 0 || !(dt > 0.0) || !std::isfinite(dt)) {
    return;
  }
  if (maxLag_ > 0) {
    sumC1_.assign(maxLag_ + 1, 0.0);
    sumC2_.assign(maxLag_ + 1, 0.0);
    pairCounts_.assign(maxLag_ + 1, 0);
    originCounts_.assign(maxLag_ + 1, 0);
  }
  valid_ = true;
}

std::size_t ReorientationAccumulator::numLags() const noexcept {
  if (!valid_ || framesSeen_ == 0) {
    return 0;
  }
  if (maxLag_ > 0) {
    return std::min(framesSeen_, maxLag_ + 1);
  }
  return framesSeen_;
}

bool ReorientationAccumulator::push(const double *vectors,
                                    std::size_t nVectors) {
  if (!valid_ || vectors == nullptr || nVectors != nVectors_) {
    return false;
  }
  if (!finiteArray(vectors, 3 * nVectors_)) {
    return false;
  }

  // The x, y and z of the unit vectors in three rows, with zeros up to a
  // multiple of eight. A vector that is not valid is zero.
  const std::size_t row = (nVectors_ + 7) / 8 * 8;
  std::vector<double> units(3 * row, 0.0);
  std::vector<std::uint8_t> validMask(nVectors_, 0);
  std::size_t nValidNow = 0;
  for (std::size_t i = 0; i < nVectors_; ++i) {
    const double norm = seams::vec3::norm(vectors + 3 * i);
    if (norm > 1e-15) {
      units[i] = vectors[3 * i] / norm;
      units[row + i] = vectors[3 * i + 1] / norm;
      units[2 * row + i] = vectors[3 * i + 2] / norm;
      validMask[i] = 1;
      ++nValidNow;
    }
  }

  const std::size_t curFrame = framesSeen_;
  if (maxLag_ == 0) {
    sumC1_.resize(curFrame + 1, 0.0);
    sumC2_.resize(curFrame + 1, 0.0);
    pairCounts_.resize(curFrame + 1, 0);
    originCounts_.resize(curFrame + 1, 0);
  } else {
    while (!activeOrigins_.empty() &&
           curFrame - activeOrigins_.front().frameIndex > maxLag_) {
      activeOrigins_.pop_front();
    }
  }

  for (const auto &origin : activeOrigins_) {
    const std::size_t lag = curFrame - origin.frameIndex;
    if (maxLag_ > 0 && lag > maxLag_) {
      continue;
    }
    double c1Acc = 0.0;
    double c2Acc = 0.0;
    // A vector that is not valid is zero, so it adds nothing to either sum.
    addCosines(origin.unitVectors.data(), units.data(), nVectors_, row, c1Acc, c2Acc);
    std::size_t nPairs = nVectors_;
    if (nValidNow < nVectors_ || origin.valid < nVectors_) {
      nPairs = 0;
      for (std::size_t i = 0; i < nVectors_; ++i) {
        nPairs += static_cast<std::size_t>(origin.mask[i] & validMask[i]);
      }
    }
    c2Acc = 1.5 * c2Acc - 0.5 * static_cast<double>(nPairs);
    sumC1_[lag] += c1Acc;
    sumC2_[lag] += c2Acc;
    pairCounts_[lag] += nPairs;
    originCounts_[lag] += 1;
  }

  if (curFrame % originStride_ == 0) {
    sumC1_[0] += static_cast<double>(nValidNow);
    sumC2_[0] += static_cast<double>(nValidNow);
    pairCounts_[0] += nValidNow;
    originCounts_[0] += 1;
    OriginSlot slot;
    slot.frameIndex = curFrame;
    slot.unitVectors = std::move(units);
    slot.mask = std::move(validMask);
    slot.valid = nValidNow;
    activeOrigins_.push_back(std::move(slot));
  }

  ++framesSeen_;
  return true;
}

void ReorientationAccumulator::curve(std::vector<double> &lagTime,
                                     std::vector<double> &c1,
                                     std::vector<double> &c2,
                                     std::vector<std::size_t> &nOrigins) const {
  const std::size_t m = numLags();
  lagTime.resize(m);
  c1.resize(m);
  c2.resize(m);
  nOrigins.resize(m);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < m; ++k) {
    lagTime[k] = static_cast<double>(k) * dt_;
    nOrigins[k] = originCounts_[k];
    if (pairCounts_[k] > 0) {
      const double inv = 1.0 / static_cast<double>(pairCounts_[k]);
      c1[k] = sumC1_[k] * inv;
      c2[k] = sumC2_[k] * inv;
    } else {
      c1[k] = nan;
      c2[k] = nan;
    }
  }
}

bool ReorientationAccumulator::fit(double tStart, double tEnd,
                                   DecayFitResult &c1Fit,
                                   DecayFitResult &c2Fit) const {
  std::vector<double> lag;
  std::vector<double> c1Vec;
  std::vector<double> c2Vec;
  std::vector<std::size_t> counts;
  curve(lag, c1Vec, c2Vec, counts);
  if (!fitCorrelationDecay(lag, c1Vec, tStart, tEnd, c1Fit)) {
    return false;
  }
  return fitCorrelationDecay(lag, c2Vec, tStart, tEnd, c2Fit);
}

} // namespace traj
