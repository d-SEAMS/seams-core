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

#include <nucleation_pathway.hpp>

#include <bop.hpp>
#include <cluster_rows.hpp>
#include <local_symmetry.hpp>
#include <franzblau.hpp>
#include <generic.hpp>
#include <neighbours.hpp>
#include <order_rows.hpp>
#include <ylm_cartesian.hpp>

#include <citations_registry.hpp>
#include <centred.hpp>
#include <q6_summary.hpp>
#include <rgsafemath.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace nucleation {
namespace {

struct Tag {
  bool cubic = false;
  bool hex = false;
};

struct Component {
  int size = 0;
  int cubic = 0;
  int hex = 0;
};

Component largestComponent(const std::vector<int> &offsets,
                           const std::vector<int> &cols,
                           const std::vector<char> &mask,
                           const std::vector<Tag> &tag) {
  const auto members = clump::largestComponent(offsets, cols, mask);
  Component out;
  out.size = static_cast<int>(members.size());
  for (const int i : members) {
    out.cubic += tag[static_cast<std::size_t>(i)].cubic ? 1 : 0;
    out.hex += tag[static_cast<std::size_t>(i)].hex ? 1 : 0;
  }
  return out;
}

void storeComponent(int &n, int &c, int &h, const Component &part) {
  n = part.size;
  c = part.cubic;
  h = part.hex;
}

double pearson(seams::rows::FitRows &rows, const double *x, const double *y, std::size_t n) {
  rows.centre(x, y, n);
  const double dx = rows.xx();
  const double dy = rows.yy();
  if (!(dx > 0) || !(dy > 0)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  // The product of the squared norms can underflow even when both
  // norms and the covariance are representable.
  const double scale = rgsafemath::sqrt_inline(dx) * rgsafemath::sqrt_inline(dy);
  return rows.xy() / scale;
}

std::vector<double> firstDifference(const std::vector<double> &series) {
  std::vector<double> out;
  if (series.size() < 2) {
    return out;
  }
  out.resize(series.size() - 1);
  const seams::rows::ScaledSeries scaled(series.data(), series.size());
  const double *values = scaled.data();
  for (std::size_t i = 0; i + 1 < series.size(); ++i) {
    out[i] = values[i + 1] - values[i];
  }
  return out;
}

} // namespace

double stackFraction(int cubic, int hexagonal) {
  const int den = cubic + hexagonal;
  if (den <= 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return static_cast<double>(cubic) / static_cast<double>(den);
}

HalfRise halfRise(const std::vector<double> &series) {
  HalfRise out;
  if (series.empty()) {
    return out;
  }
  int imax = 0;
  for (int i = 1; i < static_cast<int>(series.size()); ++i) {
    if (series[static_cast<std::size_t>(i)] >
        series[static_cast<std::size_t>(imax)]) {
      imax = i;
    }
  }
  out.start = series[0];
  out.maximum = series[static_cast<std::size_t>(imax)];
  if (!(out.maximum > out.start)) {
    return out;
  }
  out.level = out.start + 0.5 * (out.maximum - out.start);
  for (int i = 0; i < static_cast<int>(series.size()); ++i) {
    if (series[static_cast<std::size_t>(i)] >= out.level) {
      out.ok = true;
      out.index = i;
      return out;
    }
  }
  return out;
}

Ascent finalAscent(const std::vector<double> &series) {
  Ascent out;
  if (series.empty()) {
    out.index = -1;
    return out;
  }
  int imax = 0;
  for (int i = 1; i < static_cast<int>(series.size()); ++i) {
    if (series[static_cast<std::size_t>(i)] >
        series[static_cast<std::size_t>(imax)]) {
      imax = i;
    }
  }
  int i = imax;
  while (i > 0 && series[static_cast<std::size_t>(i - 1)] <
                      series[static_cast<std::size_t>(i)]) {
    --i;
  }
  out.index = i;
  out.maxIndex = imax;
  out.baseline = series[static_cast<std::size_t>(i)];
  out.maximum = series[static_cast<std::size_t>(imax)];
  out.climbed = out.maximum > out.baseline;
  return out;
}

GrowBasin growBasin(const std::vector<double> &series) {
  GrowBasin out;
  const Ascent climb = finalAscent(series);
  if (!climb.climbed) {
    return out;
  }
  out.occupied = true;
  out.barrier = climb.baseline;
  out.index = climb.index;
  return out;
}

CommittorCall committorOf(const std::vector<double> &series, int molecules) {
  CommittorCall out;
  out.basin = growBasin(series);
  if (series.empty() || molecules <= 0) {
    return out;
  }
  const double cap = 2.0 * static_cast<double>(molecules);
  double maximum = series[0];
  for (double value : series) {
    if (value > maximum) {
      maximum = value;
    }
  }
  // A series that stops on 2N, and never goes past it, was cut by the
  // old wall. It is not evidence that the nucleus committed.
  out.cutAtTwiceN = series.back() == cap && maximum == cap;
  if (out.cutAtTwiceN) {
    out.fate = CommittorFate::truncated;
    return out;
  }
  // Ending back on the foot has given the climb back. The replica is
  // committed only while the final size is still strictly above it.
  if (out.basin.occupied && series.back() > out.basin.barrier) {
    out.fate = CommittorFate::committed;
  }
  return out;
}

Lead ringLead(const std::vector<double> &ringFraction,
              const std::vector<double> &iceFraction) {
  Lead out;
  if (ringFraction.size() < 8 || ringFraction.size() != iceFraction.size()) {
    return out;
  }
  const Ascent ring = finalAscent(ringFraction);
  const Ascent ice = finalAscent(iceFraction);
  const HalfRise ringHalf = halfRise(ringFraction);
  const HalfRise iceHalf = halfRise(iceFraction);
  if (!ringHalf.ok || !iceHalf.ok) {
    return out;
  }
  out.ok = true;
  out.halfFrames = iceHalf.index - ringHalf.index;
  if (ring.climbed && ice.climbed) {
    out.ascentFrames = ice.index - ring.index;
  }
  const auto dRing = firstDifference(ringFraction);
  const auto dIce = firstDifference(iceFraction);
  const int n = static_cast<int>(dRing.size());
  seams::rows::FitRows rows(dRing.size());
  // A lag is kept only when at least five differences overlap, and the
  // search stops at 20 frames.
  const int maxLag = std::max(0, std::min(20, n - 5));
  double best = -2;
  int bestLag = 0;
  for (int lag = -maxLag; lag <= maxLag; ++lag) {
    const int t0 = std::max(0, -lag);
    const int t1 = std::min(n, n - lag);
    if (t1 - t0 < 5) {
      continue;
    }
    const double c = pearson(rows, dRing.data() + t0, dIce.data() + (t0 + lag),
                             static_cast<std::size_t>(t1 - t0));
    if (!std::isfinite(c)) {
      continue;
    }
    const bool better = c > best + 1e-12;
    const bool tie = std::abs(c - best) <= 1e-12 &&
                     (std::abs(lag) < std::abs(bestLag) ||
                      (std::abs(lag) == std::abs(bestLag) && lag > bestLag));
    if (better || (std::isfinite(best) && tie) || best < -1) {
      best = c;
      bestLag = lag;
    }
  }
  if (best < -1) {
    out.corrLag = 0;
    out.corr = std::numeric_limits<double>::quiet_NaN();
    return out;
  }
  out.corrLag = bestLag;
  out.corr = best;
  return out;
}

Shift definitionShift(int sizeA, int frameA, int sizeB, int frameB) {
  Shift out;
  out.dSize = sizeB - sizeA;
  out.dFrame = frameB - frameA;
  return out;
}

std::vector<double>
q6DotScore(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
           const std::vector<int> &offsets, const std::vector<int> &cols) {
  constexpr std::size_t kL = 6;
  constexpr std::size_t kWidth = 2 * kL + 1;
  const auto n = static_cast<std::size_t>(cloud.nop);
  // One real row per molecule: Y_6^0, then the real and imaginary parts of
  // each positive order times sqrt(2). Y_6^{-m} = (-1)^m conj(Y_6^m), so the
  // real dot product of two rows is the sum over all thirteen orders.
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  std::vector<double> rows(n * kWidth, 0.0);
  std::vector<double> norm(n, 0.0);
  const double lx = cloud.box[0];
  const double ly = cloud.box[1];
  const double lz = cloud.box[2];
  const gen::FracBox cell = gen::makeFracBox(cloud);
  const bool tilted = cloud.box.size() >= 6;
  for (std::size_t i = 0; i < n; ++i) {
    const auto &pi = cloud.pts[i];
    double re[kWidth] = {};
    double im[kWidth] = {};
    for (int k = offsets[i]; k < offsets[i + 1]; ++k) {
      const auto &pj = cloud.pts[static_cast<std::size_t>(cols[static_cast<std::size_t>(k)])];
      double dx = pj.x - pi.x;
      double dy = pj.y - pi.y;
      double dz = pj.z - pi.z;
      if (tilted) {
        const auto image =
            gen::relDistFromPoint(cell, cloud, cols[static_cast<std::size_t>(k)], pi.x, pi.y, pi.z);
        dx = image[0];
        dy = image[1];
        dz = image[2];
      } else {
        dx -= lx * rgsafemath::round_inline(dx / lx);
        dy -= ly * rgsafemath::round_inline(dy / ly);
        dz -= lz * rgsafemath::round_inline(dz / lz);
      }
      double bondRe[kWidth];
      double bondIm[kWidth];
      seams::ylm::ylmReal(static_cast<int>(kL), dx, dy, dz, bondRe, bondIm);
      for (std::size_t m = kL; m < kWidth; ++m) {
        re[m] += bondRe[m];
        im[m] += bondIm[m];
      }
    }
    double *row = &rows[i * kWidth];
    row[0] = re[kL];
    for (std::size_t m = 1; m <= kL; ++m) {
      row[2 * m - 1] = std::numbers::sqrt2 * re[kL + m];
      row[2 * m] = std::numbers::sqrt2 * im[kL + m];
    }
    norm[i] = rgsafemath::norm2_plain(row, kWidth);
  }
  std::vector<double> score(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const int a = offsets[i];
    const int b = offsets[i + 1];
    if (norm[i] <= 0 || b <= a) {
      continue;
    }
    double sum = 0;
    for (int k = a; k < b; ++k) {
      const auto j = static_cast<std::size_t>(cols[static_cast<std::size_t>(k)]);
      if (norm[j] <= 0) {
        continue;
      }
      sum += rgsafemath::dot_plain_simd(&rows[i * kWidth], &rows[j * kWidth], kWidth) /
             (norm[i] * norm[j]);
    }
    score[i] = sum / static_cast<double>(b - a);
  }
  return score;
}

FrameRecord analyzeFrame(molSys::PointCloud<molSys::Point<double>, double> &cloud,
                         double cutoff, int ringDepth, int typeI, double q6Cut,
                         int frame) {
  FrameRecord rec;
  rec.frame = frame;
  rec.nop = cloud.nop;
  if (cloud.nop <= 0) {
    return rec;
  }
  if (ringDepth < 3 || ringDepth > 7) {
    throw std::invalid_argument("ring depth must be from 3 to 7");
  }
  std::vector<int> offsets;
  std::vector<int> cols;
  if (!nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols, false)) {
    throw std::runtime_error("cutoff neighbour list failed");
  }
  const auto rings = primitive::ringNetwork(offsets, cols, ringDepth);
  for (const auto &ring : rings) {
    const int sz = static_cast<int>(ring.size());
    if (sz >= 0 && sz <= ringDepth) {
      rec.ringCount[sz] += 1;
    }
  }

  std::vector<int> shellClass;
  symm::classifyIceCloud(cloud, shellClass, true);
  std::vector<Tag> tags(static_cast<std::size_t>(cloud.nop));
  std::vector<char> selected(static_cast<std::size_t>(cloud.nop), 0);
  for (int i = 0; i < cloud.nop; ++i) {
    const int k = shellClass[static_cast<std::size_t>(i)];
    if (k == 1) {
      ++rec.symCubic;
      tags[static_cast<std::size_t>(i)].cubic = true;
      selected[static_cast<std::size_t>(i)] = 1;
    } else if (k == 0) {
      ++rec.symHex;
      tags[static_cast<std::size_t>(i)].hex = true;
      selected[static_cast<std::size_t>(i)] = 1;
    }
  }
  storeComponent(rec.nSym, rec.cSym, rec.hSym,
                 largestComponent(offsets, cols, selected, tags));

  auto q6 = chill::q6FromFullCsr(cloud, cutoff, typeI, offsets, cols);
  seams::rows::q6Summary(q6.qlBar, q6Cut, &rec.q6barMean, &rec.q6barP50, &rec.q6barIce, &selected);
  storeComponent(rec.nQ6, rec.cQ6, rec.hQ6,
                 largestComponent(offsets, cols, selected, tags));

  {
    std::vector<int> solidOffsets;
    std::vector<int> solidCols;
    if (!nneigh::orthoFullCsr(cloud, nullptr, kQ6SolidCutoffA, solidOffsets, solidCols,
                              false)) {
      throw std::runtime_error("q6 solid neighbour list failed");
    }
    const auto score = q6DotScore(cloud, solidOffsets, solidCols);
    selected.resize(tags.size());
    for (int i = 0; i < cloud.nop; ++i) {
      selected[static_cast<std::size_t>(i)] = score[static_cast<std::size_t>(i)] > kQ6SolidCut;
    }
    storeComponent(rec.nQ6Solid, rec.cQ6Solid, rec.hQ6Solid,
                   largestComponent(solidOffsets, solidCols, selected, tags));
  }

  std::vector<char> extended(tags.size());
  const auto ovito = chill::bothChillPlusCsr(cloud, offsets, cols, true);
  // Reuse the symmetry and q6 workspaces. For each rule the two masks
  // differ only on interfacial sites, which have no cubic or hexagonal tag.
  const auto tally = [&](auto label, int &cubic, int &hex, int &inter, int &clath,
                         int &interClath, int &water) {
    using Ice = molSys::atom_state_type;
    for (std::size_t i = 0; i < tags.size(); ++i) {
      const auto kind = label(i);
      tags[i] = {kind == Ice::cubic, kind == Ice::hexagonal};
      selected[i] = tags[i].cubic || tags[i].hex;
      extended[i] = selected[i] || kind == Ice::interfacial;
      cubic += tags[i].cubic;
      hex += tags[i].hex;
      inter += kind == Ice::interfacial;
      clath += kind == Ice::clathrate;
      interClath += kind == Ice::interClathrate;
    }
    water = rec.nop - (cubic + hex + inter + clath + interClath);
    return std::pair{largestComponent(offsets, cols, selected, tags),
                     largestComponent(offsets, cols, extended, tags)};
  };
  const auto [ovitoCore, ovitoExt] = tally(
      [&](std::size_t i) { return ovito[i]; }, rec.ovitoCubic, rec.ovitoHex,
      rec.ovitoInter, rec.ovitoClath, rec.ovitoInterClath, rec.ovitoWater);
  storeComponent(rec.nOvitoCore, rec.cOvitoCore, rec.hOvitoCore, ovitoCore);
  storeComponent(rec.nOvitoExt, rec.cOvitoExt, rec.hOvitoExt, ovitoExt);

  const auto [chillCore, chillExt] = tally(
      [&](std::size_t i) { return cloud.pts[i].iceType; }, rec.chillCubic, rec.chillHex,
      rec.chillInter, rec.chillClath, rec.chillInterClath, rec.chillWater);
  storeComponent(rec.nChillCore, rec.cChillCore, rec.hChillCore, chillCore);
  storeComponent(rec.nChillExt, rec.cChillExt, rec.hChillExt, chillExt);
  return rec;
}

} // namespace nucleation
