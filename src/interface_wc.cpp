//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//-----------------------------------------------------------------------------------

#include <interface_order.hpp>

#include <bop.hpp>
#include <cell_axis.hpp>
#include <citations_registry.hpp>
#include <generic.hpp>
#include <image_row.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <rgsafemath.hpp>
#include <vec3.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <sstream>
#include <vector>

namespace iface {
namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// Type 7 interpolates two adjacent order statistics. Partition at the
// inner one so that the search for its neighbour scans the shorter tail.
template <class T, class Value = std::identity>
double quantile7(std::vector<T> &values, double q, Value value = {}) {
  const double pos = q * static_cast<double>(values.size() - 1);
  const auto lo = static_cast<std::ptrdiff_t>(pos);
  const double frac = pos - static_cast<double>(lo);
  auto pivot = values.begin() + lo;
  if (frac == 0.0) {
    std::nth_element(values.begin(), pivot, values.end());
    return value(*pivot);
  }
  // Round the upper contribution first. Otherwise contraction can
  // choose opposite products for ranked totals and sorted means.
  const auto interpolate = [frac](double lower, double upper) {
    const volatile double upperPart = frac * upper;
    return (1.0 - frac) * lower + upperPart;
  };
  if (q < 0.5) {
    ++pivot;
    std::nth_element(values.begin(), pivot, values.end());
    return interpolate(value(*std::max_element(values.begin(), pivot)), value(*pivot));
  }
  std::nth_element(values.begin(), pivot, values.end());
  return interpolate(value(*pivot), value(*std::min_element(pivot + 1, values.end())));
}

std::uint64_t xorshift(std::uint64_t &state) {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

// A shared power of two turns each observation into an exact integer if
// its low bits fit. Reserve enough headroom for n copies of the largest
// magnitude. A wider range needs the full reproducible sum on every draw.
bool rankDraws(const std::vector<double> &samples, int nDraw, std::uint64_t state,
               BootstrapInterval &out) {
  double largest = 0.0;
  for (double x : samples) {
    if (!std::isfinite(x) || (x == 0.0 && std::signbit(x))) {
      return false;
    }
    largest = std::max(largest, std::abs(x));
  }
  const int exponent = rgsafemath::frexp_exponent_inline(largest);
  const std::size_t n = samples.size();
  constexpr int digits = std::numeric_limits<std::int64_t>::digits;
  // A tiny negative mean can round to -0 and tie with +0. Keep
  // the ordering of the rounded draws when a unit can underflow.
  if (exponent - digits < std::numeric_limits<double>::min_exponent) {
    return false;
  }
  const int scale = digits - static_cast<int>(std::bit_width(n - 1)) - exponent;
  std::vector<std::int64_t> weights;
  weights.reserve(n);
  for (double x : samples) {
    const double scaled = rgsafemath::ldexp_inline(x, scale);
    if (rgsafemath::trunc_inline(scaled) != scaled ||
        rgsafemath::ldexp_inline(scaled, -scale) != x) {
      return false;
    }
    weights.push_back(static_cast<std::int64_t>(scaled));
  }

  std::vector<std::int64_t> totals;
  totals.reserve(static_cast<std::size_t>(nDraw));
  for (int draw = 0; draw < nDraw; ++draw) {
    std::int64_t total = 0;
    for (std::size_t i = 0; i < n; ++i) {
      total += weights[xorshift(state) % n];
    }
    totals.push_back(total);
  }

  // Rounding a sum and dividing by n both preserve rank. Only the
  // adjacent totals entering each percentile need rounding. Each signed
  // part has at most 32 significant bits and the two have the same sign.
  const auto mean = [scale, n](std::int64_t total) {
    constexpr std::int64_t base = std::int64_t{1} << 32;
    const double parts[] = {rgsafemath::ldexp_inline(static_cast<double>(total / base), 32 - scale),
                            rgsafemath::ldexp_inline(static_cast<double>(total % base), -scale)};
    return seams::product::reproSum(parts, 2) / static_cast<double>(n);
  };
  out.lo = quantile7(totals, 0.025, mean);
  out.hi = quantile7(totals, 0.975, mean);
  return true;
}

double tenNinety(const std::vector<double> &coord, const std::vector<double> &value) {
  if (coord.size() < 4 || coord.size() != value.size()) {
    return 0.0;
  }
  int imax = 0;
  for (int i = 1; i < static_cast<int>(value.size()); ++i) {
    if (value[static_cast<std::size_t>(i)] > value[static_cast<std::size_t>(imax)]) {
      imax = i;
    }
  }
  const double hi = value[static_cast<std::size_t>(imax)];
  const auto first = value.size() * 3 / 4;
  const int count = static_cast<int>(value.size() - first);
  const double lo =
      seams::product::reduce(value.data() + first, count, seams::product::reduction()) / count;
  if (!(hi > lo)) {
    return 0.0;
  }
  const double v90 = lo + 0.9 * (hi - lo);
  const double v10 = lo + 0.1 * (hi - lo);
  bool have90 = false;
  bool have10 = false;
  double s90 = 0.0;
  double s10 = 0.0;
  double prevS = coord[static_cast<std::size_t>(imax)];
  double prevV = hi;
  for (int i = imax + 1; i < static_cast<int>(value.size()); ++i) {
    const double s = coord[static_cast<std::size_t>(i)];
    const double v = value[static_cast<std::size_t>(i)];
    if (!have90 && prevV >= v90 && v < v90 && v != prevV) {
      const double t = (v90 - prevV) / (v - prevV);
      s90 = prevS + t * (s - prevS);
      have90 = true;
    }
    if (!have10 && prevV >= v10 && v < v10 && v != prevV) {
      const double t = (v10 - prevV) / (v - prevV);
      s10 = prevS + t * (s - prevS);
      have10 = true;
    }
    prevS = s;
    prevV = v;
  }
  if (have90 && have10) {
    return std::abs(s10 - s90);
  }
  return 0.0;
}

bool solidLabel(int label) {
  return label == static_cast<int>(molSys::atom_state_type::cubic) ||
         label == static_cast<int>(molSys::atom_state_type::hexagonal) ||
         label == static_cast<int>(molSys::atom_state_type::interfacial);
}

} // namespace

double gaussianStepWidth(double xi) { return 2.0 * 1.2815515655446004 * xi; }

BootstrapInterval bootstrapMean(const std::vector<double> &samples, int nDraw, std::uint64_t seed) {
  BootstrapInterval out;
  if (samples.empty() || nDraw <= 0) {
    return out;
  }
  const auto sum = seams::product::reduction();
  const int n = static_cast<int>(samples.size());
  out.mean = seams::product::reduce(samples.data(), n, sum) / n;
  std::uint64_t state = seed == 0 ? 1 : seed;
  if (sum == seams::product::Reduction::Repro &&
      n > 1 && rankDraws(samples, nDraw, state, out)) {
    out.excludesZero = out.lo > 0.0 || out.hi < 0.0;
    return out;
  }
  std::vector<double> means;
  means.reserve(static_cast<std::size_t>(nDraw));
  std::vector<double> resample(sum == seams::product::Reduction::Left ? 0 : samples.size());
  const auto pick = [&] { return samples[xorshift(state) % samples.size()]; };
  for (int draw = 0; draw < nDraw; ++draw) {
    double acc = 0.0;
    if (sum == seams::product::Reduction::Left) {
      for (int i = 0; i < n; ++i) {
        acc += pick();
      }
    } else {
      std::generate(resample.begin(), resample.end(), pick);
      acc = seams::product::reduce(resample.data(), n, sum);
    }
    means.push_back(acc / n);
  }
  out.lo = quantile7(means, 0.025);
  out.hi = quantile7(means, 0.975);
  out.excludesZero = out.lo > 0.0 || out.hi < 0.0;
  return out;
}

BootstrapInterval pairedDifference(const std::vector<double> &a, const std::vector<double> &b,
                                   int nDraw, std::uint64_t seed) {
  const int n = static_cast<int>(std::min(a.size(), b.size()));
  std::vector<double> diff(static_cast<std::size_t>(std::max(n, 0)));
  for (int i = 0; i < n; ++i) {
    diff[static_cast<std::size_t>(i)] = a[static_cast<std::size_t>(i)] - b[static_cast<std::size_t>(i)];
  }
  return bootstrapMean(diff, nDraw, seed);
}

WillardChandler willardChandler(Cloud cloud, double xi) {
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  WillardChandler surface;
  surface.xi = xi;
  if (cloud.nop < 16 || cloud.box.size() < 3 || !(xi > 0.0)) {
    return surface;
  }
  const auto rows = nneigh::neighListO(3.5, cloud, 1);
  Cloud published = cloud;
  chill::getCorrelPlus(published, rows, false, 4, true);
  chill::getIceTypePlusNoPrint(published, rows, false, true);
  Cloud ovito = cloud;
  chill::getCorrelPlus(ovito, rows, false, 0, false);
  chill::getIceTypePlusNoPrint(ovito, rows, false, false);

  int anchor = -1;
  for (int i = 0; i < cloud.nop; ++i) {
    const int label = static_cast<int>(published.pts[static_cast<std::size_t>(i)].iceType);
    if (label == static_cast<int>(molSys::atom_state_type::cubic) ||
        label == static_cast<int>(molSys::atom_state_type::hexagonal)) {
      anchor = i;
      break;
    }
  }
  if (anchor < 0) {
    return surface;
  }
  const auto box = gen::makeFracBox(cloud);
  const auto sum = seams::product::reduction();
  const auto meanOf = [sum](const std::vector<double> &values) {
    const int n = static_cast<int>(values.size());
    return n > 0 ? seams::product::reduce(values.data(), n, sum) / n : 0.0;
  };
  std::array<std::vector<double>, 3> offsets;
  for (int i = anchor; i < cloud.nop; ++i) {
    const int label = static_cast<int>(published.pts[static_cast<std::size_t>(i)].iceType);
    if (label != static_cast<int>(molSys::atom_state_type::cubic) &&
        label != static_cast<int>(molSys::atom_state_type::hexagonal)) {
      continue;
    }
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    const auto delta = gen::relDistFromPoint(box, cloud, anchor, p.x, p.y, p.z);
    for (std::size_t k = 0; k < offsets.size(); ++k) {
      offsets[k].push_back(delta[k]);
    }
  }
  if (offsets[0].size() < 8) {
    return surface;
  }
  const auto &origin = cloud.pts[static_cast<std::size_t>(anchor)];
  const double cx = origin.x - meanOf(offsets[0]);
  const double cy = origin.y - meanOf(offsets[1]);
  const double cz = origin.z - meanOf(offsets[2]);
  const double rMax = 0.5 * seams::shortestRepeat(cloud);
  const double cut2 = (3.0 * xi) * (3.0 * xi);
  const int nTheta = 12;
  const int nPhi = 24;
  const double pi = 3.14159265358979323846;
  const double dr = 0.5;
  const int nR = std::max(4, static_cast<int>(rMax / dr));

  const double s2 = xi * xi;
  const double spread = 2.0 * pi * s2;
  const double norm = 1.0 / (spread * rgsafemath::sqrt_inline(spread));
  std::vector<double> weights;
  weights.reserve(static_cast<std::size_t>(cloud.nop));
  double span = std::max({std::abs(cx), std::abs(cy), std::abs(cz)}) + dr * nR;
  span = std::max({span, box.lx, box.ly, box.lz, std::abs(box.xy), std::abs(box.xz),
                   std::abs(box.yz)});
  for (const auto &p : cloud.pts) {
    span = std::max({span, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
  }
  const gen::ImageRow images(cloud);
  const std::vector<double> points = gen::ImageRow::pack(cloud);
  std::vector<double> candidates;
  std::vector<double> row;
  // A box that is not a cell has no batch distance.
  const auto measure = [&](const std::array<double, 3> &at, const std::vector<double> &xyz,
                           double reach) {
    row.resize(xyz.size() / 3);
    if (!images.squared(at.data(), xyz.data(), row.size(), row.data(), reach)) {
      for (std::size_t k = 0; k < row.size(); ++k) {
        row[k] = seams::vec3::squared(gen::triclinicMinImage(cloud, xyz[3 * k], xyz[3 * k + 1],
                                                             xyz[3 * k + 2], at[0], at[1], at[2]));
      }
    }
  };
  // The density is taken at places dr apart, in segments of this many.
  constexpr int segment = 12;
  const double slack = 1024.0 * std::numeric_limits<double>::epsilon() * span;
  // Every probe in a segment lies within half its length of the midpoint.
  // Expand the screening sphere by that distance and a rounding allowance.
  // The exact three-sigma cut is applied per probe, in the input atom order.
  auto selectSegment = [&](const std::array<double, 3> &at, double halfLength) {
    candidates.clear();
    const double reach = 3.0 * xi + halfLength + slack;
    measure(at, points, reach * reach);
    for (std::size_t k = 0; k < row.size(); ++k) {
      if (row[k] <= reach * reach) {
        candidates.insert(candidates.end(), {points[3 * k], points[3 * k + 1], points[3 * k + 2]});
      }
    }
  };
  std::vector<double> exponents;
  auto densityAt = [&](const std::array<double, 3> &at) {
    measure(at, candidates, cut2);
    exponents.clear();
    for (const double d2 : row) {
      if (d2 < cut2) {
        exponents.push_back(-0.5 * d2 / s2);
      }
    }
    weights.resize(exponents.size());
    rgsafemath::exp_certified_slice(exponents.data(), weights.data(), weights.size());
    for (double &w : weights) {
      w *= norm;
    }
    return seams::product::reduce(weights.data(), static_cast<int>(weights.size()), sum);
  };

  std::vector<double> inner, outer;
  const int nRay = nTheta * nPhi;
  std::vector<double> radius(static_cast<std::size_t>(nRay), -1.0);
  std::vector<std::array<double, 3>> direction(radius.size());
  std::vector<std::vector<double>> along(static_cast<std::size_t>(nRay),
                                         std::vector<double>(static_cast<std::size_t>(nR), 0.0));
  int ray = 0;
  for (int it = 0; it < nTheta; ++it) {
    const auto [st, ct] = rgsafemath::sincospi_certified((static_cast<double>(it) + 0.5) / nTheta);
    for (int ip = 0; ip < nPhi; ++ip, ++ray) {
      const auto [sp, cp] =
          rgsafemath::sincospi_certified((static_cast<double>(ip) + 0.5) * 2.0 / nPhi);
      const std::array<double, 3> u = {st * cp, st * sp, ct};
      direction[static_cast<std::size_t>(ray)] = u;
      const auto pointAt = [&](double r) {
        std::array<double, 3> at = {cx, cy, cz};
        rgsafemath::geometry::move_along3(at.data(), r, u.data(), at.data());
        return at;
      };
      for (int ir = 1; ir < nR; ++ir) {
        if ((ir - 1) % segment == 0) {
          const double half = 0.5 * dr * std::min(segment - 1, nR - 1 - ir);
          const double mid = ir * dr + half;
          selectSegment(pointAt(mid), half);
        }
        const double r = ir * dr;
        const double rho = densityAt(pointAt(r));
        along[static_cast<std::size_t>(ray)][static_cast<std::size_t>(ir)] = rho;
        if (r < 4.0) {
          inner.push_back(rho);
        }
        if (r > 0.4 * rMax) {
          outer.push_back(rho);
        }
      }
    }
  }
  if (inner.empty() || outer.empty()) {
    return surface;
  }
  const double rhoIn = meanOf(inner);
  const double rhoOut = meanOf(outer);
  const double threshold = 0.5 * (rhoIn + rhoOut);
  if (!(rhoIn > rhoOut)) {
    return surface;
  }
  ray = 0;
  std::vector<double> kept;
  for (int it = 0; it < nTheta; ++it) {
    for (int ip = 0; ip < nPhi; ++ip, ++ray) {
      double prev = along[static_cast<std::size_t>(ray)][1];
      double prevR = dr;
      for (int ir = 2; ir < nR; ++ir) {
        const double r = ir * dr;
        const double rho = along[static_cast<std::size_t>(ray)][static_cast<std::size_t>(ir)];
        if (prev >= threshold && rho < threshold && rho != prev) {
          const double t = (threshold - prev) / (rho - prev);
          const double rc = prevR + t * (r - prevR);
          radius[static_cast<std::size_t>(ray)] = rc;
          kept.push_back(rc);
          break;
        }
        prev = rho;
        prevR = r;
      }
    }
  }
  if (kept.size() < 8) {
    return surface;
  }
  surface.meanRadius = meanOf(kept);
  surface.nRays = static_cast<int>(kept.size());
  for (double &r : kept) {
    r -= surface.meanRadius;
  }
  const double variance = seams::product::realDotValue(
      kept.data(), kept.data(), surface.nRays, seams::product::mode()) / surface.nRays;
  surface.surfaceRms = rgsafemath::sqrt_inline(variance);

  const int nBin = 48;
  const double d0 = -8.0;
  const double bw = 0.5;
  std::vector<int> count(static_cast<std::size_t>(nBin), 0);
  std::vector<int> solidP(count.size(), 0);
  std::vector<int> solidO(count.size(), 0);
  for (int i = 0; i < cloud.nop; ++i) {
    const auto drv = gen::relDistFromPoint(box, cloud, i, cx, cy, cz);
    const double r = seams::vec3::norm(drv);
    if (!(r > 1.0e-8)) {
      continue;
    }
    int best = 0;
    double bestDot = -2.0 * r;
    for (int k = 0; k < nTheta * nPhi; ++k) {
      if (radius[static_cast<std::size_t>(k)] < 0.0) {
        continue;
      }
      const double dot = seams::vec3::dot(drv, direction[static_cast<std::size_t>(k)]);
      if (dot > bestDot) {
        bestDot = dot;
        best = k;
      }
    }
    const double delta = r - radius[static_cast<std::size_t>(best)];
    int bin = static_cast<int>((delta - d0) / bw);
    if (bin < 0 || bin >= nBin) {
      continue;
    }
    ++count[static_cast<std::size_t>(bin)];
    const int lp = static_cast<int>(published.pts[static_cast<std::size_t>(i)].iceType);
    const int lo = static_cast<int>(ovito.pts[static_cast<std::size_t>(i)].iceType);
    solidP[static_cast<std::size_t>(bin)] += solidLabel(lp) ? 1 : 0;
    solidO[static_cast<std::size_t>(bin)] += solidLabel(lo) ? 1 : 0;
  }
  std::vector<double> coord(static_cast<std::size_t>(nBin));
  std::vector<double> fracP(static_cast<std::size_t>(nBin), 0.0);
  std::vector<double> fracO(static_cast<std::size_t>(nBin), 0.0);
  for (int b = 0; b < nBin; ++b) {
    coord[static_cast<std::size_t>(b)] = d0 + (static_cast<double>(b) + 0.5) * bw;
    if (count[static_cast<std::size_t>(b)] > 0) {
      fracP[static_cast<std::size_t>(b)] =
          static_cast<double>(solidP[static_cast<std::size_t>(b)]) / count[static_cast<std::size_t>(b)];
      fracO[static_cast<std::size_t>(b)] =
          static_cast<double>(solidO[static_cast<std::size_t>(b)]) / count[static_cast<std::size_t>(b)];
    }
  }
  std::vector<double> fieldX;
  std::vector<double> fieldY;
  for (double delta = -8.0; delta <= 12.0; delta += 0.5) {
    weights.clear();
    for (int k = 0; k < nRay; ++k) {
      if (radius[static_cast<std::size_t>(k)] < 0.0) {
        continue;
      }
      const double r = radius[static_cast<std::size_t>(k)] + delta;
      const double idx = r / dr;
      const int lo = static_cast<int>(idx);
      if (lo < 1 || lo + 1 >= nR) {
        continue;
      }
      const double frac = idx - static_cast<double>(lo);
      const auto &profile = along[static_cast<std::size_t>(k)];
      weights.push_back(profile[static_cast<std::size_t>(lo)] * (1.0 - frac) +
                        profile[static_cast<std::size_t>(lo + 1)] * frac);
    }
    fieldX.push_back(delta);
    fieldY.push_back(meanOf(weights));
  }
  surface.densityWidth = tenNinety(fieldX, fieldY);
  surface.solidWidthPub = tenNinety(coord, fracP);
  surface.solidWidthOvi = tenNinety(coord, fracO);
  surface.defined = surface.densityWidth > 0.0;
  return surface;
}

std::string formatWillardChandler(const WillardChandler &surface) {
  std::ostringstream os;
  os.setf(std::ios::fixed);
  os.precision(6);
  os << "# willard-chandler\n";
  os << "xi " << surface.xi << "\n";
  os << "defined " << (surface.defined ? 1 : 0) << "\n";
  os << "nrays " << surface.nRays << "\n";
  os << "mean_radius " << surface.meanRadius << "\n";
  os << "surface_rms " << surface.surfaceRms << "\n";
  os << "density_width " << surface.densityWidth << "\n";
  os << "solid_width_pub " << surface.solidWidthPub << "\n";
  os << "solid_width_ovi " << surface.solidWidthOvi << "\n";
  return os.str();
}

} // namespace iface
