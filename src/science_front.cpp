//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//-----------------------------------------------------------------------------------

#include <science_front.hpp>
#include <centred.hpp>
#include <percentile.hpp>
#include <rgsafemath.hpp>

#include <bop.hpp>
#include <cell_axis.hpp>
#include <cluster_rows.hpp>
#include <interface_order.hpp>
#include <local_symmetry.hpp>
#include <neighbours.hpp>
#include <nucleation_pathway.hpp>
#include <order_rows.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace science {
namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

int chillCode(molSys::atom_state_type type) { return static_cast<int>(type); }

bool isCubic(int code) { return code == chillCode(molSys::atom_state_type::cubic); }

bool isHex(int code) { return code == chillCode(molSys::atom_state_type::hexagonal); }

bool isInter(int code) { return code == chillCode(molSys::atom_state_type::interfacial); }

bool isCrystal(int code) { return isCubic(code) || isHex(code); }

bool isExtended(int code) { return isCrystal(code) || isInter(code); }

double crossing(double s0, double p0, double s1, double p1, double level) {
  const double t = (level - p0) / (p1 - p0);
  return s0 + t * (s1 - s0);
}

struct Molecule {
  int chill = 2;
  int shell = -1;
  double q6 = 0;
  double q6bar = 0;
};

struct Prepared {
  std::vector<Molecule> mol;
  std::vector<int> offsets;
  std::vector<int> cols;
};

// The labels of one frame with the list they come from. A frame whose list
// cannot be built is an error: without neighbours every molecule is a liquid.
Prepared prepare(Cloud &cloud, bool keepBonds, std::vector<molSys::atom_state_type> *ovito = nullptr) {
  Prepared out;
  out.mol.resize(static_cast<std::size_t>(std::max(cloud.nop, 0)));
  if (cloud.nop <= 0) {
    return out;
  }
  if (!nneigh::orthoFullCsr(cloud, nullptr, kCutoffA, out.offsets, out.cols, false)) {
    throw std::runtime_error("cutoff neighbour list failed");
  }
  std::vector<int> shell;
  symm::classifyIceCloud(cloud, shell);
  const auto q6 = chill::q6FromFullCsr(cloud, kCutoffA, 1, out.offsets, out.cols);
  if (ovito) {
    *ovito = chill::bothChillPlusCsr(cloud, out.offsets, out.cols, keepBonds);
  } else {
    chill::chillPlusFromCsr(cloud, out.offsets, out.cols, keepBonds);
  }
  for (int i = 0; i < cloud.nop; ++i) {
    Molecule &m = out.mol[static_cast<std::size_t>(i)];
    m.chill = chillCode(cloud.pts[static_cast<std::size_t>(i)].iceType);
    if (i < static_cast<int>(shell.size())) {
      m.shell = shell[static_cast<std::size_t>(i)];
    }
    if (i < static_cast<int>(q6.ql.size()) && std::isfinite(q6.ql[static_cast<std::size_t>(i)])) {
      m.q6 = q6.ql[static_cast<std::size_t>(i)];
    }
    if (i < static_cast<int>(q6.qlBar.size()) &&
        std::isfinite(q6.qlBar[static_cast<std::size_t>(i)])) {
      m.q6bar = q6.qlBar[static_cast<std::size_t>(i)];
    }
  }
  return out;
}

ClusterPart largestPart(const Prepared &prep, const std::vector<char> &mask) {
  const auto members = clump::largestComponent(prep.offsets, prep.cols, mask);
  ClusterPart out;
  out.size = static_cast<int>(members.size());
  for (const int i : members) {
    const Molecule &m = prep.mol[static_cast<std::size_t>(i)];
    out.cubic += isCubic(m.chill) ? 1 : 0;
    out.hexagonal += isHex(m.chill) ? 1 : 0;
    out.interfacial += isInter(m.chill) ? 1 : 0;
    if (m.shell == 1) {
      ++out.shellCubic;
    } else if (m.shell == 0) {
      ++out.shellHex;
    } else if (m.shell == 2) {
      ++out.shellStack;
    } else {
      ++out.shellOther;
    }
  }
  return out;
}

std::vector<char> maskOf(const std::vector<Molecule> &mol, auto keep) {
  std::vector<char> mask(mol.size(), 0);
  for (std::size_t i = 0; i < mol.size(); ++i) {
    mask[i] = keep(mol[i]) ? 1 : 0;
  }
  return mask;
}

void addShell(LayerRow &row, int shell) {
  if (shell == 1) {
    ++row.shellCubic;
  } else if (shell == 0) {
    ++row.shellHex;
  } else if (shell == 2) {
    ++row.shellStack;
  } else {
    ++row.shellOther;
  }
}

} // namespace

Layers fitSolidFraction(const std::vector<double> &phi, const std::vector<double> &mid,
                        double span) {
  Layers fit;
  const int n = static_cast<int>(std::min(phi.size(), mid.size()));
  if (n == 0 || !(span > 0.0)) {
    return fit;
  }
  int imax = 0;
  for (int i = 1; i < n; ++i) {
    if (phi[static_cast<std::size_t>(i)] > phi[static_cast<std::size_t>(imax)]) {
      imax = i;
    }
  }
  if (phi[static_cast<std::size_t>(imax)] < 0.5) {
    return fit;
  }
  double left50 = 0;
  double right50 = 0;
  bool haveL = false;
  bool haveR = false;
  for (int dir = -1; dir <= 1; dir += 2) {
    double prevP = phi[static_cast<std::size_t>(imax)];
    bool have90 = false;
    bool have50 = false;
    bool have10 = false;
    double s90 = 0;
    double s50 = 0;
    double s10 = 0;
    double prevS = 0;
    for (int step = 1; step < n; ++step) {
      const int b = (imax + dir * step + n * 8) % n;
      const double s = step * (span / static_cast<double>(n));
      const double p = phi[static_cast<std::size_t>(b)];
      if (!have90 && prevP >= 0.9 && p < 0.9 && p != prevP) {
        s90 = crossing(prevS, prevP, s, p, 0.9);
        have90 = true;
      }
      if (!have50 && prevP >= 0.5 && p < 0.5 && p != prevP) {
        s50 = crossing(prevS, prevP, s, p, 0.5);
        have50 = true;
      }
      if (!have10 && prevP >= 0.1 && p < 0.1 && p != prevP) {
        s10 = crossing(prevS, prevP, s, p, 0.1);
        have10 = true;
      }
      prevS = s;
      prevP = p;
      if (have50 && have10) {
        break;
      }
    }
    if (!have50) {
      continue;
    }
    Front front;
    double z = mid[static_cast<std::size_t>(imax)] + static_cast<double>(dir) * s50;
    z = rgsafemath::fmod_inline(z, span);
    if (z < 0.0) {
      z += span;
    }
    front.position = z;
    front.defined = true;
    if (have90 && have10) {
      front.width = std::abs(s10 - s90);
    }
    fit.fronts.push_back(front);
    if (dir < 0) {
      left50 = s50;
      haveL = true;
    } else {
      right50 = s50;
      haveR = true;
    }
  }
  if (haveL && haveR) {
    fit.thickness = left50 + right50;
    fit.defined = true;
  }
  return fit;
}

Layers layersOf(const Cloud &cloud, int axis, double binWidth) {
  Layers out;
  out.n = cloud.nop;
  if (cloud.nop <= 0) {
    return out;
  }
  if (axis < 0 || axis > 2) {
    axis = seams::widestAxis(cloud);
  }
  out.axis = axis;
  const seams::CellAxis across = seams::cellAxis(cloud, axis);
  const double span = across.length;
  out.length = span;
  if (!(span > 0.0)) {
    return out;
  }
  Cloud work = cloud;
  const Prepared prep = prepare(work, false);
  const double dr = binWidth > 0.0 ? binWidth : 1.0;
  const int nb = std::max(8, static_cast<int>(rgsafemath::round_inline(span / dr)));
  const double width = span / static_cast<double>(nb);
  out.rows.assign(static_cast<std::size_t>(nb), LayerRow{});
  std::vector<rgsafemath::Sum2> q6Sum(static_cast<std::size_t>(nb));
  std::vector<rgsafemath::Sum2> barSum(static_cast<std::size_t>(nb));
  for (int b = 0; b < nb; ++b) {
    out.rows[static_cast<std::size_t>(b)].mid = (static_cast<double>(b) + 0.5) * width;
  }
  for (int i = 0; i < cloud.nop; ++i) {
    double q = across.along(cloud.pts[static_cast<std::size_t>(i)]) - across.origin;
    q = rgsafemath::fmod_inline(q, span);
    if (q < 0.0) {
      q += span;
    }
    int bin = static_cast<int>(q / width);
    if (bin >= nb) {
      bin = nb - 1;
    }
    if (bin < 0) {
      bin = 0;
    }
    LayerRow &row = out.rows[static_cast<std::size_t>(bin)];
    const Molecule &m = prep.mol[static_cast<std::size_t>(i)];
    ++row.n;
    if (isCubic(m.chill)) {
      ++row.cubic;
    } else if (isHex(m.chill)) {
      ++row.hexagonal;
    } else if (isInter(m.chill)) {
      ++row.interfacial;
    } else {
      ++row.liquid;
    }
    addShell(row, m.shell);
    q6Sum[static_cast<std::size_t>(bin)].add(m.q6);
    barSum[static_cast<std::size_t>(bin)].add(m.q6bar);
  }
  std::vector<double> phi(static_cast<std::size_t>(nb), 0.0);
  std::vector<double> mid(static_cast<std::size_t>(nb), 0.0);
  for (int b = 0; b < nb; ++b) {
    LayerRow &row = out.rows[static_cast<std::size_t>(b)];
    if (row.n > 0) {
      const auto count = static_cast<std::size_t>(row.n);
      row.q6 = seams::rows::mean(q6Sum[static_cast<std::size_t>(b)], count);
      row.q6bar = seams::rows::mean(barSum[static_cast<std::size_t>(b)], count);
    }
    const int solid = row.cubic + row.hexagonal + row.interfacial;
    phi[static_cast<std::size_t>(b)] =
        row.n > 0 ? static_cast<double>(solid) / static_cast<double>(row.n) : 0.0;
    mid[static_cast<std::size_t>(b)] = row.mid;
  }
  // A one-angstrom bin between ice planes can be empty. That gap is not
  // liquid. Fill it from the occupied bins on either side so the front
  // is the crystal-liquid crossing.
  for (int b = 0; b < nb; ++b) {
    if (out.rows[static_cast<std::size_t>(b)].n > 0) {
      continue;
    }
    int left = -1;
    int right = -1;
    for (int step = 1; step < nb; ++step) {
      const int j = b - step;
      if (left < 0 && j >= 0 && out.rows[static_cast<std::size_t>(j)].n > 0) {
        left = j;
      }
      const int k = b + step;
      if (right < 0 && k < nb && out.rows[static_cast<std::size_t>(k)].n > 0) {
        right = k;
      }
      if (left >= 0 && right >= 0) {
        break;
      }
    }
    if (left >= 0 && right >= 0) {
      phi[static_cast<std::size_t>(b)] =
          0.5 * (phi[static_cast<std::size_t>(left)] + phi[static_cast<std::size_t>(right)]);
    } else if (left >= 0) {
      phi[static_cast<std::size_t>(b)] = phi[static_cast<std::size_t>(left)];
    } else if (right >= 0) {
      phi[static_cast<std::size_t>(b)] = phi[static_cast<std::size_t>(right)];
    }
  }
  const Layers fitted = fitSolidFraction(phi, mid, span);
  out.fronts = fitted.fronts;
  out.thickness = fitted.thickness;
  out.defined = fitted.defined;
  return out;
}

SlopeInterval bootstrapSlope(const std::vector<double> &x, const std::vector<double> &y,
                             int nDraw, std::uint64_t seed) {
  SlopeInterval out;
  const int n = static_cast<int>(std::min(x.size(), y.size()));
  out.n = n;
  if (n < 2 || nDraw <= 0) {
    return out;
  }
  const auto count = static_cast<std::size_t>(n);
  const seams::rows::ScaledSeries time(x.data(), count);
  const seams::rows::ScaledSeries value(y.data(), count);
  const int exponent = value.exponent() - time.exponent();
  const double *a = time.data();
  const double *b = value.data();
  rgsafemath_pebay_cov_t point{};
  if (rgsafemath_pebay_cov_stats(a, b, count, &point) != 0 ||
      !(point.m2_x > 0.0)) {
    return out;
  }
  out.slope = rgsafemath::ldexp_inline(point.c_xy / point.m2_x, exponent);
  std::uint64_t state = seed == 0 ? 1 : seed;
  std::vector<double> draws;
  draws.reserve(static_cast<std::size_t>(nDraw));
  seams::rows::FitRows rows(count);
  for (int draw = 0; draw < nDraw; ++draw) {
    rows.centre(count, [&](std::size_t) {
      const auto pick = static_cast<std::size_t>(seams::rows::xorshift<7, 9, 8>(state) % count);
      return std::pair{a[pick], b[pick]};
    });
    const double den = rows.xx();
    if (den > 0.0) {
      draws.push_back(rows.xy() / den);
    }
  }
  if (draws.empty()) {
    out.lo = out.slope;
    out.hi = out.slope;
    return out;
  }
  out.lo = rgsafemath::ldexp_inline(seams::rows::quantile7(draws, 0.025), exponent);
  out.hi = rgsafemath::ldexp_inline(seams::rows::quantile7(draws, 0.975), exponent);
  return out;
}

CriticalSize criticalSize(const std::vector<double> &series, int nDraw, std::uint64_t seed) {
  CriticalSize out;
  if (series.empty()) {
    return out;
  }
  // One spontaneous dump does not measure a committor. The estimate is
  // the mean size in the contiguous band around the smallest largest
  // cluster. The band stops where the size exceeds that minimum by
  // the larger of 5 molecules and 15 percent. A minimum in the first
  // two frames, followed by a larger cluster, is an upper bound: the
  // dump starts after the nucleus is already at least this large.
  int imin = 0;
  for (int i = 1; i < static_cast<int>(series.size()); ++i) {
    if (series[static_cast<std::size_t>(i)] < series[static_cast<std::size_t>(imin)]) {
      imin = i;
    }
  }
  const double floor = series[static_cast<std::size_t>(imin)];
  const double cap = floor + std::max(5.0, 0.15 * std::abs(floor));
  int lo = imin;
  while (lo > 0 && series[static_cast<std::size_t>(lo - 1)] <= cap) {
    --lo;
  }
  int hi = imin;
  while (hi + 1 < static_cast<int>(series.size()) &&
         series[static_cast<std::size_t>(hi + 1)] <= cap) {
    ++hi;
  }
  const auto n = static_cast<std::size_t>(hi - lo + 1);
  out.defined = true;
  out.onset = imin;
  out.window = static_cast<int>(n);
  if (n == 1) {
    out.nStar = out.lo = out.hi = floor;
  } else {
    std::vector<double> window(series.begin() + lo, series.begin() + hi + 1);
    const auto band = iface::bootstrapMean(window, nDraw, seed);
    out.lo = band.lo;
    out.hi = band.hi;

    // The sample mean can lie between adjacent sizes. Centre differences
    // from the first sample so the spread retains that fraction.
    const seams::rows::ScaledSeries scaled(window.data(), n);
    const double *values = scaled.data();
    out.nStar = scaled.restore(rgsafemath::mean2(values, n));
    const double first = values[0];
    for (std::size_t i = 0; i < n; ++i) {
      window[i] = values[i] - first;
    }
    const double shift = rgsafemath::mean2(window.data(), n);
    for (double &d : window) {
      d -= shift;
    }
    const double ss = rgsafemath::dot2(window.data(), window.data(), n);
    out.sigma = scaled.restore(rgsafemath::sqrt_inline(ss / static_cast<double>(n - 1)));
  }
  out.upperBound = imin <= 1 && std::any_of(series.begin(), series.end(), [&](double size) {
    return size > out.nStar + out.sigma;
  });
  return out;
}

NucleusFrame nucleusOf(Cloud &cloud, int frame, double q6Cut) {
  NucleusFrame rec;
  rec.frame = frame;
  rec.nop = cloud.nop;
  const Prepared prep = prepare(cloud, true);
  if (cloud.nop <= 0) {
    return rec;
  }
  rgsafemath::Sum2 sum;
  for (const Molecule &m : prep.mol) {
    if (isCubic(m.chill)) {
      ++rec.chillCubic;
    } else if (isHex(m.chill)) {
      ++rec.chillHex;
    } else if (isInter(m.chill)) {
      ++rec.chillInter;
    } else {
      ++rec.chillLiquid;
    }
    if (m.shell == 1) {
      ++rec.shellCubic;
    } else if (m.shell == 0) {
      ++rec.shellHex;
    } else if (m.shell == 2) {
      ++rec.shellStack;
      if (isCubic(m.chill)) {
        ++rec.stackAsCubic;
      } else if (isHex(m.chill)) {
        ++rec.stackAsHex;
      } else if (isInter(m.chill)) {
        ++rec.stackAsInter;
      } else {
        ++rec.stackAsLiquid;
      }
    } else {
      ++rec.shellOther;
    }
    if (m.q6bar > q6Cut) {
      ++rec.q6Ice;
    }
    sum.add(m.q6bar);
    if ((m.shell == 0 || m.shell == 1) && isCrystal(m.chill)) {
      ++rec.polytypeBoth;
      const bool agree = (m.shell == 0 && isHex(m.chill)) || (m.shell == 1 && isCubic(m.chill));
      rec.polytypeAgree += agree ? 1 : 0;
    }
  }
  rec.q6barMean = seams::rows::mean(sum, prep.mol.size());
  rec.core =
      largestPart(prep, maskOf(prep.mol, [](const Molecule &m) { return isCrystal(m.chill); }));
  rec.extended =
      largestPart(prep, maskOf(prep.mol, [](const Molecule &m) { return isExtended(m.chill); }));
  rec.shell = largestPart(prep, maskOf(prep.mol, [](const Molecule &m) {
                            return m.shell == 0 || m.shell == 1 || m.shell == 2;
                          }));
  rec.q6 = largestPart(prep, maskOf(prep.mol, [q6Cut](const Molecule &m) {
                         return m.q6bar > q6Cut;
                       }));
  return rec;
}

std::vector<AtomRow> labelAtoms(Cloud cloud, double) {
  std::vector<AtomRow> rows;
  if (cloud.nop <= 0) {
    return rows;
  }
  std::vector<molSys::atom_state_type> ovito;
  const Prepared published = prepare(cloud, false, &ovito);

  const auto extendedMask =
      maskOf(published.mol, [](const Molecule &m) { return isExtended(m.chill); });
  const auto extended = clump::largestComponent(published.offsets, published.cols, extendedMask);
  rows.resize(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    AtomRow &row = rows[static_cast<std::size_t>(i)];
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    const Molecule &m = published.mol[static_cast<std::size_t>(i)];
    row.id = p.atomID;
    row.x = p.x;
    row.y = p.y;
    row.z = p.z;
    row.chill = m.chill;
    row.chillOvito = chillCode(ovito[static_cast<std::size_t>(i)]);
    row.shell = m.shell;
    row.q6 = m.q6;
    row.q6bar = m.q6bar;
  }
  for (const int i : extended) {
    rows[static_cast<std::size_t>(i)].inExtended = 1;
  }
  return rows;
}

} // namespace science
