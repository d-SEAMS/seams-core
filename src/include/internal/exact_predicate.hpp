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

#include <compiler_compat.hpp>
#include <euclidean_mic.hpp>
#include <mol_sys.hpp>
#include <rgsafemath.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

// Membership in the open cutoff sphere, decided exactly.
//
// Two points are neighbours when some lattice vector brings their stored
// coordinates closer than the cutoff: |r_i - r_j - H n| < rc for an integer n.
// Every list builder measures that distance in its own coordinates (folded
// into the box, shifted by an image, packed by cell), so a pair within
// rounding of the cutoff could land on either side of it depending on the
// builder, the box origin or the order of the two points.
//
// CutoffTest takes the builder's squared distance and trusts it outside a
// narrow band around the cutoff. Inside the band the pair is settled from the
// stored coordinates alone, so every builder gives the same answer.

namespace seams::exact {

inline constexpr double kUnitRoundoff = 0x1p-53;

inline void mul64(std::uint64_t a, std::uint64_t b, std::uint64_t &hi,
                  std::uint64_t &lo) noexcept {
  const std::uint64_t a0 = a & 0xffffffffULL;
  const std::uint64_t a1 = a >> 32;
  const std::uint64_t b0 = b & 0xffffffffULL;
  const std::uint64_t b1 = b >> 32;
  const std::uint64_t p00 = a0 * b0;
  const std::uint64_t p01 = a0 * b1;
  const std::uint64_t p10 = a1 * b0;
  const std::uint64_t p11 = a1 * b1;
  const std::uint64_t mid1 =
      (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
  lo = (p00 & 0xffffffffULL) | (mid1 << 32);
  hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid1 >> 32);
}

inline void unpackFiniteDouble(double x, bool &neg, std::uint64_t &mant,
                               int &exp) noexcept {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &x, sizeof(bits));
  neg = (bits >> 63) != 0ULL;
  const int rawExp = static_cast<int>((bits >> 52) & 0x7ffULL);
  const std::uint64_t frac = bits & ((std::uint64_t{1} << 52) - 1ULL);
  if (rawExp == 0) {
    mant = frac;
    exp = -1074;
  } else {
    mant = (std::uint64_t{1} << 52) | frac;
    exp = rawExp - 1075;
  }
}

// Sum of products of finite doubles, held without rounding as a
// two's-complement integer in units of 2^-2148. The largest product is below
// 2^2048, so 4352 bits leave room for 2^155 terms.
class ProductAccumulator {
public:
  void add(double x, double y) noexcept {
    if (x == 0.0 || y == 0.0) {
      return;
    }
    bool negX = false;
    bool negY = false;
    std::uint64_t mantX = 0;
    std::uint64_t mantY = 0;
    int expX = 0;
    int expY = 0;
    unpackFiniteDouble(x, negX, mantX, expX);
    unpackFiniteDouble(y, negY, mantY, expY);
    std::uint64_t hi = 0;
    std::uint64_t lo = 0;
    mul64(mantX, mantY, hi, lo);
    const int bit = expX + expY + 2148;
    const std::size_t first = static_cast<std::size_t>(bit >> 6);
    const unsigned int shift = static_cast<unsigned int>(bit & 63);
    std::uint64_t word[3] = {lo, hi, 0};
    if (shift != 0U) {
      word[0] = lo << shift;
      word[1] = (lo >> (64U - shift)) | (hi << shift);
      word[2] = hi >> (64U - shift);
    }
    const bool minus = negX != negY;
    std::uint64_t carry = 0;
    for (std::size_t k = first; k < kLimbs; ++k) {
      const std::size_t at = k - first;
      if (at >= 3 && carry == 0) {
        break;
      }
      const std::uint64_t w = at < 3 ? word[at] : 0;
      const std::uint64_t old = limb_[k];
      if (minus) {
        const std::uint64_t part = old - w;
        limb_[k] = part - carry;
        carry = static_cast<std::uint64_t>(old < w) + static_cast<std::uint64_t>(part < carry);
      } else {
        const std::uint64_t part = old + w;
        limb_[k] = part + carry;
        carry = static_cast<std::uint64_t>(part < old) +
                static_cast<std::uint64_t>(limb_[k] < part);
      }
    }
  }

  int sign() const noexcept {
    if ((limb_[kLimbs - 1] >> 63) != 0ULL) {
      return -1;
    }
    for (const std::uint64_t w : limb_) {
      if (w != 0ULL) {
        return 1;
      }
    }
    return 0;
  }

private:
  static constexpr std::size_t kLimbs = 68;
  std::uint64_t limb_[kLimbs] = {};
};

// Exact sign of sum_k a[k] * b[k] for finite doubles. rgsafemath returns the
// sum rounded once, and a rounded sum that is not zero has the right sign. A
// zero is a tie, or a sum too small for a double. When every factor is at
// least 2^-480 the products are multiples of 2^-1064, so only a tie gives
// zero. The integer accumulator takes the sums that leaves open.
SEAMS_NOINLINE SEAMS_COLD inline int exactDotSign(const double *a, const double *b,
                                                  std::size_t n) noexcept {
  const double v = rgsafemath_repro_dot(a, b, n);
  if (std::isfinite(v)) {
    if (v != 0.0) {
      return v < 0.0 ? -1 : 1;
    }
    bool tie = true;
    for (std::size_t k = 0; k < n && tie; ++k) {
      const double x = std::fabs(a[k]);
      const double y = std::fabs(b[k]);
      tie = x == 0.0 || y == 0.0 || (x >= 0x1p-480 && y >= 0x1p-480);
    }
    if (tie) {
      return 0;
    }
  }
  ProductAccumulator sum;
  for (std::size_t k = 0; k < n; ++k) {
    sum.add(a[k], b[k]);
  }
  return sum.sign();
}

// Exact sum of doubles as nonadjacent parts, smallest first (Shewchuk,
// Discrete Comput. Geom. 18, 305, 1997, grow-expansion without zeros). The
// largest part has the sign of the sum.
class Expansion {
public:
  Expansion() noexcept = default;
  Expansion(const Expansion &o) noexcept { *this = o; }
  Expansion &operator=(const Expansion &o) noexcept {
    n_ = o.n_;
    for (int k = 0; k < n_; ++k) {
      part_[k] = o.part_[k];
    }
    return *this;
  }

  void add(double b) noexcept {
    int m = 0;
    for (int k = 0; k < n_; ++k) {
      const auto [s, e] = rgsafemath::two_sum_inline(b, part_[k]);
      if (e != 0.0) {
        part_[m++] = e;
      }
      b = s;
    }
    if (m == kParts) {
      // No caller adds this many terms. NaN reads as "not settled".
      part_[0] = std::numeric_limits<double>::quiet_NaN();
      m = 1;
    } else if (b != 0.0) {
      part_[m++] = b;
    }
    n_ = m;
  }

  // Exact when a is an integer and the product does not overflow: the low
  // part is then a multiple of the last bit of b.
  void addProduct(double a, double b) noexcept {
    const auto [p, e] = rgsafemath::two_prod_fma_inline(a, b);
    add(e);
    add(p);
  }

  void add(const Expansion &o) noexcept {
    for (int k = 0; k < o.n_; ++k) {
      add(o.part_[k]);
    }
  }

  // Within 8 unit roundoffs of the sum, with its sign.
  double value() const noexcept {
    double s = 0.0;
    for (int k = 0; k < n_; ++k) {
      s += part_[k];
    }
    return s;
  }

  int size() const noexcept { return n_; }
  double part(int k) const noexcept { return part_[k]; }

private:
  // decide() puts at most 55 terms in one sum, and takeNearer() adds two sums.
  static constexpr int kParts = 128;
  double part_[kParts];
  int n_ = 0;
};

// Lattice vectors (lx,0,0), (xy,ly,0) and (xz,yz,lz). A zero edge is an open
// axis, whose tilts are zero too.
struct Lattice {
  double lx = 0.0;
  double ly = 0.0;
  double lz = 0.0;
  double xy = 0.0;
  double xz = 0.0;
  double yz = 0.0;

  bool tilted() const noexcept { return xy != 0.0 || xz != 0.0 || yz != 0.0; }

  bool finite() const noexcept {
    return std::isfinite(lx) && std::isfinite(ly) && std::isfinite(lz) &&
           std::isfinite(xy) && std::isfinite(xz) && std::isfinite(yz);
  }

  double longest() const noexcept {
    return std::max({lx, ly, lz, std::fabs(xy), std::fabs(xz), std::fabs(yz)});
  }

  // The entries of |H| |H^-1| add up to at most twice this along each row, so a
  // rounding error grows by no more than that on the way into cell coordinates
  // and back. One at right angles.
  double skew() const noexcept {
    const double b = ly > 0.0 ? std::fabs(xy) / ly : 0.0;
    const double c = lz > 0.0 ? (std::fabs(xz) + std::fabs(yz)) / lz : 0.0;
    return (1.0 + b) * (1.0 + c);
  }
};

// Image of x in [0, L], rounded at most once, however far away x lies. NaN
// when x is not finite.
inline double fold(double x, double L) noexcept {
  if (x >= 0.0 && x < L) {
    return x;
  }
  // One edge brings in a point just outside. remainder() is exact.
  double w = x < 0.0 ? x + L : x - L;
  if (!(w >= 0.0 && w <= L)) {
    w = std::remainder(x, L);
    if (w < 0.0) {
      w += L;
    }
  }
  return w;
}

// An exact image of x within half an edge of zero, the half rounded to a
// double. The difference of two doubles within a factor of two is exact, and
// so is remainder().
inline double nearZero(double x, double L) noexcept {
  const double a = std::fabs(x);
  if (a <= 0.5 * L) {
    return x;
  }
  if (a < 1.5 * L) {
    return x - std::copysign(L, x);
  }
  return std::remainder(x, L);
}

// Replace e by e -/+ L when that is nearer zero. |e| is at most 1.5 L.
inline void takeNearer(Expansion &e, double L) noexcept {
  const double t = e.value();
  if (!(std::fabs(t) > 0.499 * L)) {
    return;
  }
  Expansion f = e;
  f.add(t > 0.0 ? -L : L);
  // The two lie on either side of zero, or f is the nearer one already, so
  // |e| > |f| exactly when e + f keeps the sign of e.
  Expansion both = e;
  both.add(f);
  const double s = both.value();
  if (t > 0.0 ? s > 0.0 : s < 0.0) {
    e = f;
  }
}

// Take whole edges off along until it is at most about 0.75 edges from zero.
// move(n) adds n lattice vectors to the image. Each pass takes 50 bits off the
// quotient. False, with the image at some other lattice point, when a quotient
// is too large for the passes or for a double, or when the coordinate itself
// is not finite.
template <typename Move>
bool bringAlong(const Expansion &along, double edge, Move &&move) noexcept {
  if (!(edge > 0.0)) {
    return std::isfinite(along.value());
  }
  constexpr int kPasses = 4;
  for (int pass = 0;; ++pass) {
    const double q = along.value() / edge;
    if (std::fabs(q) <= 0.75) {
      return true;
    }
    if (pass == kPasses || !std::isfinite(q)) {
      return false;
    }
    move(-std::rint(q));
  }
}

// Replace e by an image near zero along y and x. Subtracting b moves x as
// well, so y comes first.
inline bool bringLayerNear(const Lattice &h, Expansion (&e)[3]) noexcept {
  return bringAlong(e[1], h.ly,
                    [&](double n) {
                      e[1].addProduct(n, h.ly);
                      e[0].addProduct(n, h.xy);
                    }) &&
         bringAlong(e[0], h.lx, [&](double n) { e[0].addProduct(n, h.lx); });
}

// The same along z, y and x. Subtracting c moves the other two, so z comes
// first.
inline bool bringNear(const Lattice &h, Expansion (&e)[3]) noexcept {
  return bringAlong(e[2], h.lz,
                    [&](double n) {
                      e[2].addProduct(n, h.lz);
                      e[1].addProduct(n, h.yz);
                      e[0].addProduct(n, h.xz);
                    }) &&
         bringLayerNear(h, e);
}

// Are coordinates of this size so far outside the cell that working on them
// directly costs more than ten bits of a separation?
inline bool farOut(double peak, const Lattice &h) noexcept {
  return peak > 0x1p10 * h.longest();
}

// Replace the point r by an image near zero, for a builder whose points are
// far out. Exact at right angles and within 8 unit roundoffs in a tilted cell,
// which the pad of CutoffTest covers. An open axis is left alone, and so is a
// point the reduction cannot bring in.
inline void bringNear(const Lattice &h, double *r) noexcept {
  if (!h.tilted()) {
    const double edge[3] = {h.lx, h.ly, h.lz};
    for (int d = 0; d < 3; ++d) {
      if (edge[d] > 0.0) {
        r[d] = nearZero(r[d], edge[d]);
      }
    }
    return;
  }
  Expansion e[3];
  for (int d = 0; d < 3; ++d) {
    e[d].add(r[d]);
  }
  if (bringNear(h, e)) {
    for (int d = 0; d < 3; ++d) {
      r[d] = e[d].value();
    }
  }
}

// Squared length of the nearest image of raw as computed. Throws
// gen::mic::RangeError when doubles cannot hold it. The reduced cell is not
// kept for the next pair: CutoffTest::settle must leave no trace.
inline double nearestImage2(const Lattice &h, const std::array<double, 3> &raw) {
  // The reducer needs three edges. One this long brings no image of an open
  // axis nearer.
  const double apart = std::fabs(raw[0]) + std::fabs(raw[1]) + std::fabs(raw[2]);
  const double open = 4.0 * h.skew() * (h.longest() + apart);
  const double a = h.lx > 0.0 ? h.lx : open;
  const double b = h.ly > 0.0 ? h.ly : open;
  const double c = h.lz > 0.0 ? h.lz : open;
  const auto w = gen::mic::fractionalWrap(a, b, c, h.xy, h.xz, h.yz, raw);
  if (!gen::mic::latticeImage(a, b, c, h.xy, h.xz, h.yz, raw, w)) {
    throw gen::mic::RangeError("the separation of two atoms leaves the lattice in binary64");
  }
  const auto d = gen::mic::closestDisplacement(
      gen::mic::obtuseSuperbasis({a, 0.0, 0.0}, {h.xy, b, 0.0}, {h.xz, h.yz, c}),
      {w[0], w[1], w[2]});
  return d.x * d.x + d.y * d.y + d.z * d.z;
}

// The cutoff test shared by the list builders.
class CutoffTest {
public:
  // span is the largest magnitude that enters the caller's arithmetic: its
  // working coordinates, the box origin if it uses one, and the edges. pts
  // are the stored coordinates, indexed by i and j below.
  CutoffTest(double rcutoff, const Lattice &cell, double span,
             const molSys::Point<double> *pts) noexcept
      : rc_(rcutoff), rc2_(rcutoff * rcutoff), cell_(cell), pts_(pts) {
    // Folding, shifting and measuring a separation cost some tens of unit
    // roundoffs of the span, times the skew when the points pass through cell
    // coordinates. The pad allows 1024.
    const double pad = 0x1p-43 * cell.skew() * (span + rcutoff);
    reach_ = rcutoff + 2.0 * pad;
    // Squares keep their relative accuracy in this range.
    plain_ = rc2_ >= 0x1p-960 && rc2_ <= 0x1p960;
    if (!plain_ || !std::isfinite(pad)) {
      return;
    }
    wide_ = reach_;
    const double in = rcutoff - pad;
    const double out = rcutoff + pad;
    lo2_ = in > 0.0 ? in * in * (1.0 - 32.0 * kUnitRoundoff) : 0.0;
    hi2_ = out * out * (1.0 + 32.0 * kUnitRoundoff);
  }

  // Is the pair inside the cutoff? d2 is the caller's squared distance. NaN
  // is neither below lo2_ nor above hi2_, so it is settled as well.
  SEAMS_ALWAYS_INLINE bool operator()(double d2, int i, int j) const noexcept {
    const bool sure = d2 < lo2_;
    if (sure != !(d2 > hi2_)) [[unlikely]] {
      return settle(d2, i, j);
    }
    return sure;
  }

  // The same for a packed slot, whose point index is read only in the band.
  SEAMS_ALWAYS_INLINE bool hit(double d2, const int *ids, int i, int slot) const noexcept {
    const bool sure = d2 < lo2_;
    if (sure != !(d2 > hi2_)) [[unlikely]] {
      return settle(d2, i, ids[slot]);
    }
    return sure;
  }

  // The same for a caller whose first image need not be the nearest. Past the
  // band nearer() returns the squared distance of the nearest one.
  template <typename Nearer>
  bool nearest(double d2, int i, int j, Nearer &&nearer) const {
    if (d2 < lo2_) {
      return true;
    }
    if (d2 > hi2_) {
      return (*this)(nearer(), i, j);
    }
    return stored(i, j);
  }

  // The same for a caller that has no distance it can trust: the exact answer
  // for every pair, or that of the nearest image as computed when there is
  // none. Throws gen::mic::RangeError when doubles cannot hold that image.
  SEAMS_NOINLINE SEAMS_COLD bool stored(int i, int j) const {
    Expansion e[3];
    const int answer = decide(i, j, e);
    return answer < 0 ? computed(e) : answer != 0;
  }

  // The same for a caller that cannot throw. d2 then decides.
  SEAMS_NOINLINE SEAMS_COLD SEAMS_PURE bool settle(double d2, int i, int j) const noexcept {
    Expansion e[3];
    const int answer = decide(i, j, e);
    if (answer >= 0) {
      return answer != 0;
    }
    try {
      return computed(e);
    } catch (const gen::mic::RangeError &) {
      return d2 < rc2_;
    }
  }

  // Squared distance of the nearest images of a pair closer than the cutoff,
  // which is finite, within 32 unit roundoffs. A pair further apart gets that
  // of another image or infinity. Where the stored coordinates do not settle
  // the pair this is the nearest image as computed, or gen::mic::RangeError.
  SEAMS_NOINLINE SEAMS_COLD double distanceSq(int i, int j) const {
    double least = std::numeric_limits<double>::infinity();
    Expansion e[3];
    const int answer = eachImage(i, j, e, [&least](const Expansion (&image)[3]) noexcept {
      const double x = image[0].value();
      const double y = image[1].value();
      const double z = image[2].value();
      least = std::min(least, x * x + y * y + z * z);
      return false;
    });
    return answer < 0 ? nearestImage2(cell_, {e[0].value(), e[1].value(), e[2].value()}) : least;
  }

  double lo2() const noexcept { return lo2_; }
  double hi2() const noexcept { return hi2_; }

  // A search that lists every pair whose computed distance is below this
  // misses no pair inside the cutoff. Infinite when the pad overflows.
  double reach() const noexcept { return reach_; }

  // Cells at least this wide keep every pair up to the far edge of the band
  // in adjacent cells, and two of them along an edge leave at most one image
  // of a pair in the band. Infinite when no width is safe, as when the square
  // of the cutoff is too large or too small for a band.
  double wide() const noexcept { return wide_; }

  // Cells along an edge of this length, each wider than wide() and no more
  // than most. The ratio is cut back before it becomes an int: an edge many
  // orders of magnitude longer than the cutoff would not fit one. One cell
  // when the width is infinite.
  int cellsAlong(double length, int most) const noexcept {
    const double n = std::min(std::floor(length / wide_), static_cast<double>(most));
    if (!(n >= 2.0)) {
      return 1;
    }
    // The quotient may have rounded up to n.
    return length > n * wide_ * (1.0 + 0x1p-49) ? static_cast<int>(n) : static_cast<int>(n) - 1;
  }

  // 1 inside, 0 outside, from the stored coordinates. -1 when the sphere
  // reaches more than kRows rows of images in a tilted cell, or a point lies
  // too many edges out for bringAlong.
  int decide(int i, int j) const noexcept {
    Expansion e[3];
    return decide(i, j, e);
  }

private:
  static constexpr double kRows = 65536.0;

  // The same. e starts empty, and an answer of -1 leaves an image of the pair
  // in it.
  SEAMS_NOINLINE SEAMS_COLD int decide(int i, int j, Expansion (&e)[3]) const noexcept {
    return eachImage(i, j, e,
                     [this](const Expansion (&image)[3]) noexcept { return inside(image); });
  }

  // Gives take() the images of a pair until it returns true: one near the
  // nearest, then every one that the cutoff sphere can reach. 1 when it did or
  // the cutoff is infinite, 0 when no image is left, -1 as in decide().
  template <typename Take>
  int eachImage(int i, int j, Expansion (&e)[3], Take &&take) const noexcept {
    const auto &p = pts_[static_cast<std::size_t>(i)];
    const auto &q = pts_[static_cast<std::size_t>(j)];
    std::array<double, 3> a = {p.x, p.y, p.z};
    std::array<double, 3> b = {q.x, q.y, q.z};
    for (std::size_t d = 0; d < 3; ++d) {
      if (!std::isfinite(a[d]) || !std::isfinite(b[d])) {
        return 0;
      }
    }
    if (!cell_.finite() || !(rc_ > 0.0)) {
      return 0;
    }
    if (std::isinf(rc_)) {
      return 1;
    }
    if (cell_.tilted()) {
      // The rows below count towards kRows, so both ends of a pair have to
      // look at it from the same side.
      if (a < b) {
        std::swap(a, b);
      }
      for (std::size_t d = 0; d < 3; ++d) {
        e[d].add(a[d]);
        e[d].add(-b[d]);
      }
      return eachTiltedImage(e, take);
    }
    // Right angles: the nearest image is nearest along every axis.
    const double edge[3] = {cell_.lx, cell_.ly, cell_.lz};
    for (std::size_t d = 0; d < 3; ++d) {
      if (edge[d] > 0.0) {
        e[d].add(nearZero(a[d], edge[d]));
        e[d].add(-nearZero(b[d], edge[d]));
        takeNearer(e[d], edge[d]);
      } else if (std::isfinite(a[d] - b[d])) {
        e[d].add(a[d]);
        e[d].add(-b[d]);
      } else {
        return 0; // further apart than any finite cutoff
      }
    }
    return take(e) ? 1 : 0;
  }

  // Is the nearest image as computed from the image e inside?
  SEAMS_NOINLINE SEAMS_COLD bool computed(const Expansion (&e)[3]) const {
    return nearestImage2(cell_, {e[0].value(), e[1].value(), e[2].value()}) < rc2_;
  }

  // |e| < rc for one image. The parts of e are finite.
  bool inside(const Expansion (&e)[3]) const noexcept {
    const double x = e[0].value();
    const double y = e[1].value();
    const double z = e[2].value();
    if (plain_) {
      const double s = x * x + y * y + z * z;
      if (s < rc2_ * (1.0 - 32.0 * kUnitRoundoff)) {
        return true;
      }
      if (s > rc2_ * (1.0 + 32.0 * kUnitRoundoff)) {
        return false;
      }
    }
    // Sign of |e|^2 - rc^2 from the products of the parts. The smaller
    // factor of a cross term is below half the larger, so doubling it cannot
    // overflow.
    auto terms = [&](auto &&put) {
      for (const Expansion &v : e) {
        for (int m = 0; m < v.size(); ++m) {
          put(v.part(m), v.part(m));
          for (int n = m + 1; n < v.size(); ++n) {
            put(2.0 * v.part(m), v.part(n));
          }
        }
      }
      put(-rc_, rc_);
    };
    constexpr std::size_t kTerms = 128;
    std::size_t count = 1;
    for (const Expansion &v : e) {
      const auto m = static_cast<std::size_t>(v.size());
      count += m * (m + 1) / 2;
    }
    if (count > kTerms) {
      ProductAccumulator sum;
      terms([&](double u, double v) { sum.add(u, v); });
      return sum.sign() < 0;
    }
    double u[kTerms];
    double v[kTerms];
    std::size_t n = 0;
    terms([&](double s, double t) {
      u[n] = s;
      v[n] = t;
      ++n;
    });
    return exactDotSign(u, v, n) < 0;
  }

  template <typename Take>
  int eachTiltedImage(Expansion (&e)[3], Take &&take) const noexcept {
    const Lattice &h = cell_;
    if (!bringNear(h, e)) {
      return -1;
    }
    const double z = e[2].value();
    // This image need not be the nearest, but for most pairs it is.
    if (take(e)) {
      return 1;
    }
    // Every image the sphere can reach: the layers along c, the rows of a layer
    // along b, and the nearest image in each row along a. Layers and rows are
    // chosen in doubles, in units of the cutoff. Each tolerance is relative to
    // the numbers on its own axis, so one long edge adds no rows, and is 512
    // unit roundoffs where the coordinate takes about 12. The disc of a layer
    // gets that slack once more: with a subnormal cutoff the tolerance of z
    // rounds to zero, and the rounding of dz is all that is left. The images
    // left are measured exactly.
    constexpr double kGrain = 0x1p-44;
    const double zTol = kGrain * (std::fabs(z) + rc_);
    const double zReach = rc_ + zTol;
    const double cLo = h.lz > 0.0 ? std::ceil((z - zReach) / h.lz) : 0.0;
    const double cHi = h.lz > 0.0 ? std::floor((z + zReach) / h.lz) : 0.0;
    if (!(cHi - cLo < kRows)) {
      return -1;
    }
    double rows = 0.0;
    for (double nc = cLo; nc <= cHi; nc += 1.0) {
      const double dz = std::max(std::fabs(z - nc * h.lz) - zTol, 0.0) / rc_;
      const double disc = (1.0 + kGrain) - dz * dz;
      if (disc < 0.0) {
        continue;
      }
      Expansion layer[3] = {e[0], e[1], e[2]};
      layer[2].addProduct(-nc, h.lz);
      layer[1].addProduct(-nc, h.yz);
      layer[0].addProduct(-nc, h.xz);
      if (!bringLayerNear(h, layer)) {
        return -1;
      }
      const double x = layer[0].value();
      const double y = layer[1].value();
      const double yTol = kGrain * (std::fabs(y) + rc_);
      const double yReach = rc_ * std::sqrt(disc) + yTol;
      const double bLo = h.ly > 0.0 ? std::ceil((y - yReach) / h.ly) : 0.0;
      const double bHi = h.ly > 0.0 ? std::floor((y + yReach) / h.ly) : 0.0;
      rows += bHi - bLo + 1.0;
      if (!(rows < kRows)) {
        return -1;
      }
      for (double nb = bLo; nb <= bHi; nb += 1.0) {
        const double dy = std::max(std::fabs(y - nb * h.ly) - yTol, 0.0) / rc_;
        const double chord = disc - dy * dy;
        if (chord < 0.0) {
          continue;
        }
        const double shift = nb * h.xy;
        const double xTol = kGrain * (std::fabs(x) + std::fabs(shift) + rc_);
        const double dx = h.lx > 0.0 ? std::remainder(x - shift, h.lx) : x - shift;
        if (std::fabs(dx) > rc_ * std::sqrt(chord) + xTol) {
          continue;
        }
        Expansion image[3] = {layer[0], layer[1], layer[2]};
        image[1].addProduct(-nb, h.ly);
        image[0].addProduct(-nb, h.xy);
        if (!bringAlong(image[0], h.lx, [&](double n) { image[0].addProduct(n, h.lx); })) {
          return -1;
        }
        if (h.lx > 0.0) {
          takeNearer(image[0], h.lx);
        }
        if (take(image)) {
          return 1;
        }
      }
    }
    return 0;
  }

  double rc_;
  double rc2_;
  double lo2_ = 0.0;
  double hi2_ = std::numeric_limits<double>::infinity();
  double reach_ = std::numeric_limits<double>::infinity();
  double wide_ = std::numeric_limits<double>::infinity();
  bool plain_ = false;
  Lattice cell_;
  const molSys::Point<double> *pts_;
};

} // namespace seams::exact
