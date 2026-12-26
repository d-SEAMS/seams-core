//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#ifndef SEAMS_EUCLIDEAN_MIC_H_
#define SEAMS_EUCLIDEAN_MIC_H_

// Euclidean minimum image for a triclinic cell. The fractional wrap is the
// nearest image only inside the Smith ball. Past that ball the closest
// lattice point is found by the Sommer-Feder-Shalvi slicer over the
// Voronoi-relevant vectors, started from the wrap itself when probes along
// the cell edges and corners settle within the wrap step cap, and otherwise
// from Babai rounding in a reduced basis.
//
// obtuseSuperbasis (euclidean_mic.cpp) finds the relevant vectors once per
// cell. It names every vector by its integer coordinates in the cell and
// takes the sign of every scalar product exactly, so the four vectors
// b_0..b_3 it ends with add up to zero and no two of them have a positive
// product. The relevant vectors are then among their seven subset sums b_S
// (Conway and Sloane, Proc. R. Soc. Lond. A 436, 55, 1992), and a point that
// none of those brings nearer to the origin is a minimum image.
//
// The slicer runs in binary64 and carries the integer coordinates of the
// lattice translate it has applied. Its binary64 result is kept only when
// little cancelled (see closestDisplacement). Otherwise the image is
// re-evaluated as wrap - n . (a, b, c) and either certified or handed to
// refine, which takes every further step on the sign of its exact gain.
// Rounding in Babai or in a long descent, which scales with the reduced
// vectors and not with the wrap, therefore does not reach the result.
//
// A slicer started from the wrap falls back to Babai after four steps. A
// cell-coordinate residual already inside the certified Smith ball (open
// ball of radius half the shortest relevant vector, shrunk by a rounding
// margin) is that ball's unique closest image and is accepted from an
// error-bounded evaluation, with no second descent and no certificate
// replay. The non-cancelling wrap descent does not reference that test or
// the Babai and recertify fallbacks; both sit in a separate call reached
// after the keep check. No other loop has an iteration cap: every step of the
// reduction and of refine lowers an exact squared length, and the reduction
// takes whole multiples of a vector off in one step, so it has some tens of
// steps where the edges are 2^52 apart. Non-finite values, singular cells, and
// lattice coefficients at or above 2^52 throw mic::RangeError without
// poisoning the per-thread basis cache.
//
// How far from the minimum a result can be. The Smith ball, the certified
// images and refine give the nearest image itself. The kept binary64
// descents stop when no computed projection is longer than half of its
// vector, and what rounding hides there is bounded for every cell. With
// u = 2^-53, w the wrap and x the lattice image the descent stands at:
//
//   Only a vector b_S of at most 2 |x| can shorten x. A projection starts
//   within 7 u |w| |b_S| of x . b_S at the wrap, within 22 u |w| |b_S| at a
//   Babai point, and within 19 u |w| |b_S| where a descent of four steps is
//   taken up again. Each step adds 14 u |w| |b_S| for the rounding of the
//   Gram entry and of the subtraction, and the computed |b_S|^2 / 2 is off by
//   6.5 u |w| |b_S|. A product that underflows counts with u |w| |b_S| in
//   each of these, as |b_S|^2 is at least 2^-1021. A kept descent takes at
//   most three steps from the wrap, two from a Babai point, and one when it
//   is taken up again. So
//       2 |x . b_S| - |b_S|^2 <= e |w| |b_S|  with e = 113 u.
//   Let p be the lattice vector that takes x to its nearest image. It is a
//   sum of at most three m_j b_{S_j} with positive integers m_j over nested
//   sets S_j. Nested subset sums have no negative product, so |p|^2 is at
//   least the sum of the m_j^2 |b_{S_j}|^2, and
//       |x|^2 - |x - p|^2 = 2 x . p - |p|^2
//                         <= sum_j m_j (2 x . b_{S_j} - |b_{S_j}|^2)
//                         <= e |w| sum_j m_j |b_{S_j}| <= sqrt(3) e |w| |p|.
//   As |p| <= |x| + |x - p|, the image is longer than the nearest one by at
//   most sqrt(3) e |w|, below 196 u |w|. Rounding of its components adds
//   less than 25 u |w|.
//
// The length of a result therefore exceeds the least length of an image of
// the wrap by less than 2^-45 |w|, whatever the cell.

#include <compiler_compat.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

namespace gen {
namespace mic {

// The cell or the displacement is outside what this header resolves exactly
// in binary64. It is a property of the input, so the C API reports it as
// SEAMS_ERR_RANGE rather than as an internal error.
// The destructor is defined in exception_typeinfo.cpp and is the key
// function: one typeinfo in libyodaLib, which libseams catches. Default
// visibility on ELF. On Windows the class is dllexport from libyodaLib
// (SEAMS_EH_EXPORT) and dllimport in every other translation unit.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4275) // std::runtime_error has no dll interface
#endif
struct SEAMS_EH_API RangeError : std::runtime_error {
  using std::runtime_error::runtime_error;
  ~RangeError() override;
};
#if defined(_MSC_VER)
#pragma warning(pop)
#endif

struct Vec3 {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

// a as hi + lo, each with at most 26 significant bits.
struct Split {
  double hi = 0.0;
  double lo = 0.0;
};

// A reduced cell, as the search reads it for every pair.
struct Obtuse {
  // Hot wrap-path fields first so they stay contiguous in L1 cache.
  // The seven subset sums of the superbasis, in columns 0 to 6: b_0..b_3,
  // then b_0 + b_1, b_0 + b_2, b_0 + b_3. Column 7 is never chosen.
  double rel[3][8]{};
  double halfN2[8]{};
  // dot(rel_i, rel_j), so a binary64 slicer step can update every
  // projection with one subtraction instead of a fresh dot product.
  double gram[8][8]{};
  // Precomputed per-box Voronoi certificate bounds for the final slicer
  // projections t[0..6] after at most three wrap steps.
  double tCut[8]{};
  double tSlope[8]{};
  double maxRelLo1 = 0.0;
  double tRes = 0.0;
  // rel[m][k] is the component of the relevant vector rounded once, and
  // rel[m][k] + relLo[m][k] is that component to about eps^2.
  double relLo[3][8]{};
  // Voronoi test with rounding margins (see voronoiRoom).
  double cut[8]{};
  double slope[8]{};
  double invNorm[8]{};
  // Largest squared row of inv: |Babai coefficient|^2 <= n2(y) * maxInvN2.
  double maxInvN2 = 0.0;
  bool fractional = false;
  // Wrap images often cancel below |w| / 16, so the wrap descent records
  // its steps on the way down.
  bool recordWrap = false;
  // Compact fractional cells try the Smith-ball accept before descending.
  // Needle cells leave it on the cold side so the hot descent stays a leaf.
  bool smithHot = false;
  bool ok = false;
  // Integer coordinates of each relevant vector in (a, b, c).
  double relCoef[3][8]{};
  // The basis Babai rounding works in: three relevant vectors as short as
  // the successive minima of the lattice, their columns in rel, the largest
  // |component| of each, and the inverse of the matrix they form.
  Vec3 babaiVec[3]{};
  int babaiAt[3] = {0, 1, 2};
  double babaiMax[3]{};
  double inv[3][3]{};
  // Rows of the upper-triangular cell, a = (lx, 0, 0), b = (xy, ly, 0),
  // c = (xz, yz, lz), by component, and the largest |component| of each.
  double cellX[3]{};
  double cellY[3]{};
  double cellZ[3]{};
  double cellMax[3]{};
  Split splitX[3]{};
  Split splitY[3]{};
  Split splitZ[3]{};
  double maxRelN2 = 0.0;
  // Certified Smith ball. smithLim2 is a strict upper bound on the squared
  // length of a lattice image that is still inside the open ball of radius
  // λ1/2. inv* = 1/edge, for the fractional residual.
  double smithLim2 = 0.0;
  double smithZ0 = -1.0;
  double smithZ1 = std::numeric_limits<double>::infinity();
  double invX = 0.0;
  double invY = 0.0;
  double invZ = 0.0;
};

// Reduces the cell with the rows a = (lx, 0, 0), b = (xy, ly, 0) and
// c = (xz, yz, lz). ok is false when the cell is singular in binary64: an edge
// is zero, or the squared length of a reduced vector is no normal double.
// Throws RangeError when a reduced vector needs a coordinate of 2^52 or more.
Obtuse obtuseSuperbasis(Vec3 a, Vec3 b, Vec3 c);

// w - n . (a, b, c) for integers n, from the exact sum.
Vec3 exactImage(const Obtuse &s, Vec3 w, const double n[3]);

// The nearest image of w, rounded once, found from the image
// w - n . (a, b, c) by steps along relevant vectors, each taken on the sign
// of its exact gain. n ends as the coordinates of the lattice vector taken off.
Vec3 refine(const Obtuse &s, Vec3 w, double n[3]);

namespace {

constexpr double kIntegral = 4503599627370496.0;
// Fractional residuals this close to an integer are the near-lattice case
// (a lattice vector plus a small Cartesian offset). Random fractional wraps
// fail the first axis. The length check, not this tolerance, is the certificate.
constexpr double kSmithTol = 0.05;

inline double n2(Vec3 v) { return v.x * v.x + v.y * v.y + v.z * v.z; }

inline Vec3 add(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }

inline double maxAbs(Vec3 v) {
  return std::max({std::abs(v.x), std::abs(v.y), std::abs(v.z)});
}

// Half away from zero, matching a truncation after adding just under 1/2.
inline double roundAway(double x) {
  if (!std::isfinite(x) || std::abs(x) >= kIntegral) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  const double t = x + std::copysign(0.49999999999999994, x);
  return static_cast<double>(static_cast<long long>(t));
}

// Veltkamp split of a, each part with at most 26 significant bits.
inline Split split(double a) {
  constexpr double kSplit = 134217729.0;
  const double c = kSplit * a;
  const double hi = c - (c - a);
  return {hi, a - hi};
}

// v as rounded on its own. With FMA hardware the compiler may fuse the
// product that produced v into the sum that consumes it, and the error
// terms computed for the separately rounded product and sum would then no
// longer add up to the exact result.
inline double rounded(double v) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__SSE2__)
  __asm__("" : "+x"(v));
#elif (defined(__GNUC__) || defined(__clang__)) && defined(__aarch64__)
  __asm__("" : "+w"(v));
#elif defined(__GNUC__) || defined(__clang__)
  __asm__("" : "+m"(v));
#else
  volatile double kept = v;
  v = kept;
#endif
  return v;
}

// The rounding error of product = a * b, exactly. Without a hardware FMA,
// std::fma is a library call, so the product is split instead (Dekker); a
// target without FMA cannot contract that split into one.
inline double productError(double a, Split as, double b, Split bs, double product) {
#if defined(FP_FAST_FMA) || defined(__FMA__) || defined(__aarch64__)
  (void)as;
  (void)bs;
  return std::fma(a, b, -product);
#else
  (void)a;
  (void)b;
  return ((as.hi * bs.hi - product) + as.hi * bs.lo + as.lo * bs.hi) + as.lo * bs.lo;
#endif
}

inline double productError(double a, double b, double product) {
  return productError(a, split(a), b, split(b), product);
}

// sum n[i] * x[i] for integers n[i] below 2^52, with the products and partial
// sums carried error-free (Ogita, Rump and Oishi, Dot2), so the result is
// within about one rounding of itself however large the cancelling terms.
template <std::size_t N>
inline double integerDot(const double (&n)[N], const double (&x)[N]) {
  double sum = 0.0;
  double error = 0.0;
  for (std::size_t i = 0; i < N; i++) {
    const double product = rounded(n[i] * x[i]);
    const double next = sum + product;
    const double back = next - sum;
    error += productError(n[i], x[i], product) + ((sum - (next - back)) + (product - back));
    sum = next;
  }
  return sum + error;
}

// a + b as sum + error, exactly (Knuth TwoSum).
inline double sumError(double a, double b, double sum) {
  const double back = sum - a;
  return (a - (sum - back)) + (b - back);
}

// w - n . (a, b, c) for integers n. The products and partial sums are
// error-free and their errors are added up in binary64, which leaves at most
// 2^-101 of the summed terms besides the last rounding. The cell is upper
// triangular, so x has three products, y two, and z one.
inline Vec3 latticeTranslate(const Obtuse &s, Vec3 w, const double n[3]) {
  const double m0 = -n[0];
  const double m1 = -n[1];
  const double m2 = -n[2];
  const Split s0 = split(m0);
  const Split s1 = split(m1);
  const Split s2 = split(m2);
  const double px0 = rounded(m0 * s.cellX[0]);
  const double px1 = rounded(m1 * s.cellX[1]);
  const double px2 = rounded(m2 * s.cellX[2]);
  const double py1 = rounded(m1 * s.cellY[1]);
  const double py2 = rounded(m2 * s.cellY[2]);
  const double pz2 = rounded(m2 * s.cellZ[2]);
  const double ex = productError(m0, s0, s.cellX[0], s.splitX[0], px0) +
                    productError(m1, s1, s.cellX[1], s.splitX[1], px1) +
                    productError(m2, s2, s.cellX[2], s.splitX[2], px2);
  const double ey = productError(m1, s1, s.cellY[1], s.splitY[1], py1) +
                    productError(m2, s2, s.cellY[2], s.splitY[2], py2);
  const double ez = productError(m2, s2, s.cellZ[2], s.splitZ[2], pz2);
  const double x01 = px0 + px1;
  const double x2w = w.x + px2;
  const double sx = x01 + x2w;
  const double sy = w.y + py1;
  const double ty = sy + py2;
  const double sz = w.z + pz2;
  const double cx = ex + sumError(px0, px1, x01) + sumError(w.x, px2, x2w) + sumError(x01, x2w, sx);
  const double cy = ey + sumError(w.y, py1, sy) + sumError(sy, py2, ty);
  const double cz = ez + sumError(w.z, pz2, sz);
  return {sx + cx, ty + cy, sz + cz};
}

inline void requireIntegral(const double n[3]) {
  if (!(std::abs(n[0]) < kIntegral && std::abs(n[1]) < kIntegral &&
        std::abs(n[2]) < kIntegral)) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
}

// w - n . (a, b, c) for integers n, within about one rounding of its length.
// An image that cancels so far that the terms of latticeTranslate show in it
// is rounded from the exact sum.
inline Vec3 imageAt(const Obtuse &s, Vec3 w, const double n[3]) {
  const Vec3 x = latticeTranslate(s, w, n);
  const double terms = maxAbs(w) + std::abs(n[0]) * s.cellMax[0] +
                       std::abs(n[1]) * s.cellMax[1] + std::abs(n[2]) * s.cellMax[2];
  return terms <= 0x1p44 * maxAbs(x) ? x : exactImage(s, w, n);
}

constexpr int kFractionalSteps = 4;
// A binary64 descent from the Babai point that has not settled after this
// many steps continues in refine.
constexpr int kSlicerSteps = 16;

// Babai rounding of y in the reduced basis: returns y minus the rounded
// lattice vector in binary64, its coordinates in that basis in z, and
// `scale` = sum |z_i| max|b_i|, which bounds the cancellation.
inline Vec3 babai(const Obtuse &s, Vec3 y, double z[3], double &scale) {
  double c[3];
  const double yv[3] = {y.x, y.y, y.z};
  for (int k = 0; k < 3; k++) {
    c[k] = s.inv[0][k] * yv[0] + s.inv[1][k] * yv[1] + s.inv[2][k] * yv[2];
    if (!std::isfinite(c[k])) {
      throw RangeError(
          "minimum-image Babai coefficient exceeds binary64 range");
    }
    z[k] = roundAway(c[k]);
  }
  const Vec3 &b0 = s.babaiVec[0];
  const Vec3 &b1 = s.babaiVec[1];
  const Vec3 &b2 = s.babaiVec[2];
  scale = std::abs(z[0]) * s.babaiMax[0] + std::abs(z[1]) * s.babaiMax[1] +
          std::abs(z[2]) * s.babaiMax[2];
  return {y.x - (z[0] * b0.x + z[1] * b1.x + z[2] * b2.x),
          y.y - (z[0] * b0.y + z[1] * b1.y + z[2] * b2.y),
          y.z - (z[0] * b0.z + z[1] * b1.z + z[2] * b2.z)};
}

// Adds the cell coordinates of the combination z of the Babai basis to n.
// Each stored coefficient is an integer, and z[k] multiplies only those of
// its own vector. The product that has to be an exact binary64 integer is
// that term, not max|z| times the largest coefficient of a different
// vector. A term at or above 2^52 is rejected; requireIntegral then
// rejects a sum that reaches the same line.
inline void addBabai(const Obtuse &s, const double z[3], double n[3]) {
  for (int m = 0; m < 3; m++) {
    double sum = 0.0;
    for (int k = 0; k < 3; k++) {
      const double term = z[k] * s.relCoef[m][s.babaiAt[k]];
      if (!(std::abs(term) < kIntegral)) {
        throw RangeError(
            "minimum-image lattice coefficient exceeds binary64 integer precision");
      }
      sum += term;
    }
    n[m] += sum;
  }
}

// Wrap-path slicer. Uses 8-element arrays so the compiler vectorizes the
// initial projections, gain differences, and Gram updates, selects the best
// gain with a branchless 7-way reduction tree, and exits immediately when
// no projection exceeds its half-norm. Hitting `cap` falls back to Babai.
// With Track, the integer cell coordinates of each step are added to n.
// With Record (cap at most 16), path gets 4 bits per step, the first step
// highest: 2 * k + (sign < 0) for the relevant vector k taken.
template <bool Track = false, bool Record = false, bool OutT = false>
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("O3,tree-vectorize")))
#endif
inline int descendFast(const Obtuse &s, Vec3 &x, int cap, double *n = nullptr,
                       unsigned long long *path = nullptr, double *tOut = nullptr) {
  unsigned long long code = 0;
  double xx = x.x;
  double xy = x.y;
  double xz = x.z;
  double t[8];
  for (int k = 0; k < 8; k++) {
    t[k] = xx * s.rel[0][k] + xy * s.rel[1][k] + xz * s.rel[2][k];
  }
  for (int iter = 0; iter < cap; iter++) {
    double g[8];
    for (int k = 0; k < 8; k++) {
      g[k] = std::abs(t[k]) - s.halfN2[k];
    }
    const bool c01 = g[1] > g[0];
    const double m01 = c01 ? g[1] : g[0];
    const int i01 = c01 ? 1 : 0;
    const bool c23 = g[3] > g[2];
    const double m23 = c23 ? g[3] : g[2];
    const int i23 = c23 ? 3 : 2;
    const bool c45 = g[5] > g[4];
    const double m45 = c45 ? g[5] : g[4];
    const int i45 = c45 ? 5 : 4;
    const bool c03 = m23 > m01;
    const double m03 = c03 ? m23 : m01;
    const int i03 = c03 ? i23 : i01;
    const bool c46 = g[6] > m45;
    const double m46 = c46 ? g[6] : m45;
    const int i46 = c46 ? 6 : i45;
    const bool c06 = m46 > m03;
    const double bestG = c06 ? m46 : m03;
    const int at = c06 ? i46 : i03;
    if (!(bestG > 0.0)) {
      x = {xx, xy, xz};
      if constexpr (Record) {
        *path = code;
      }
      if constexpr (OutT) {
        for (int k = 0; k < 8; k++) {
          tOut[k] = t[k];
        }
      }
      return iter;
    }
    const bool pos = t[at] > 0.0;
    const double f = pos ? 1.0 : -1.0;
    if constexpr (Record) {
      code = (code << 4) | static_cast<unsigned long long>(2 * at + (pos ? 0 : 1));
    }
    xx -= f * s.rel[0][at];
    xy -= f * s.rel[1][at];
    xz -= f * s.rel[2][at];
    if constexpr (Track) {
      for (int m = 0; m < 3; m++) {
        n[m] += f * s.relCoef[m][at];
      }
    }
    if (iter + 1 < cap) {
      for (int k = 0; k < 8; k++) {
        t[k] -= f * s.gram[at][k];
      }
      unsigned any = 0;
      for (int k = 0; k < 8; k++) {
        any |= static_cast<unsigned>(std::abs(t[k]) > s.halfN2[k]);
      }
      if (!any) {
        x = {xx, xy, xz};
        if constexpr (Record) {
          *path = code;
        }
        if constexpr (OutT) {
          for (int k = 0; k < 8; k++) {
            tOut[k] = t[k];
          }
        }
        return iter + 1;
      }
    }
  }
  x = {xx, xy, xz};
  if constexpr (Record) {
    *path = code;
  }
  return cap;
}

// Distance by which x clears the Voronoi cell of the origin with room for
// rounding, positive when it lies strictly inside: x is within about one
// rounding of its lattice image, each stored relevant vector within about
// one rounding of its lattice vector, and the binary64 dot product within
// 3 eps |x| |r|. Those move x . r by under 8 eps |x| |r| and |r|^2 / 2 by
// under 4 eps |r|^2, half the margins in cut and slope, so the exact image
// is then the unique minimum image, and so is any lattice image within the
// returned distance of x. |x|_1 bounds |x|. The 2^-1000 in cut covers
// absolute rounding where products are subnormal.
inline double voronoiRoom(const Obtuse &s, Vec3 x) {
  const double xn = std::abs(x.x) + std::abs(x.y) + std::abs(x.z);
  double room[8];
  for (int k = 0; k < 8; k++) {
    const double p = x.x * s.rel[0][k] + x.y * s.rel[1][k] + x.z * s.rel[2][k];
    room[k] = (s.cut[k] - (std::abs(p) + s.slope[k] * xn)) * s.invNorm[k];
  }
  return std::min(std::min(std::min(room[0], room[1]), std::min(room[2], room[3])),
                  std::min(std::min(room[4], room[5]), room[6]));
}

inline bool insideVoronoi(const Obtuse &s, Vec3 x) { return voronoiRoom(s, x) > 0.0; }

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline Vec3 closestBabai(const Obtuse &s, const Vec3 &w, double w2) {
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
  const auto kept = [w2](double x2) { return x2 >= (1.0 / 256.0) * w2; };
  double n[3] = {0.0, 0.0, 0.0};
  double z[3];
  double scale = 0.0;
  const Vec3 rounded = babai(s, w, z, scale);
  if (scale <= 2.0 * maxAbs(w) && w2 < kRange) {
    const double r2 = n2(rounded);
    if (r2 <= w2) {
      Vec3 y = rounded;
      const int steps = descendFast(s, y, 3);
      if (steps < 3) {
        const double y2 = n2(y);
        if (kept(y2)) {
          return y2 < w2 ? y : w;
        }
      }
    }
  }
  addBabai(s, z, n);
  requireIntegral(n);
  Vec3 x = imageAt(s, w, n);
  Vec3 y = x;
  const int steps = descendFast<true>(s, y, kSlicerSteps, n);
  if (steps < kSlicerSteps) {
    requireIntegral(n);
    if (steps > 0) {
      x = imageAt(s, w, n);
    }
    if (insideVoronoi(s, x)) {
      return n2(x) < w2 ? x : w;
    }
  }
  const Vec3 ref = refine(s, w, n);
  return n2(ref) < w2 ? ref : w;
}

// Replay helper for the rare near-tie fallback: recover integer cell
// coordinates n from the recorded path and run refine.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline Vec3 refineFromPath(const Obtuse &s, Vec3 w, double w2, unsigned long long path,
                           int steps) {
  double n[3] = {0.0, 0.0, 0.0};
  for (int i = steps - 1; i >= 0; i--) {
    const unsigned code = static_cast<unsigned>(path >> (4 * i)) & 15u;
    const int at = static_cast<int>(code >> 1);
    const double f = (code & 1u) != 0 ? -1.0 : 1.0;
    for (int m = 0; m < 3; m++) {
      n[m] += f * s.relCoef[m][at];
    }
  }
  const Vec3 ref = refine(s, w, n);
  return n2(ref) < w2 ? ref : w;
}

// Slow fallback when the fast tFinal certificate does not clear its margin:
// check voronoiRoom(y) > 2 |lo|_1 first, then recover integer coordinates n
// from the recorded path and run refine.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline Vec3 certifySlow(const Obtuse &s, const Vec3 &w, double w2, const Vec3 &y,
                        const Vec3 &x, const Vec3 &lo, double moved,
                        unsigned long long path, int steps) {
  if (x.x == y.x && x.y == y.y && x.z == y.z && voronoiRoom(s, y) > 2.0 * moved) {
    const Vec3 image = add(y, lo);
    return n2(image) < w2 ? image : w;
  }
  return refineFromPath(s, w, w2, path, steps);
}

// A short wrap descent from w whose image y cancelled below |w| / 16, with
// its `steps` steps recorded in `path` and final projections in `tFinal`.
// The steps subtract relevant vectors with sign +-1, so replaying them
// repeats every rounding exactly; the rounding of each subtraction and the
// low part of each relevant vector give the image as y + lo to about eps^2
// per step. When tFinal clears the precomputed per-box Voronoi margins,
// y + lo is the unique minimum image without calling voronoiRoom or refine.
// For a single step with exact/tiny relLo, IEEE-754 round-to-nearest already
// guarantees |y - y_exact| <= 1.5 eps |y|_1, avoiding the TwoSum replay too.
#if defined(__clang__)
__attribute__((noinline))
#elif defined(__GNUC__)
__attribute__((noinline, optimize("O3,tree-vectorize")))
#endif
inline Vec3 certifyWrapT(const Obtuse &s, double wx, double wy, double wz, double w2,
                         double yx, double yy, double yz, unsigned long long path, int steps,
                         const double tFinal[8]) {
  const double wn = std::abs(wx) + std::abs(wy) + std::abs(wz);
  unsigned tOk = 1u;
  for (int k = 0; k < 8; k++) {
    tOk &= static_cast<unsigned>(std::abs(tFinal[k]) + s.tSlope[k] * wn < s.tCut[k]);
  }
  const Vec3 y{yx, yy, yz};
  const Vec3 w{wx, wy, wz};
  if (steps == 1 && tOk != 0u) {
    const double y1 = std::abs(yx) + std::abs(yy) + std::abs(yz);
    if (y1 > 0x1p-900 && s.maxRelLo1 <= 0x1p-52 * y1) {
      return n2(y) < w2 ? y : w;
    }
  }
  static constexpr double kSign[2] = {1.0, -1.0};
  double xx = wx;
  double xy = wy;
  double xz = wz;
  double lox = 0.0;
  double loy = 0.0;
  double loz = 0.0;
  const auto replayStep = [&](unsigned code) {
    const int at = static_cast<int>(code >> 1);
    const double f = kSign[code & 1u];
    const double rx = -f * s.rel[0][at];
    const double ry = -f * s.rel[1][at];
    const double rz = -f * s.rel[2][at];
    const double nx = xx + rx;
    const double ny = xy + ry;
    const double nz = xz + rz;
    lox += sumError(xx, rx, nx) - f * s.relLo[0][at];
    loy += sumError(xy, ry, ny) - f * s.relLo[1][at];
    loz += sumError(xz, rz, nz) - f * s.relLo[2][at];
    xx = nx;
    xy = ny;
    xz = nz;
  };
  if (steps == 2) {
    replayStep(static_cast<unsigned>(path >> 4) & 15u);
    replayStep(static_cast<unsigned>(path) & 15u);
  } else if (steps == 3) {
    replayStep(static_cast<unsigned>(path >> 8) & 15u);
    replayStep(static_cast<unsigned>(path >> 4) & 15u);
    replayStep(static_cast<unsigned>(path) & 15u);
  } else {
    for (int i = steps - 1; i >= 0; i--) {
      replayStep(static_cast<unsigned>(path >> (4 * i)) & 15u);
    }
  }
  const double moved = std::abs(lox) + std::abs(loy) + std::abs(loz);
  const Vec3 image{yx + lox, yy + loy, yz + loz};
  const double img1 = std::abs(image.x) + std::abs(image.y) + std::abs(image.z);
#if defined(__GNUC__) || defined(__clang__)
  if (__builtin_expect(xx == yx && xy == yy && xz == yz && tOk != 0u &&
                           moved <= 0x1p-20 * img1 && wn * 0x1p-47 + s.tRes <= img1,
                       1)) {
#else
  if (xx == yx && xy == yy && xz == yz && tOk != 0u && moved <= 0x1p-20 * img1 &&
      wn * 0x1p-47 + s.tRes <= img1) {
#endif
    return n2(image) < w2 ? image : w;
  }
  return certifySlow(s, w, w2, y, Vec3{xx, xy, xz}, Vec3{lox, loy, loz}, moved, path, steps);
}

// certifyWrapT for a cell that does not record its wrap steps: the descent
// from w runs again, recording.
#if defined(__clang__)
__attribute__((noinline))
#elif defined(__GNUC__)
__attribute__((noinline, optimize("O3,tree-vectorize")))
#endif
inline Vec3 recertifyWrap(const Obtuse &s, const Vec3 &w, double w2) {
  Vec3 y = w;
  unsigned long long path = 0;
  double tFinal[8];
  const int steps = descendFast<false, true, true>(s, y, kFractionalSteps, nullptr, &path, tFinal);
  if (steps < kFractionalSteps) {
    return certifyWrapT(s, w.x, w.y, w.z, w2, y.x, y.y, y.z, path, steps, tFinal);
  }
  return closestBabai(s, w, w2);
}

// Nearest integer, half away from zero, or false when x is not a safe
// binary64 integer coefficient.
inline bool nearestInt(double x, double &n) {
  if (!(std::abs(x) < kIntegral)) {
    return false;
  }
  const double t = x + std::copysign(0.49999999999999994, x);
  n = static_cast<double>(static_cast<long long>(t));
  return true;
}

SEAMS_INLINE_ATTR
inline bool smithCandidate(const Obtuse &s, Vec3 w, double &nx, double &ny, double &nz) {
  const double z = w.z * s.invZ;
  if (!nearestInt(z, nz) || !(std::abs(z - nz) < kSmithTol)) {
    return false;
  }
  const double y = (w.y - z * s.cellY[2]) * s.invY;
  if (!nearestInt(y, ny) || !(std::abs(y - ny) < kSmithTol)) {
    return false;
  }
  const double x = (w.x - y * s.cellX[1] - z * s.cellX[2]) * s.invX;
  return nearestInt(x, nx) && std::abs(x - nx) < kSmithTol;
}

// Image of w - n.(a,b,c) for coefficients in {-1,0,1}. Those products are
// exact. TwoSum on each sum leaves a residual of order eps^2 |w|, returned
// in radBound as a strict upper bound on the absolute error of every
// component (far above the residual, far below a geometric margin).
inline bool unitCoeffImage(const Obtuse &s, Vec3 w, double nx, double ny, double nz, Vec3 &out,
                           double &radBound) {
  const double p0 = rounded(nx * s.cellX[0]);
  const double p1 = rounded(ny * s.cellX[1]);
  const double p2 = rounded(nz * s.cellX[2]);
  const double q1 = rounded(ny * s.cellY[1]);
  const double q2 = rounded(nz * s.cellY[2]);
  const double r2 = rounded(nz * s.cellZ[2]);
  const double s01 = p0 + p1;
  const double e01 = sumError(p0, p1, s01);
  const double px = s01 + p2;
  const double epx = sumError(s01, p2, px);
  const double ix = w.x - px;
  const double eix = sumError(w.x, -px, ix);
  const double xx = rounded(ix + ((eix - epx) - e01));
  const double py = q1 + q2;
  const double epy = sumError(q1, q2, py);
  const double iy = w.y - py;
  const double eiy = sumError(w.y, -py, iy);
  const double yy = rounded(iy + (eiy - epy));
  const double iz = w.z - r2;
  const double eiz = sumError(w.z, -r2, iz);
  const double zz = rounded(iz + eiz);
  if (!(std::isfinite(xx) && std::isfinite(yy) && std::isfinite(zz))) {
    return false;
  }
  out = {xx, yy, zz};
  const double scale = std::abs(w.x) + std::abs(w.y) + std::abs(w.z) + std::abs(p0) +
                       std::abs(p1) + std::abs(p2) + std::abs(q1) + std::abs(q2) + std::abs(r2);
  radBound = scale * 0x1p-90 + 0x1p-900;
  return true;
}

// Accept the image of the coefficients from smithCandidate when a rigorous
// upper bound on its length sits under smithLim2. The ball of radius λ1/2
// is inside the Voronoi cell, so that image is the unique minimum image.
SEAMS_INLINE_ATTR
inline bool smithFromN(const Obtuse &s, Vec3 w, double w2, double nx, double ny, double nz,
                       Vec3 &out) {
  if (!(s.smithLim2 > 0.0)) {
    return false;
  }
  Vec3 image;
  double radBound = 0.0;
  if (std::abs(nx) <= 1.0 && std::abs(ny) <= 1.0 && std::abs(nz) <= 1.0) {
    if (!unitCoeffImage(s, w, nx, ny, nz, image, radBound)) {
      return false;
    }
  } else {
    const double n[3] = {nx, ny, nz};
    image = imageAt(s, w, n);
    if (!(std::isfinite(image.x) && std::isfinite(image.y) && std::isfinite(image.z))) {
      return false;
    }
    const double scale = std::abs(w.x) + std::abs(w.y) + std::abs(w.z) +
                         std::abs(nx) * (std::abs(s.cellX[0]) + std::abs(s.cellX[1]) +
                                         std::abs(s.cellX[2])) +
                         std::abs(ny) * (std::abs(s.cellY[1]) + std::abs(s.cellY[2])) +
                         std::abs(nz) * std::abs(s.cellZ[2]);
    radBound = scale * 0x1p-80 + 0x1p-900;
  }
  const double bx = std::abs(image.x) + radBound;
  const double by = std::abs(image.y) + radBound;
  const double bz = std::abs(image.z) + radBound;
  const double upper = (bx * bx + by * by) + bz * bz;
  if (!(upper < s.smithLim2 && upper * (1.0 + 0x1p-40) < s.smithLim2)) {
    return false;
  }
  if (!(n2(image) < w2)) {
    return false;
  }
  out = image;
  return true;
}

// Non-cancelling plain wrap. No recertify or Babai symbol.
SEAMS_INLINE_ATTR
inline bool hotPlain(const Obtuse &s, Vec3 w, double w2, Vec3 &out, int &steps) {
  Vec3 y = w;
  steps = descendFast(s, y, kFractionalSteps);
  out = y;
  if (steps < kFractionalSteps) {
    const double y2 = n2(y);
    if (y2 >= (1.0 / 256.0) * w2) {
      if (!(y2 < w2)) {
        out = w;
      }
      return true;
    }
  }
  return false;
}

// Speed-optimized, not cold: long-skew cells take the failure edge on a
// sizable fraction of wraps, and a size-optimized clone shows up in the median.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline Vec3 coldResolve(const Obtuse &s, const Vec3 &w, double w2, const Vec3 &partial, int steps) {
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
  if (s.smithLim2 > 0.0 && w2 > s.smithLim2 && w2 < kRange) {
    double nx = 0.0;
    double ny = 0.0;
    double nz = 0.0;
    Vec3 image;
    if (smithCandidate(s, w, nx, ny, nz) && smithFromN(s, w, w2, nx, ny, nz, image)) {
      return image;
    }
  }
  // The hot budget is four steps. Every measured wrap that hits it is the
  // minimum one or two slicer steps later, so continue from that image
  // instead of starting Babai. A cancelled image is not kept.
  if (s.fractional && w2 < kRange && steps >= kFractionalSteps) {
    Vec3 y = partial;
    const int st = descendFast(s, y, 2);
    if (st < 2) {
      const double y2 = n2(y);
      if (y2 >= (1.0 / 256.0) * w2) {
        return y2 < w2 ? y : w;
      }
    }
    return closestBabai(s, w, w2);
  }
  if (s.fractional && w2 < kRange) {
    return recertifyWrap(s, w, w2);
  }
  return closestBabai(s, w, w2);
}

// Smith accept as its own speed-optimized leaf, so the residual test and the
// compensated image are not in the straight-line wrap descent.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline bool trySmith(const Obtuse &s, const Vec3 &w, double w2, Vec3 &out) {
  double nx = 0.0;
  double ny = 0.0;
  double nz = 0.0;
  if (!smithCandidate(s, w, nx, ny, nz)) {
    return false;
  }
  return smithFromN(s, w, w2, nx, ny, nz, out);
}

// Recording slicer. Runs at O3+vectorize with the descent loop directly
// inlined so there is no call overhead or stack copy of t[8] on kept wraps.
// Near-lattice residuals inside the Smith ball are filtered in 3 instructions
// on |w.z| before descending; cancelled descents certify from t[0..6].
#if defined(__clang__)
__attribute__((noinline))
#elif defined(__GNUC__)
__attribute__((noinline, optimize("O3,tree-vectorize")))
#endif
inline Vec3 recordDisplacement(const Obtuse &s, double wx, double wy, double wz, double w2) {
  const double az = std::abs(wz);
#if defined(__GNUC__) || defined(__clang__)
  if (__builtin_expect(az < s.smithZ0 || az > s.smithZ1, 0)) {
#else
  if (az < s.smithZ0 || az > s.smithZ1) {
#endif
    const double z = wz * s.invZ;
    double nz = 0.0;
    if (nearestInt(z, nz) && std::abs(z - nz) < kSmithTol) {
      const double y = (wy - z * s.cellY[2]) * s.invY;
      double ny = 0.0;
      if (nearestInt(y, ny) && std::abs(y - ny) < kSmithTol) {
        Vec3 image;
        if (trySmith(s, Vec3{wx, wy, wz}, w2, image)) {
          return image;
        }
      }
    }
  }
  unsigned long long code = 0;
  double xx = wx;
  double xy = wy;
  double xz = wz;
  double t[8];
  for (int k = 0; k < 8; k++) {
    t[k] = xx * s.rel[0][k] + xy * s.rel[1][k] + xz * s.rel[2][k];
  }
  int steps = kFractionalSteps;
  for (int iter = 0; iter < kFractionalSteps - 1; iter++) {
    double g[8];
    for (int k = 0; k < 8; k++) {
      g[k] = std::abs(t[k]) - s.halfN2[k];
    }
    const bool c01 = g[1] > g[0];
    const double m01 = c01 ? g[1] : g[0];
    const int i01 = c01 ? 1 : 0;
    const bool c23 = g[3] > g[2];
    const double m23 = c23 ? g[3] : g[2];
    const int i23 = c23 ? 3 : 2;
    const bool c45 = g[5] > g[4];
    const double m45 = c45 ? g[5] : g[4];
    const int i45 = c45 ? 5 : 4;
    const bool c03 = m23 > m01;
    const double m03 = c03 ? m23 : m01;
    const int i03 = c03 ? i23 : i01;
    const bool c46 = g[6] > m45;
    const double m46 = c46 ? g[6] : m45;
    const int i46 = c46 ? 6 : i45;
    const bool c06 = m46 > m03;
    const double bestG = c06 ? m46 : m03;
    const int at = c06 ? i46 : i03;
    if (!(bestG > 0.0)) {
      steps = iter;
      break;
    }
    const bool pos = t[at] > 0.0;
    const double f = pos ? 1.0 : -1.0;
    code = (code << 4) | static_cast<unsigned long long>(2 * at + (pos ? 0 : 1));
    xx -= f * s.rel[0][at];
    xy -= f * s.rel[1][at];
    xz -= f * s.rel[2][at];
    for (int k = 0; k < 8; k++) {
      t[k] -= f * s.gram[at][k];
    }
  }
  if (steps == kFractionalSteps) {
    unsigned any = 0;
    for (int k = 0; k < 8; k++) {
      any |= static_cast<unsigned>(std::abs(t[k]) > s.halfN2[k]);
    }
    if (!any) {
      steps = kFractionalSteps - 1;
    }
  }
  if (steps < kFractionalSteps) {
    const double y2 = xx * xx + xy * xy + xz * xz;
#if defined(__GNUC__) || defined(__clang__)
    if (__builtin_expect(y2 >= (1.0 / 256.0) * w2, 1)) {
#else
    if (y2 >= (1.0 / 256.0) * w2) {
#endif
      return y2 < w2 ? Vec3{xx, xy, xz} : Vec3{wx, wy, wz};
    }
    return certifyWrapT(s, wx, wy, wz, w2, xx, xy, xz, code, steps, t);
  }
  return closestBabai(s, Vec3{wx, wy, wz}, w2);
}

// Non-cancelling wrap. Names neither recertify nor Babai; the failure
// edge is one separate call.
SEAMS_INLINE_ATTR
inline Vec3 plainDisplacement(const Obtuse &s, const Vec3 &w, double w2) {
  Vec3 out;
  int steps = -1;
#if defined(__GNUC__) || defined(__clang__)
  if (__builtin_expect(hotPlain(s, w, w2, out, steps), 1)) {
#else
  if (hotPlain(s, w, w2, out, steps)) {
#endif
    return out;
  }
  return coldResolve(s, w, w2, out, steps);
}

// Binary64 results are kept only when nothing cancelled far below |w|: the
// Babai rounding subtracts lattice vectors with sum |z_i| max|b_i| at most
// 2 max|w|, a Babai descent takes at most two steps, a wrap descent takes
// at most three steps, and the image is at least |w| / 16. A short wrap
// that cancelled is certified from its recorded steps and final projections,
// or recorded on a second descent when the cell does not record. A wrap that
// uses the whole four-step budget is continued for two slicer steps and kept
// when that image has not cancelled; otherwise it goes to Babai. Any vector
// already inside the certified Smith ball (|w|^2 < smithLim2) is its own
// unique minimum image and returns immediately.
SEAMS_INLINE_ATTR
inline Vec3 closestDisplacement(const Obtuse &s, const Vec3 &w, double w2) {
  if (!s.ok) {
    throw RangeError(
        "minimum-image cell is numerically singular in binary64");
  }
  if (!(w2 * s.maxInvN2 < kIntegral * kIntegral)) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  if (w2 < s.smithLim2) {
    return w;
  }
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
#if defined(__GNUC__) || defined(__clang__)
  if (__builtin_expect(s.recordWrap && w2 < kRange, 0)) {
#else
  if (s.recordWrap && w2 < kRange) {
#endif
    return recordDisplacement(s, w.x, w.y, w.z, w2);
  }
#if defined(__GNUC__) || defined(__clang__)
  if (__builtin_expect(!(s.fractional && w2 < kRange), 0)) {
#else
  if (!(s.fractional && w2 < kRange)) {
#endif
    return closestBabai(s, w, w2);
  }
  // Compact cells only. The 3-instruction |w.z| filter rejects 90% of random
  // wraps without division or integer conversion; a near-lattice residual
  // falls through into trySmith.
  if (s.smithHot) {
    const double az = std::abs(w.z);
#if defined(__GNUC__) || defined(__clang__)
    if (__builtin_expect(az < s.smithZ0 || az > s.smithZ1, 0)) {
#else
    if (az < s.smithZ0 || az > s.smithZ1) {
#endif
      Vec3 image;
      if (trySmith(s, w, w2, image)) {
        return image;
      }
    }
  }
  return plainDisplacement(s, w, w2);
}

inline Vec3 closestDisplacement(const Obtuse &s, Vec3 w) {
  return closestDisplacement(s, w, n2(w));
}

struct Cached {
  double key[6]{};
  Obtuse s{};
  bool filled = false;
};

inline bool sameKey(const double *a, const double *b) {
  for (int i = 0; i < 6; i++) {
    if (a[i] != b[i]) {
      return false;
    }
  }
  return true;
}

// A cell that cannot be reduced is the same cell on the next pair. Remember
// it so the search is not repeated for every neighbour.
struct RefusedCell {
  double key[6]{};
  bool set = false;
};

inline RefusedCell &refusedCell() {
  thread_local RefusedCell refused;
  return refused;
}

inline bool cellRefused(const double key[6]) {
  const RefusedCell &refused = refusedCell();
  return refused.set && sameKey(refused.key, key);
}

inline void refuseCell(const double key[6]) {
  RefusedCell &refused = refusedCell();
  for (int i = 0; i < 6; i++) {
    refused.key[i] = key[i];
  }
  refused.set = true;
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline const Cached &fillCachedBasis(Cached (&slots)[4], int &hand, const Cached *&lastSlot,
                                     double lx, double ly, double lz,
                                     double xy, double xz, double yz) {
  const double key[6] = {lx, ly, lz, xy, xz, yz};
  if (cellRefused(key)) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  for (int idx = 0; idx < 4; idx++) {
    if (slots[idx].filled && sameKey(slots[idx].key, key)) {
      lastSlot = &slots[idx];
      return slots[idx];
    }
  }
  const int i = hand;
  hand = (hand + 1) % 4;
  Cached &slot = slots[i];
  const Vec3 a{lx, 0.0, 0.0};
  const Vec3 b{xy, ly, 0.0};
  const Vec3 c{xz, yz, lz};
  if (lastSlot == &slot) {
    lastSlot = nullptr;
  }
  slot.filled = false;
  Obtuse s;
  try {
    s = obtuseSuperbasis(a, b, c);
  } catch (const RangeError &) {
    refuseCell(key);
    throw;
  }
  for (int k = 0; k < 6; k++) {
    slot.key[k] = key[k];
  }
  slot.s = s;
  slot.filled = true;
  lastSlot = &slot;
  return slot;
}

SEAMS_INLINE_ATTR
inline const Cached &cachedBasis(double lx, double ly, double lz, double xy, double xz,
                                 double yz) {
  thread_local Cached slots[4];
  thread_local int hand = 0;
  thread_local const Cached *lastSlot = nullptr;
  const Cached *mru = lastSlot;
  if (mru != nullptr && mru->key[0] == lx && mru->key[1] == ly && mru->key[2] == lz &&
      mru->key[3] == xy && mru->key[4] == xz && mru->key[5] == yz) {
    return *mru;
  }
  return fillCachedBasis(slots, hand, lastSlot, lx, ly, lz, xy, xz, yz);
}

// Nearest integer of a quotient carried in a type that still resolves
// fractions past the binary64 mantissa. A coefficient at or above 2^52 is
// a range error: rounding it would pick a different lattice vector.
#if defined(__SIZEOF_FLOAT128__)
inline double roundCoefficient(__float128 q) {
  const __float128 limit = static_cast<__float128>(kIntegral);
  if (!(q < limit && -q < limit)) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  return static_cast<double>(std::nearbyint(static_cast<long double>(q)));
}
#else
inline double roundCoefficient(long double q) {
  const long double limit = static_cast<long double>(kIntegral);
  if (!(q < limit && -q < limit)) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  return static_cast<double>(std::nearbyint(q));
}
#endif

// raw - n . (a, b, c) for the integers n that the fractional wrap of raw
// picks. The integers come from a wide division, because raw/edge in
// binary64 loses the fractional part once the edge passes the mantissa,
// and the result is evaluated with integerDot rather than through the
// fractional coordinates.
inline std::array<double, 3> fractionalWrap(double lx, double ly, double lz, double xy,
                                            double xz, double yz,
                                            const std::array<double, 3> &raw) {
  for (double v : raw) {
    if (!std::isfinite(v)) {
      throw RangeError("minimum-image displacement is not finite");
    }
  }
#if defined(__SIZEOF_FLOAT128__)
  using Wide = __float128;
#else
  using Wide = long double;
#endif
  const Wide sz = static_cast<Wide>(raw[2]) / static_cast<Wide>(lz);
  const Wide sy =
      (static_cast<Wide>(raw[1]) - sz * static_cast<Wide>(yz)) / static_cast<Wide>(ly);
  const Wide sx = (static_cast<Wide>(raw[0]) - sy * static_cast<Wide>(xy) -
                   sz * static_cast<Wide>(xz)) /
                  static_cast<Wide>(lx);
  const double n[3] = {roundCoefficient(sx), roundCoefficient(sy), roundCoefficient(sz)};
  const double ax[3] = {lx, xy, xz};
  const double ay[3] = {0.0, ly, yz};
  const double az[3] = {0.0, 0.0, lz};
  return {raw[0] - integerDot(n, ax), raw[1] - integerDot(n, ay),
          raw[2] - integerDot(n, az)};
}

} // namespace

// Whether candidate = raw - n . (a, b, c) for integers n below 2^52, to
// within 32 roundings of the magnitudes a binary64 evaluation of that
// difference goes through: raw, the candidate, every n_i times its cell
// row, and every cell row times the candidate's own fractional coordinate.
// The residual itself is carried error-free, so a candidate off the lattice
// by more than that, such as minimage 0.1.4's Euclidean image on a needle
// cell, is rejected. On success n holds the integers.
inline bool latticeCoefficients(double lx, double ly, double lz, double xy, double xz,
                                double yz, const std::array<double, 3> &raw,
                                const std::array<double, 3> &candidate,
                                double (&n)[3]) noexcept {
  double d[3];
  double e[3];
  for (int k = 0; k < 3; k++) {
    d[k] = raw[static_cast<std::size_t>(k)] - candidate[static_cast<std::size_t>(k)];
    e[k] = sumError(raw[static_cast<std::size_t>(k)], -candidate[static_cast<std::size_t>(k)],
                    d[k]);
    if (!std::isfinite(d[k])) {
      return false;
    }
  }
  n[2] = std::nearbyint(d[2] / lz);
  n[1] = std::nearbyint((d[1] - n[2] * yz) / ly);
  n[0] = std::nearbyint((d[0] - n[1] * xy - n[2] * xz) / lx);
  for (double v : n) {
    if (!(std::abs(v) < kIntegral)) {
      return false;
    }
  }
  const double tz = candidate[2] / lz;
  const double ty = (candidate[1] - tz * yz) / ly;
  const double tx = (candidate[0] - ty * xy - tz * xz) / lx;
  const double rows[3][3] = {{lx, xy, xz}, {0.0, ly, yz}, {0.0, 0.0, lz}};
  const double t[3] = {tx, ty, tz};
  constexpr double kEps = std::numeric_limits<double>::epsilon();
  for (int k = 0; k < 3; k++) {
    const double residual = (d[k] - integerDot(n, rows[k])) + e[k];
    double scale = std::abs(raw[static_cast<std::size_t>(k)]) +
                   std::abs(candidate[static_cast<std::size_t>(k)]);
    for (int i = 0; i < 3; i++) {
      scale += (std::abs(n[i]) + std::abs(t[i])) * std::abs(rows[k][i]);
    }
    const double tolerance = 32.0 * kEps * scale + std::numeric_limits<double>::min();
    if (!(std::abs(residual) <= tolerance)) {
      return false;
    }
  }
  return true;
}

inline bool latticeImage(double lx, double ly, double lz, double xy, double xz, double yz,
                         const std::array<double, 3> &raw,
                         const std::array<double, 3> &candidate) noexcept {
  double n[3];
  return latticeCoefficients(lx, ly, lz, xy, xz, yz, raw, candidate, n);
}

// Cartesian displacement from (xj, yj, zj) to (xi, yi, zi) on the
// recovered dump cell: raw is xi - xj and `wrapped` a lattice image of it,
// such as its fractional wrap or minimage's image. A candidate that is not
// a lattice image of raw is replaced by the fractional wrap of raw before
// the search, so the result is always the minimum image of raw.
SEAMS_INLINE_ATTR
inline std::array<double, 3>
euclideanIfShorter(double lx, double ly, double lz, double xy, double xz, double yz,
                   const std::array<double, 3> &raw, const std::array<double, 3> &wrapped) {
  for (double value : wrapped) {
    if (!std::isfinite(value)) {
      throw RangeError("minimum-image candidate is not finite");
    }
  }
  std::array<double, 3> start = wrapped;
  if (!latticeImage(lx, ly, lz, xy, xz, yz, raw, wrapped)) {
    start = fractionalWrap(lx, ly, lz, xy, xz, yz, raw);
    if (!latticeImage(lx, ly, lz, xy, xz, yz, raw, start)) {
      throw RangeError(
          "minimum-image wrap is not a lattice image of the displacement in binary64");
    }
  }
  const Vec3 w{start[0], start[1], start[2]};
  const double f2 = n2(w);
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
  if (!(f2 < kRange)) {
    throw RangeError(
        "minimum-image squared norm exceeds binary64 range");
  }
  const Cached &slot = cachedBasis(lx, ly, lz, xy, xz, yz);
  const Vec3 euc = closestDisplacement(slot.s, w, f2);
  return {euc.x, euc.y, euc.z};
}

// euclideanIfShorter from an image of raw computed outside this header,
// such as minimage's. An image that latticeImage accepts is re-evaluated
// as raw - n . (a, b, c) from its own integers n, the way the fractional
// wrap is, before the search: minimage 0.1.4 can return an image that is a
// few tens of roundings off the lattice, for example by dropping a tilt
// near 1e-14 of an edge, and the search would keep that error.
inline std::array<double, 3> euclideanFromImage(double lx, double ly, double lz, double xy,
                                                double xz, double yz,
                                                const std::array<double, 3> &raw,
                                                const std::array<double, 3> &image) {
  double n[3];
  bool finite = true;
  for (double value : image) {
    finite = finite && std::isfinite(value);
  }
  if (finite && latticeCoefficients(lx, ly, lz, xy, xz, yz, raw, image, n)) {
    const double ax[3] = {lx, xy, xz};
    const double ay[3] = {0.0, ly, yz};
    const double az[3] = {0.0, 0.0, lz};
    return euclideanIfShorter(lx, ly, lz, xy, xz, yz, raw,
                              {raw[0] - integerDot(n, ax), raw[1] - integerDot(n, ay),
                               raw[2] - integerDot(n, az)});
  }
  return euclideanIfShorter(lx, ly, lz, xy, xz, yz, raw, image);
}

} // namespace mic
} // namespace gen

#endif
