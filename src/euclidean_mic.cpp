//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

// The parts of the minimum-image search that rounding must not decide: the
// reduction of a cell, once per cell, and the last steps of an image that the
// binary64 slicer of euclidean_mic.hpp leaves open.
//
// Rounded vectors cannot carry a reduction. In a cell with edges of 1, 1e12
// and 1e12 the scalar product of the two long vectors rounds by more than the
// square of the short one, so thousands of multiples of the short vector can
// stay on a long one unseen. Here every vector is named by its integer
// coordinates in the cell, or is a displacement less such a vector. Its
// components are sums of a few products of doubles and are held without
// rounding, and the sign of a scalar product is that of a short sum of
// products of doubles. Rounded components settle a sign first; the exact sum
// is formed only when they lie within rounding of zero.

#include <euclidean_mic.hpp>
#include <exact_sum.hpp>
#include <rgsafemath.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace gen {
namespace mic {

namespace {

using seams::exact::Expansion;

// A vector with its components as exact sums, and as doubles in v.
struct ExactVec {
  Expansion e[3];
  Vec3 v;
};

// The lattice vector n . (a, b, c).
struct LatticeVec : ExactVec {
  double n[3] = {0.0, 0.0, 0.0};
};

// w + n . (a, b, c) for integers n below 2^52, whose products with a double
// are exact sums of two doubles.
void translate(const Vec3 (&cell)[3], Vec3 w, const double (&n)[3], ExactVec &out) {
  out.e[0].add(w.x);
  out.e[1].add(w.y);
  out.e[2].add(w.z);
  for (int i = 0; i < 3; i++) {
    if (n[i] != 0.0) {
      out.e[0].addProduct(n[i], cell[i].x);
      out.e[1].addProduct(n[i], cell[i].y);
      out.e[2].addProduct(n[i], cell[i].z);
    }
  }
  out.v = {out.e[0].value(), out.e[1].value(), out.e[2].value()};
}

LatticeVec latticeVec(const Vec3 (&cell)[3], const double (&n)[3]) {
  requireIntegral(n);
  LatticeVec r;
  for (int m = 0; m < 3; m++) {
    r.n[m] = n[m];
  }
  translate(cell, Vec3{}, n, r);
  return r;
}

// The sum within a hair of one rounding, and in lo what is left of it.
// Expansion::value is within eight, so one correction reaches the first.
double roundOnce(const Expansion &e, double &lo) {
  const double near = e.value();
  Expansion rest = e;
  rest.add(-near);
  const double hi = near + rest.value();
  rest = e;
  rest.add(-hi);
  lo = rest.value();
  return hi;
}

Vec3 roundOnce(const ExactVec &x) {
  double lo = 0.0;
  return {roundOnce(x.e[0], lo), roundOnce(x.e[1], lo), roundOnce(x.e[2], lo)};
}

// p . q from the rounded components, and how far that can be off. 32
// roundings of the terms cover the eight that each component may carry and
// those of the products and sums; 2^-1000 covers subnormal products. A sum
// that overflows compares false with everything, which leaves its sign to
// ProductTerms.
struct Rough {
  long double value;
  long double error;
};

Rough roughDot(Vec3 p, Vec3 q) {
  const long double x = static_cast<long double>(p.x) * q.x;
  const long double y = static_cast<long double>(p.y) * q.y;
  const long double z = static_cast<long double>(p.z) * q.z;
  return {x + y + z, 0x1p-48L * (std::abs(x) + std::abs(y) + std::abs(z)) + 0x1p-1000L};
}

// The products of doubles that a scalar product of exact vectors consists of.
class ProductTerms {
public:
  // factor * p . q, for a factor of one or two with either sign.
  void add(double factor, const ExactVec &p, const ExactVec &q) {
    for (int m = 0; m < 3; m++) {
      for (int i = 0; i < p.e[m].size(); i++) {
        for (int j = 0; j < q.e[m].size(); j++) {
          a_[n_] = factor * p.e[m].part(i);
          b_[n_] = q.e[m].part(j);
          n_++;
        }
      }
    }
  }

  int sign() const { return seams::exact::exactDotSign(a_, b_, n_); }

  // The sum rounded once.
  double value() const { return rgsafemath_repro_dot(a_, b_, n_); }

private:
  // A lattice vector has at most 6, 4 and 2 parts in x, y and z, and an image
  // one more in each. shortening() adds an image times a lattice vector, 68
  // products, and the square of a lattice vector, 56.
  static constexpr std::size_t kMost = 124;
  double a_[kMost];
  double b_[kMost];
  std::size_t n_ = 0;
};

// p . q / |q|^2 within 2^-41, or within 2^-47 of itself where it is above 64.
// Zero for a q without length.
double projection(const LatticeVec &p, const LatticeVec &q) {
  const double len2 = n2(q.v);
  if (!(len2 > 0.0)) {
    return 0.0;
  }
  const Rough d = roughDot(p.v, q.v);
  if (d.error <= 0x1p-42L * len2) {
    return static_cast<double>(d.value / len2);
  }
  ProductTerms terms;
  terms.add(1.0, p, q);
  return terms.value() / len2;
}

// 1 or -1 when x less that multiple of r is shorter than x, which is
// 2 |x . r| > |r|^2, and 0 when neither is.
double shortening(const ExactVec &x, const LatticeVec &r) {
  for (const double f : {1.0, -1.0}) {
    ProductTerms terms;
    terms.add(2.0 * f, x, r);
    terms.add(-1.0, r, r);
    if (terms.sign() > 0) {
      return f;
    }
  }
  return 0.0;
}

// The multiple of q to take off p: the whole number nearest to the projection
// of p on q, and zero only when neither p - q nor p + q is shorter than p.
double wholeMultiple(const LatticeVec &p, const LatticeVec &q) {
  const double t = projection(p, q);
  if (std::abs(t) > 0.5 + 0x1p-40) {
    return roundAway(t);
  }
  return std::abs(t) < 0.5 - 0x1p-40 ? 0.0 : shortening(p, q);
}

// Takes whole multiples of the three vectors off each other until no sum or
// difference of two of them is shorter than either. Each step lowers the exact
// length of a vector. A quotient near 2^52 takes two rounds, because the first
// is within 2^-47 of it.
//
// That leaves Selling's reduction a few steps, which a tolerance here would
// not: three vectors at 120 degrees can add up to one that is shorter than the
// tolerance, and Selling's reduction takes it off the others one at a time.
//
// False when the squared length of a vector is no normal double. No multiple of
// such a vector would come off the others here either.
bool reducePairs(const Vec3 (&cell)[3], LatticeVec (&v)[4]) {
  // The longer vector of a pair first. The other way round is for two lengths
  // that rounding puts in the wrong order.
  constexpr int kPairs[6][2] = {{1, 0}, {2, 1}, {2, 0}, {0, 1}, {1, 2}, {0, 2}};
  for (bool changed = true; changed;) {
    changed = false;
    for (int i = 1; i < 3; i++) {
      for (int j = i; j > 0 && n2(v[j].v) < n2(v[j - 1].v); j--) {
        std::swap(v[j], v[j - 1]);
      }
    }
    if (!(n2(v[0].v) >= std::numeric_limits<double>::min())) {
      return false;
    }
    for (const auto &[i, j] : kPairs) {
      const double q = wholeMultiple(v[i], v[j]);
      if (q != 0.0) {
        // A product past 2^53 rounds, and the difference is then past 2^52,
        // which latticeVec refuses.
        v[i] = latticeVec(cell, {v[i].n[0] - q * v[j].n[0], v[i].n[1] - q * v[j].n[1],
                                 v[i].n[2] - q * v[j].n[2]});
        changed = true;
      }
    }
  }
  return true;
}

int productSign(const LatticeVec &p, const LatticeVec &q, const Rough &d) {
  if (d.value > d.error) {
    return 1;
  }
  if (d.value < -d.error) {
    return -1;
  }
  ProductTerms terms;
  terms.add(1.0, p, q);
  return terms.sign();
}

// The two vectors of the superbasis with the largest positive product. False
// when no product is positive: the superbasis is obtuse.
bool acutePair(const LatticeVec (&v)[4], int &at, int &with) {
  at = -1;
  long double most = 0.0L;
  for (int i = 0; i < 3; i++) {
    for (int j = i + 1; j < 4; j++) {
      const Rough d = roughDot(v[i].v, v[j].v);
      if ((at < 0 || d.value > most) && productSign(v[i], v[j], d) > 0) {
        most = d.value;
        at = i;
        with = j;
      }
    }
  }
  return at >= 0;
}

// Selling's reduction. Each step turns one vector of an acute pair round and
// adds it to the two others, which lowers the sum of the four squared lengths
// by twice the product of the pair.
void makeObtuse(const Vec3 (&cell)[3], LatticeVec (&v)[4]) {
  int at = 0;
  int with = 0;
  while (acutePair(v, at, with)) {
    const double taken[3] = {v[at].n[0], v[at].n[1], v[at].n[2]};
    for (int k = 0; k < 4; k++) {
      if (k == at) {
        v[k] = latticeVec(cell, {-taken[0], -taken[1], -taken[2]});
      } else if (k != with) {
        v[k] = latticeVec(cell, {v[k].n[0] + taken[0], v[k].n[1] + taken[1],
                                 v[k].n[2] + taken[2]});
      }
    }
  }
}

// Writes the seven subset sums of an obtuse superbasis, which hold every
// relevant vector, and what the search precomputes from them. False when a
// length leaves the range of binary64.
bool fillRelevant(Obtuse &o, const Vec3 (&cell)[3], const LatticeVec (&v)[4]) {
  constexpr double kInf = std::numeric_limits<double>::infinity();
  constexpr double kEps = std::numeric_limits<double>::epsilon();
  o.maxRelN2 = 0.0;
  o.halfN2[7] = kInf;
  o.cut[7] = kInf;
  o.invNorm[7] = 1.0;
  for (int k = 0; k < 7; k++) {
    double n[3];
    for (int m = 0; m < 3; m++) {
      n[m] = k < 4 ? v[k].n[m] : v[0].n[m] + v[k - 3].n[m];
    }
    const LatticeVec r = latticeVec(cell, n);
    for (int m = 0; m < 3; m++) {
      o.rel[m][k] = roundOnce(r.e[m], o.relLo[m][k]);
      o.relCoef[m][k] = n[m];
    }
    const double len2 = n2({o.rel[0][k], o.rel[1][k], o.rel[2][k]});
    o.halfN2[k] = 0.5 * len2;
    if (!(std::isfinite(len2) && o.halfN2[k] >= std::numeric_limits<double>::min())) {
      return false;
    }
    o.maxRelN2 = std::max(o.maxRelN2, len2);
    constexpr double kMargin = 16.0 * kEps;
    o.cut[k] = o.halfN2[k] - kMargin * len2 - 0x1p-1000;
    o.slope[k] = kMargin * rgsafemath::sqrt_inline(len2);
    o.invNorm[k] = 1.0 / rgsafemath::sqrt_inline(len2);
  }
  if (!(o.maxRelN2 < std::numeric_limits<double>::max() / 64.0)) {
    return false;
  }
  for (int i = 0; i < 8; i++) {
    for (int j = 0; j < 8; j++) {
      const double left[3] = {o.rel[0][i], o.rel[1][i], o.rel[2][i]};
      const double right[3] = {o.rel[0][j], o.rel[1][j], o.rel[2][j]};
      o.gram[i][j] = rgsafemath::geometry::dot3(left, right);
    }
  }
  return true;
}

// Per-cell margins with which a wrap descent of at most three steps certifies
// the inside of the Voronoi cell from its final projections t[0..6].
void fillWrapMargins(Obtuse &o) {
  constexpr long double kEpsD = std::numeric_limits<double>::epsilon();
  constexpr long double kEpsL = std::numeric_limits<long double>::epsilon();
  long double relTail[7]{};
  long double relErrInf[7]{};
  long double relL1[7]{};
  long double relInf[7]{};
  long double maxLo1 = 0.0L;
  long double maxTail = 0.0L;
  for (int k = 0; k < 7; k++) {
    long double loInf = 0.0L;
    long double loL1 = 0.0L;
    long double rInf = 0.0L;
    long double l1 = 0.0L;
    for (int m = 0; m < 3; m++) {
      const long double rm = std::abs(static_cast<long double>(o.rel[m][k]));
      const long double lm = std::abs(static_cast<long double>(o.relLo[m][k]));
      rInf = std::max(rInf, rm);
      loInf = std::max(loInf, lm);
      loL1 += lm;
      l1 += rm + lm;
    }
    // rel is one rounding off its vector and relLo eight off the rest.
    relTail[k] = 4.0L * kEpsD * kEpsD * l1 + 0x1p-1000L;
    maxTail = std::max(maxTail, relTail[k]);
    relInf[k] = rInf;
    relL1[k] = l1;
    relErrInf[k] = loInf + relTail[k];
    maxLo1 = std::max(maxLo1, loL1 + 3.0L * relTail[k]);
  }
  o.maxRelLo1 = std::isfinite(static_cast<double>(maxLo1))
                    ? static_cast<double>(maxLo1)
                    : std::numeric_limits<double>::infinity();
  const long double resScaled = 32.0L * maxLo1 + 0x1p55L * maxTail;
  o.tRes = std::isfinite(static_cast<double>(resScaled))
               ? static_cast<double>(resScaled)
               : std::numeric_limits<double>::infinity();
  for (int k = 0; k < 7; k++) {
    long double maxG = 0.0L;
    long double maxGErr = 0.0L;
    long double exactSelf = 0.0L;
    long double absSelf = 0.0L;
    for (int a = 0; a < 7; a++) {
      long double exactG = 0.0L;
      long double absG = 0.0L;
      for (int m = 0; m < 3; m++) {
        const long double ra =
            static_cast<long double>(o.rel[m][a]) + static_cast<long double>(o.relLo[m][a]);
        const long double rk =
            static_cast<long double>(o.rel[m][k]) + static_cast<long double>(o.relLo[m][k]);
        exactG += ra * rk;
        absG += std::abs(ra * rk);
      }
      if (a == k) {
        exactSelf = exactG;
        absSelf = absG;
      }
      const long double gErr =
          std::abs(static_cast<long double>(o.gram[a][k]) - exactG) +
          16.0L * kEpsL * absG + relL1[a] * relTail[k] + relL1[k] * relTail[a] +
          relTail[a] * relTail[k];
      maxGErr = std::max(maxGErr, gErr);
      maxG = std::max(maxG, std::abs(static_cast<long double>(o.gram[a][k])));
    }
    const long double halfExact =
        0.5L * exactSelf -
        (relL1[k] * relTail[k] + 0.5L * relTail[k] * relTail[k] + 8.0L * kEpsL * absSelf);
    const long double baseCut = std::min(static_cast<long double>(o.cut[k]), halfExact);
    const long double slope = 2.0L * (8.0L * kEpsD * relInf[k] + relErrInf[k]);
    const long double cst = 2.0L * (3.0L * maxGErr + 8.0L * kEpsD * maxG) + 0x1p-1000L;
    const double tc = static_cast<double>(baseCut - cst);
    const double ts = static_cast<double>(slope);
    if (std::isfinite(tc) && std::isfinite(ts)) {
      o.tCut[k] = tc;
      o.tSlope[k] = ts;
    } else {
      o.tCut[k] = -1.0;
      o.tSlope[k] = 0.0;
    }
  }
  o.tCut[7] = std::numeric_limits<double>::infinity();
  o.tSlope[7] = 0.0;
}

// The Smith ball. Half the shortest relevant vector is its radius: every
// shortest lattice vector is relevant. rel + relLo is that vector within about
// eps^2, and the factors below sit far above that error and far below a
// geometric margin.
void fillSmithBall(Obtuse &o) {
  o.invX = 1.0 / o.cellX[0];
  o.invY = 1.0 / o.cellY[1];
  o.invZ = 1.0 / o.cellZ[2];
  if (!(std::isfinite(o.invX) && std::isfinite(o.invY) && std::isfinite(o.invZ))) {
    return;
  }
  double minLower = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 7; k++) {
    const double x = o.rel[0][k];
    const double y = o.rel[1][k];
    const double z = o.rel[2][k];
    const double lo1 =
        std::abs(o.relLo[0][k]) + std::abs(o.relLo[1][k]) + std::abs(o.relLo[2][k]);
    const double scale = std::abs(x) + std::abs(y) + std::abs(z) + lo1;
    const double lower =
        rgsafemath::sqrt_inline(n2({x, y, z})) * (1.0 - 0x1p-40) - lo1 - scale * 0x1p-80 - 0x1p-900;
    minLower = std::min(minLower, lower);
  }
  if (!(minLower > 0.0)) {
    return;
  }
  const double radius = 0.5 * minLower;
  o.smithLim2 = radius * radius * (1.0 - 0x1p-40);
  const double lzAbs = std::abs(o.cellZ[2]);
  o.smithZ0 = kSmithTol * lzAbs;
  o.smithZ1 = (1.0 - kSmithTol) * lzAbs;
}

// The basis for Babai rounding: the shortest relevant vector, the shortest of
// the others, and the shortest that is not their sum or difference. The seven
// subset sums are shortest members of the seven classes of the lattice modulo
// its double, so these three are as short as the successive minima, and
// |b_0| |b_1| |b_2| <= sqrt(2) |det| whatever the cell (Minkowski's second
// theorem with Hermite's constant). The inverse is then well conditioned. A
// triple of the superbasis itself can be flat: all four of its vectors may be
// long while a sum of two of them is short.
bool fillBabai(Obtuse &o) {
  // Classes modulo twice the lattice, one bit for each of b_0, b_1 and b_2.
  static constexpr unsigned kClass[7] = {1, 2, 4, 7, 3, 5, 6};
  const auto shortest = [&o](unsigned notA, unsigned notB, unsigned notC) {
    int at = -1;
    for (int k = 0; k < 7; k++) {
      const unsigned c = kClass[k];
      if (c != notA && c != notB && c != notC && (at < 0 || o.halfN2[k] < o.halfN2[at])) {
        at = k;
      }
    }
    return at;
  };
  int at[3];
  at[0] = shortest(0, 0, 0);
  at[1] = shortest(kClass[at[0]], 0, 0);
  at[2] = shortest(kClass[at[0]], kClass[at[1]], kClass[at[0]] ^ kClass[at[1]]);
  std::sort(at, at + 3);
  for (int k = 0; k < 3; k++) {
    o.babaiAt[k] = at[k];
    o.babaiVec[k] = {o.rel[0][at[k]], o.rel[1][at[k]], o.rel[2][at[k]]};
    o.babaiMax[k] = maxAbs(o.babaiVec[k]);
  }
  // The inverse is that of the vectors times a power of two each, which brings
  // their largest component to between one and two. The products of three
  // lengths would leave the range of a long double that is no wider than double.
  double scale[3];
  long double b[3][3];
  for (int k = 0; k < 3; k++) {
    scale[k] = rgsafemath::ldexp_inline(1.0, 1 - rgsafemath::frexp_exponent_inline(o.babaiMax[k]));
    b[k][0] = static_cast<long double>(scale[k]) * o.babaiVec[k].x;
    b[k][1] = static_cast<long double>(scale[k]) * o.babaiVec[k].y;
    b[k][2] = static_cast<long double>(scale[k]) * o.babaiVec[k].z;
  }
  const long double ax = b[0][0], ay = b[0][1], az = b[0][2];
  const long double bx = b[1][0], by = b[1][1], bz = b[1][2];
  const long double cx = b[2][0], cy = b[2][1], cz = b[2][2];
  // Coefficient k of a vector y is sum_i inv[i][k] y_i.
  const long double cof[3][3] = {
      {by * cz - bz * cy, az * cy - ay * cz, ay * bz - az * by},
      {bz * cx - bx * cz, ax * cz - az * cx, az * bx - ax * bz},
      {bx * cy - by * cx, ay * cx - ax * cy, ax * by - ay * bx}};
  const long double det = ax * cof[0][0] + ay * cof[1][0] + az * cof[2][0];
  o.maxInvN2 = 0.0;
  for (int k = 0; k < 3; k++) {
    for (int i = 0; i < 3; i++) {
      o.inv[i][k] = static_cast<double>(cof[i][k] / det * scale[k]);
    }
    const double rowN2 = n2({o.inv[0][k], o.inv[1][k], o.inv[2][k]});
    if (!(std::isfinite(rowN2) && rowN2 > 0.0)) {
      return false;
    }
    o.maxInvN2 = std::max(o.maxInvN2, rowN2);
  }
  return true;
}

// Chooses the way a pair of this cell is searched, by speed alone.
void choosePath(Obtuse &o, const Vec3 (&cell)[3]) {
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
  const Vec3 &a = cell[0];
  const Vec3 &b = cell[1];
  const Vec3 &c = cell[2];
  if (!(std::max({n2(a), n2(b), n2(c)}) < kRange)) {
    return;
  }
  // Scale-invariant wrap-path gate: directly probe 0.375 * each cell edge and
  // 0.375 * the four antipodal cell corners with descendFast. Compact cells and
  // arbitrarily long near-orthogonal slabs settle in 0-3 steps; skewed cells
  // where wrap points routinely hit the step cap go straight to Babai.
  bool fits = true;
  for (int j = 0; j < 3 && fits; j++) {
    Vec3 probe = {0.375 * cell[j].x, 0.375 * cell[j].y, 0.375 * cell[j].z};
    fits = descendFast(o, probe, kFractionalSteps) < kFractionalSteps;
  }
  if (fits) {
    const Vec3 corners[4] = {
        {0.375 * (a.x + b.x + c.x), 0.375 * (a.y + b.y + c.y), 0.375 * (a.z + b.z + c.z)},
        {0.375 * (a.x + b.x - c.x), 0.375 * (a.y + b.y - c.y), 0.375 * (a.z + b.z - c.z)},
        {0.375 * (a.x - b.x + c.x), 0.375 * (a.y - b.y + c.y), 0.375 * (a.z - b.z + c.z)},
        {0.375 * (a.x - b.x - c.x), 0.375 * (a.y - b.y - c.y), 0.375 * (a.z - b.z - c.z)},
    };
    int cornerHits = 0;
    for (Vec3 probe : corners) {
      if (descendFast(o, probe, kFractionalSteps) >= kFractionalSteps) {
        cornerHits++;
      }
    }
    fits = cornerHits <= 1;
  }
  o.fractional = fits;
  // A fractional wrap is at most half the summed edge lengths long. When
  // the shortest superbasis vector is below 1/16 of that, wrap images
  // cancel below |w| / 16 often enough that the descent records its steps
  // on the way down rather than running again.
  double shortest = 2.0 * o.halfN2[0];
  for (int k = 1; k < 4; k++) {
    shortest = std::min(shortest, 2.0 * o.halfN2[k]);
  }
  const double la = rgsafemath::sqrt_inline(n2(a));
  const double lb = rgsafemath::sqrt_inline(n2(b));
  const double lc = rgsafemath::sqrt_inline(n2(c));
  const double edges = la + lb + lc;
  // Only a fractional cell records. A cell that already failed the wrap
  // probes (skew-both) stays on Babai; recordWrap must not steal that path.
  o.recordWrap = o.fractional && 1024.0 * shortest < edges * edges;
  const double mx = std::max(la, std::max(lb, lc));
  const double mn = std::min(la, std::min(lb, lc));
  // Aspect under 10: the inline residual test is paid back by the compact
  // near-lattice pool. Needle cells (aspect-5 tilt, long skew) skip it.
  // Aspect under 40. The residual test rejects a random wrap on the first
  // axis, so the Smith call is not on that path, and the wider band covers
  // the moderate skew cells whose near-lattice images otherwise descend first.
  o.smithHot = o.fractional && !o.recordWrap && o.smithLim2 > 0.0 && mn > 0.0 &&
               mx < 40.0 * mn;
}

// The search tables of a cell with this obtuse superbasis. ok stays false when
// the square of a length leaves the range of binary64.
Obtuse finish(const Vec3 (&cell)[3], const LatticeVec (&v)[4]) {
  Obtuse o;
  for (int k = 0; k < 3; k++) {
    const double edge = n2(cell[k]);
    if (!(std::isfinite(edge) && edge >= std::numeric_limits<double>::min())) {
      return o;
    }
    o.cellX[k] = cell[k].x;
    o.cellY[k] = cell[k].y;
    o.cellZ[k] = cell[k].z;
    o.cellMax[k] = maxAbs(cell[k]);
    o.splitX[k] = rgsafemath::split_inline(cell[k].x);
    o.splitY[k] = rgsafemath::split_inline(cell[k].y);
    o.splitZ[k] = rgsafemath::split_inline(cell[k].z);
  }
  if (!fillRelevant(o, cell, v) || !fillBabai(o)) {
    return o;
  }
  fillWrapMargins(o);
  fillSmithBall(o);
  o.ok = true;
  choosePath(o, cell);
  return o;
}

} // namespace

Obtuse obtuseSuperbasis(Vec3 a, Vec3 b, Vec3 c) {
  const Vec3 cell[3] = {a, b, c};
  LatticeVec v[4] = {latticeVec(cell, {1.0, 0.0, 0.0}), latticeVec(cell, {0.0, 1.0, 0.0}),
                     latticeVec(cell, {0.0, 0.0, 1.0}), latticeVec(cell, {-1.0, -1.0, -1.0})};
  // A needle whose long edge is 2^52 short edges cannot name that edge
  // with a binary64 coefficient.
  double longest = 0.0;
  double shortest = std::numeric_limits<double>::infinity();
  for (const LatticeVec &k : v) {
    const double len2 = n2(k.v);
    if (!std::isfinite(len2)) {
      throw RangeError("minimum-image cell exceeds binary64 range");
    }
    const double len = rgsafemath::sqrt_inline(len2);
    longest = std::max(longest, len);
    if (len > 0.0 && len < shortest) {
      shortest = len;
    }
  }
  if (!(shortest < std::numeric_limits<double>::infinity()) ||
      longest >= shortest * kIntegral) {
    throw RangeError(
        "minimum-image lattice coefficient exceeds binary64 integer precision");
  }
  if (a.x == 0.0 || b.y == 0.0 || c.z == 0.0) {
    return {};
  }
  int at = 0;
  int with = 0;
  if (acutePair(v, at, with)) {
    if (!reducePairs(cell, v)) {
      return {};
    }
    v[3] = latticeVec(cell, {-(v[0].n[0] + v[1].n[0] + v[2].n[0]),
                             -(v[0].n[1] + v[1].n[1] + v[2].n[1]),
                             -(v[0].n[2] + v[1].n[2] + v[2].n[2])});
    makeObtuse(cell, v);
  }
  return finish(cell, v);
}

Vec3 exactImage(const Obtuse &s, Vec3 w, const double n[3]) {
  const Vec3 cell[3] = {{s.cellX[0], s.cellY[0], s.cellZ[0]},
                        {s.cellX[1], s.cellY[1], s.cellZ[1]},
                        {s.cellX[2], s.cellY[2], s.cellZ[2]}};
  ExactVec x;
  translate(cell, w, {-n[0], -n[1], -n[2]}, x);
  return roundOnce(x);
}

Vec3 refine(const Obtuse &s, Vec3 w, double n[3]) {
  constexpr double kRange = std::numeric_limits<double>::max() / 16.0;
  const Vec3 cell[3] = {{s.cellX[0], s.cellY[0], s.cellZ[0]},
                        {s.cellX[1], s.cellY[1], s.cellZ[1]},
                        {s.cellX[2], s.cellY[2], s.cellZ[2]}};
  for (;;) {
    requireIntegral(n);
    ExactVec x;
    translate(cell, w, {-n[0], -n[1], -n[2]}, x);
    if (!(n2(x.v) < kRange && s.maxRelN2 < kRange)) {
      throw RangeError("minimum-image slicer projection exceeds binary64 range");
    }
    // The vector with the largest gain |x . r| - |r|^2 / 2 among those whose
    // exact gain is positive. None is left at a nearest image.
    int at = -1;
    double sign = 0.0;
    long double most = 0.0L;
    for (int k = 0; k < 7; k++) {
      const Rough p = roughDot(x.v, {s.rel[0][k], s.rel[1][k], s.rel[2][k]});
      const long double gain = std::abs(p.value) - s.halfN2[k];
      const long double error = p.error + 0x1p-48L * s.halfN2[k];
      if (gain < -error || (at >= 0 && gain <= most)) {
        continue;
      }
      // A gain above its error leaves no doubt about the sign of x . r.
      const double f =
          gain > error
              ? (p.value > 0.0L ? 1.0 : -1.0)
              : shortening(x, latticeVec(cell, {s.relCoef[0][k], s.relCoef[1][k], s.relCoef[2][k]}));
      if (f != 0.0) {
        most = gain;
        at = k;
        sign = f;
      }
    }
    if (at < 0) {
      return roundOnce(x);
    }
    for (int m = 0; m < 3; m++) {
      n[m] += sign * s.relCoef[m][at];
    }
  }
}

} // namespace mic
} // namespace gen
