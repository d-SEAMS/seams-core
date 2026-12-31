//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

// Ring sums of length 3 to 6 on a dense crystal graph. The neighbour join is
// the reference. This path is used when the atom count is above 128 and at
// most kDenseCrystalMaxAtoms, the largest degree is at least 80, and the
// longest ring is 6, and only when no bond is also a gap. Only the high-by-high
// slice of the 2-slice split is exact. The other slices, the hexagon tensor
// and the small pentagon products are rounded doubles, whose last bits depend
// on the processor.

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <compiler_compat.hpp>
#include <rgsafemath.hpp>
#include <ring_arithmetic.hpp>
#include <ring_count.hpp>

#include <rgsafemath_lanes.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace seams::dense {
namespace {

// The product of `terms` columns of `left` and rows of `right`, both stored by
// rows. With `turned`, `left` is stored by columns.
void multiply(bool turned, const double *left, std::size_t leftStep, const double *right,
              std::size_t rightStep, std::size_t rows, std::size_t cols, std::size_t terms,
              double *out, std::size_t outStep) {
  // The kernel stores matrices by columns, so the factors trade places.
  rgsafemath::gemm_plain(false, turned, cols, rows, terms, 1.0, right, rightStep, left, leftStep,
                         0.0, out, outStep);
}

// Atoms with their weights. close() fills up to a multiple of eight with
// weights of zero.
struct Picked {
  int n = 0;
  int at[kDenseCrystalMaxAtoms + 8];
  double weight[kDenseCrystalMaxAtoms + 8];
  void add(int atom, double w) {
    at[n] = atom;
    weight[n] = w;
    ++n;
  }
  void close() {
    for (int k = n; k % 8 != 0; ++k) {
      at[k] = 0;
      weight[k] = 0.0;
    }
  }
};

constexpr int kCornerBlocks = (kDenseCrystalMaxAtoms + 7) / 8;

// Sums over the bonds between three groups of atoms.
struct Corners {
  double pq, qr, rp;
  double throughP, throughQ, throughR;
  double triangle;
};

// High and low words of an array.
struct Paired {
  const double *hi;
  const double *lo;
};

// Atoms and weights, n of them with the filling.
struct Row {
  const int *at;
  const double *weight;
  int n;
};

struct SquareSums {
  rgsafemath::EftPair all, closed, fourth;
};
struct WalkSums {
  rgsafemath::EftPair all, closed;
};
struct HouseSums {
  rgsafemath::EftPair roof, open, closed;
};

struct CornerRows {
  std::vector<double> fromP, fromQ;
  std::vector<double> pq, pr, qp, qr, rp, rq, triangle, around;
};

} // namespace
} // namespace seams::dense

#define RGSAFEMATH_LANES_EACH "ring_count_dense_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

namespace {

using seams::dense::Paired;
using seams::dense::Row;

void fold(const std::vector<double> *parts, int count, std::size_t n, double *hi, double *lo) {
  RGSAFEMATH_LANES_PICK(seams::dense, fold(parts, count, n, hi, lo))
}
void splitAt(const double *x, std::size_t n, double unit, double *hi, double *lo) {
  RGSAFEMATH_LANES_PICK(seams::dense, split(x, n, unit, hi, lo))
}
void splitScaled(double scale, const double *x, const int *at, std::size_t n, double unit,
                 double *hi, double *lo){
    RGSAFEMATH_LANES_PICK(seams::dense,
                          splitScaled(scale, x, at, n, unit, hi, lo))} rgsafemath::EftPair
    contract(const Paired &x, const double *y, std::size_t n){
        RGSAFEMATH_LANES_PICK(seams::dense, contract(x, y, n))} seams::dense::SquareSums
    squareSums(const Paired &b, const double *d, const double *a, std::size_t n, double *hi,
               double *lo){
        RGSAFEMATH_LANES_PICK(seams::dense, squareSums(b, d, a, n, hi, lo))} seams::dense::WalkSums
    walkSums(const Paired &b, const Paired &c, const double *d, std::size_t n, double *hi,
             double *lo){
        RGSAFEMATH_LANES_PICK(seams::dense, walkSums(b, c, d, n, hi, lo))} rgsafemath::EftPair
    along(const Paired &x, const Paired &y, const Row &row){
        RGSAFEMATH_LANES_PICK(seams::dense, along(x, y, row))} seams::dense::HouseSums
    houseSums(const Paired &b, const Paired &x, const Paired &y, const double *d, const Row &row){
        RGSAFEMATH_LANES_PICK(seams::dense, houseSums(b, x, y, d, row))} rgsafemath::EftPair
    squaredBonds(const double *a, const Row &row){
        RGSAFEMATH_LANES_PICK(seams::dense, squaredBonds(a, row))} rgsafemath::EftPair
    pairs(const double *weight, const double *bonds, const double *paths, int n, std::size_t wide){
        RGSAFEMATH_LANES_PICK(seams::dense,
                              pairs(weight, bonds, paths, n, wide))} rgsafemath::EftPair
    pairsTwofold(const Paired &weight, const double *bonds, int n, std::size_t wide){
        RGSAFEMATH_LANES_PICK(seams::dense,
                              pairsTwofold(weight, bonds, n, wide))} rgsafemath::EftPair
    openTriples(const double *x, const double *y, const double *p, const double *q, const double *r,
                std::size_t stride, std::size_t first, std::size_t n) {
  RGSAFEMATH_LANES_PICK(seams::dense, openTriples(x, y, p, q, r, stride, first, n))
}
void openRow(double scale, const double *x, const double *y, const double *z, std::size_t n,
             double *to) {
  RGSAFEMATH_LANES_PICK(seams::dense, openRow(scale, x, y, z, n, to))
}

double bilinear(const double *matrix, std::size_t stride, const seams::dense::Picked &left,
                const seams::dense::Picked &right, double *row){
    RGSAFEMATH_LANES_PICK(seams::dense, bilinear(matrix, stride, left, right, row))}

seams::dense::Corners corners(const double *matrix, std::size_t stride,
                              const seams::dense::Picked &p, const seams::dense::Picked &q,
                              const seams::dense::Picked &r, seams::dense::CornerRows &rows) {
  RGSAFEMATH_LANES_PICK(seams::dense, corners(matrix, stride, p, q, r, rows))
}

using seams::rings::DD;
using seams::rings::ddAdd;
using seams::rings::ddMul;
using seams::rings::twoProd;
using seams::rings::twoSum;
using seams::rings::ddDiv;
using seams::rings::ddSub;

inline DD h23Term(double t0v, double t2v, double t4v, double sum02, double sum24, double sum40,
                  double s2term, double s4term, double s0term, double tri024, double a13,
                  double a35, double a51) {
  DD val = ddMul(twoProd(t0v, t2v), t4v);
  val = ddSub(val, twoProd(sum02, t4v));
  val = ddSub(val, twoProd(sum24, t0v));
  val = ddSub(val, twoProd(sum40, t2v));
  val = ddAdd(val, s2term);
  val = ddAdd(val, s4term);
  val = ddAdd(val, s0term);
  val = ddAdd(val, -tri024);
  DD coef{0.0, 0.0};
  if (a51 != 0.0) {
    const DD pairSum = ddAdd(ddAdd(twoProd(a13, a35), twoProd(a35, a51)), twoProd(a51, a13));
    const DD triple = ddMul(twoProd(a13, a35), a51);
    coef = ddMul(ddSub(pairSum, triple), 3.0);
  } else {
    coef = ddMul(twoProd(a13, a35), 3.0);
  }
  return ddMul(coef, val);
}

constexpr std::size_t filled(std::size_t n) { return (n + 7) & ~std::size_t{7}; }

// Split matrix entries into 21-bit hi + 32-bit lo so hi*hi sums up to 2048 terms
// are exact in double.
void splitMatrix21(const std::vector<double> &M, std::vector<double> &hi, std::vector<double> &lo) {
  double largest = 0.0;
  for (const double v : M) {
    largest = std::max(largest, std::fabs(v));
  }
  const double unit =
      largest == 0.0
          ? 1.0
          : rgsafemath::ldexp_inline(1.0, rgsafemath::frexp_exponent_inline(largest) + 31);
  splitAt(M.data(), M.size(), unit, hi.data(), lo.data());
}

// A square matrix in high and low words, filled up to a multiple of eight.
struct Matrix {
  std::vector<double> hi, lo;
  explicit Matrix(std::size_t size) : hi(size, 0.0), lo(size, 0.0) {}
  Paired words(std::size_t from = 0) const { return {hi.data() + from, lo.data() + from}; }
};

// The product of two n x n matrices. The low words of a factor are optional.
Matrix product(int n, const std::vector<double> &aHi, const std::vector<double> *aLo,
               const std::vector<double> &bHi, const std::vector<double> *bLo) {
  const std::size_t size = aHi.size();
  std::vector<double> a0(size), a1(size), b0(size), b1(size);
  splitMatrix21(aHi, a0, a1);
  splitMatrix21(bHi, b0, b1);
  std::vector<double> parts[6];
  int count = 0;
  const auto add = [&](const std::vector<double> &x, const std::vector<double> &y) {
    parts[count].assign(size, 0.0);
    const auto step = static_cast<std::size_t>(n);
    seams::dense::multiply(false, x.data(), step, y.data(), step, step, step, step,
                           parts[count].data(), step);
    ++count;
  };
  add(a0, b0);
  add(a0, b1);
  add(a1, b0);
  add(a1, b1);
  if (bLo != nullptr) {
    add(aHi, *bLo);
  }
  if (aLo != nullptr) {
    add(*aLo, bHi);
  }
  Matrix out(size);
  fold(parts, count, size, out.hi.data(), out.lo.data());
  return out;
}

// The even and odd corners of a hexagon with corners v1, v3 and v5 in the
// bipartite expansion: pairwise terms and the triangle, over all three.
DD evenOdd(int n, const std::vector<std::vector<int>> &nbr, const double *A, const double *G,
           const std::uint64_t *aMask, const std::uint64_t *gnMask) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  const std::size_t words = (nSz + 63) / 64;
  constexpr std::size_t kWords = (kDenseCrystalMaxAtoms + 63) / 64;
  // For each pair of corners: the atoms next to both and their products.
  struct Pair {
    std::uint64_t set[kWords];
    double product[kDenseCrystalMaxAtoms];
  };
  Pair base0, base2, base4;
  const auto join = [words](Pair &out, const std::uint64_t *one, const std::uint64_t *two,
                            const double *x, const double *y) {
    for (std::size_t w = 0; w < words; ++w) {
      out.set[w] = one[w] & two[w];
      for (std::uint64_t m = out.set[w]; m != 0; m &= m - 1) {
        const std::size_t u = 64 * w + static_cast<std::size_t>(std::countr_zero(m));
        out.product[u] = x[u] * y[u];
      }
    }
  };
  // The atoms of a pair that the third corner sees too. Returns their total weight.
  const auto pick = [words](const Pair &from, const std::uint64_t *third, const double *z,
                            seams::dense::Picked &out) {
    out.n = 0;
    double sum = 0.0;
    for (std::size_t w = 0; w < words; ++w) {
      for (std::uint64_t m = from.set[w] & third[w]; m != 0; m &= m - 1) {
        const std::size_t u = 64 * w + static_cast<std::size_t>(std::countr_zero(m));
        const double weight = from.product[u] * z[u];
        out.add(static_cast<int>(u), weight);
        sum += weight;
      }
    }
    out.close();
    return sum;
  };
  seams::dense::Picked s0, s2, s4;
  seams::dense::CornerRows rows;
  rows.fromP.resize(nSz * 64);
  rows.fromQ.resize(nSz * 64);
  for (std::vector<double> *sums :
       {&rows.pq, &rows.pr, &rows.qp, &rows.qr, &rows.rp, &rows.rq, &rows.triangle, &rows.around}) {
    sums->resize(nSz + 8);
  }
  DD total{0.0, 0.0};
  for (int v3 = 0; v3 < n; ++v3) {
    const auto &nb3 = nbr[static_cast<std::size_t>(v3)];
    const std::size_t at3 = static_cast<std::size_t>(v3);
    const double *G3 = G + at3 * nSz;
    const double *A3 = A + at3 * nSz;
    for (std::size_t i1 = 0; i1 < nb3.size(); ++i1) {
      const int v1 = nb3[i1];
      const std::size_t at1 = static_cast<std::size_t>(v1);
      const double a13 = A3[at1];
      const double *G1 = G + at1 * nSz;
      const double *A1 = A + at1 * nSz;
      join(base0, gnMask + at3 * words, aMask + at1 * words, G3, A1);
      join(base2, aMask + at1 * words, aMask + at3 * words, A1, A3);
      join(base4, gnMask + at1 * words, aMask + at3 * words, G1, A3);
      for (std::size_t i5 = i1 + 1; i5 < nb3.size(); ++i5) {
        const std::size_t at5 = static_cast<std::size_t>(nb3[i5]);
        const double a51 = A1[at5];
        if (a51 != 0.0 && v3 > v1) {
          continue;
        }
        const std::uint64_t *g5 = gnMask + at5 * words;
        const std::uint64_t *a5 = aMask + at5 * words;
        std::uint64_t any0 = 0, any2 = 0, any4 = 0;
        for (std::size_t w = 0; w < words; ++w) {
          any0 |= base0.set[w] & a5[w];
          any2 |= base2.set[w] & g5[w];
          any4 |= base4.set[w] & a5[w];
        }
        if (!any0 || !any2 || !any4) {
          continue;
        }
        const double t0 = pick(base0, a5, A + at5 * nSz, s0);
        const double t2 = pick(base2, g5, G + at5 * nSz, s2);
        const double t4 = pick(base4, a5, A + at5 * nSz, s4);
        const std::size_t wide = static_cast<std::size_t>((s4.n + 7) & ~7);
        rows.fromP.resize(std::max(rows.fromP.size(), static_cast<std::size_t>(s0.n) * wide));
        rows.fromQ.resize(std::max(rows.fromQ.size(), static_cast<std::size_t>(s2.n) * wide));
        const seams::dense::Corners sums = corners(A, nSz, s0, s2, s4, rows);
        total =
            ddAdd(total, h23Term(t0, t2, t4, sums.pq, sums.qr, sums.rp, sums.throughQ,
                                 sums.throughR, sums.throughP, sums.triangle, a13, A3[at5], a51));
      }
    }
  }
  return total;
}

} // namespace

bool denseCrystalRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                            const std::vector<double> &wcol, int maxRing,
                            std::vector<double> &out) {
  if (n < 3 || n > kDenseCrystalMaxAtoms || maxRing != 6 || static_cast<int>(out.size()) < 7) {
    return false;
  }
  const std::size_t nSz = static_cast<std::size_t>(n);
  const std::size_t nn = nSz * nSz;
  const std::size_t size = filled(nn);
  std::vector<double> A(size, 0.0);
  std::vector<std::vector<int>> nbr(nSz);
  for (int i = 0; i < n; ++i) {
    const int b0 = off[static_cast<std::size_t>(i)];
    const int b1 = off[static_cast<std::size_t>(i) + 1];
    nbr[static_cast<std::size_t>(i)].reserve(static_cast<std::size_t>(b1 - b0));
    for (int e = b0; e < b1; ++e) {
      const int j = col[static_cast<std::size_t>(e)];
      const double w = wcol[static_cast<std::size_t>(e)];
      if (w != 0.0 && i != j) {
        A[static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(j)] = w;
        nbr[static_cast<std::size_t>(i)].push_back(j);
      }
    }
  }
  auto at = [&](int i, int j) -> double {
    return A[static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(j)];
  };

  // Compute gap matrix G and verify A*G == 0 (no neighbor carries a nonzero gap).
  std::vector<int> dist(nSz, -1);
  std::vector<int> bfs(nSz);
  std::vector<int> seen(nSz, 0);
  int mark = 0;
  std::vector<double> G(nn, 0.0);
  std::vector<std::vector<int>> gnbr(nSz);
  for (int i = 0; i < n; ++i) {
    ++mark;
    int head = 0;
    int tail = 0;
    seen[static_cast<std::size_t>(i)] = mark;
    dist[static_cast<std::size_t>(i)] = 0;
    bfs[static_cast<std::size_t>(tail++)] = i;
    while (head < tail) {
      const int u = bfs[static_cast<std::size_t>(head++)];
      if (dist[static_cast<std::size_t>(u)] == 3) {
        continue;
      }
      for (const int v : nbr[static_cast<std::size_t>(u)]) {
        if (seen[static_cast<std::size_t>(v)] == mark) {
          continue;
        }
        seen[static_cast<std::size_t>(v)] = mark;
        dist[static_cast<std::size_t>(v)] = dist[static_cast<std::size_t>(u)] + 1;
        bfs[static_cast<std::size_t>(tail++)] = v;
      }
    }
    for (int t = 0; t < tail; ++t) {
      const int j = bfs[static_cast<std::size_t>(t)];
      if (j <= i) {
        continue;
      }
      const int dij = dist[static_cast<std::size_t>(j)];
      if (dij <= 0 || dij > 3) {
        continue;
      }
      double open = 1.0 - at(i, j);
      if (open == 0.0) {
        continue;
      }
      for (const int k : nbr[static_cast<std::size_t>(j)]) {
        const double bik = at(i, k);
        if (bik == 0.0) {
          continue;
        }
        open *= 1.0 - bik * at(j, k);
        if (open == 0.0) {
          break;
        }
      }
      if (open == 0.0) {
        continue;
      }
      if (at(i, j) != 0.0) {
        return false;
      }
      G[static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(j)] = open;
      G[static_cast<std::size_t>(j) * nSz + static_cast<std::size_t>(i)] = open;
      gnbr[static_cast<std::size_t>(i)].push_back(j);
      gnbr[static_cast<std::size_t>(j)].push_back(i);
    }
    for (int t = 0; t < tail; ++t) {
      dist[static_cast<std::size_t>(bfs[static_cast<std::size_t>(t)])] = -1;
    }
  }
  auto gt = [&](int i, int j) -> double {
    return G[static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(j)];
  };

  // --- Shared O(n^3) powers in 2-slice Ozaki precision ---
  std::vector<double> D = A;
  for (int i = 0; i < n; ++i) {
    D[static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(i)] = 1.0;
  }
  // Each atom and its neighbours with their weights. The atom itself has a
  // weight of one in `closed` and of zero in `open`.
  std::vector<std::size_t> rowOff(nSz + 1, 0);
  std::vector<int> rowAt;
  std::vector<double> closed, open;
  for (int i = 0; i < n; ++i) {
    rowAt.push_back(i);
    closed.push_back(1.0);
    open.push_back(0.0);
    for (const int j : nbr[static_cast<std::size_t>(i)]) {
      rowAt.push_back(j);
      closed.push_back(at(i, j));
      open.push_back(at(i, j));
    }
    rowAt.resize(filled(rowAt.size()), i);
    closed.resize(rowAt.size(), 0.0);
    open.resize(rowAt.size(), 0.0);
    rowOff[static_cast<std::size_t>(i) + 1] = rowAt.size();
  }
  rowAt.resize(rowAt.size() + 8, 0);
  const auto rowOf = [&](int i, const std::vector<double> &weight) {
    const std::size_t from = rowOff[static_cast<std::size_t>(i)];
    return Row{rowAt.data() + from, weight.data() + from,
               static_cast<int>(rowOff[static_cast<std::size_t>(i) + 1] - from)};
  };

  const Matrix B = product(n, A, nullptr, A, nullptr);

  // Triangles: (1/6) * Tr(A^3) = (1/6) * sum_{i,j} B[i,j] * A[i,j]
  const DD triDD = ddDiv(contract(B.words(), A.data(), size), 6.0);

  // Squares: (1/8) * (sum B^2 - 2 sum D*B^2 + sum A^4 + 2 sum (S^2)*A + 24*K4)
  Matrix Sq(size);
  const auto [sq1, sq2, sqA4] =
      squareSums(B.words(), D.data(), A.data(), size, Sq.hi.data(), Sq.lo.data());
  const DD sqDiag = contract(product(n, Sq.hi, &Sq.lo, Sq.hi, &Sq.lo).words(), A.data(), size);
  // Cliques of four and five atoms, v0 < v1 before the others: 24 K4 needs the
  // bonds between two common neighbours, K5 those with a third one as well.
  DD k4Sum{0.0, 0.0};
  DD K5{0.0, 0.0};
  {
    std::vector<int> common;
    std::vector<double> weight, weightLo, bonds, scaled, paths;
    for (int v0 = 0; v0 < n; ++v0) {
      for (const int v1 : nbr[static_cast<std::size_t>(v0)]) {
        if (v1 <= v0) {
          continue;
        }
        common.clear();
        weight.clear();
        weightLo.clear();
        for (const int w : nbr[static_cast<std::size_t>(v1)]) {
          if (w > v1 && at(v0, w) != 0.0) {
            const DD both = twoProd(at(v0, w), at(v1, w));
            common.push_back(w);
            weight.push_back(both.hi);
            weightLo.push_back(both.lo);
          }
        }
        const int k = static_cast<int>(common.size());
        if (k < 2) {
          continue;
        }
        const std::size_t kSz = static_cast<std::size_t>(k);
        const std::size_t wide = filled(kSz);
        weight.resize(wide + 8, 0.0);
        weightLo.resize(wide + 8, 0.0);
        bonds.assign(kSz * wide + 8, 0.0);
        for (std::size_t i = 0; i < kSz; ++i) {
          const double *row = A.data() + static_cast<std::size_t>(common[i]) * nSz;
          for (std::size_t l = 0; l < kSz; ++l) {
            bonds[i * wide + l] = row[static_cast<std::size_t>(common[l])];
          }
        }
        const double a01 = at(v0, v1);
        k4Sum = ddAdd(k4Sum, ddMul(pairs(weight.data(), bonds.data(), nullptr, k, wide), a01));
        if (k < 3) {
          continue;
        }
        // The counts agree with the join in double below this size. The
        // 432-atom crystal needs twofold arithmetic above it, where the double
        // product lands on the low side of a midpoint, one ulp below the join.
        DD t5;
        if (k >= 48) {
          t5 = pairsTwofold({weight.data(), weightLo.data()}, bonds.data(), k, wide);
        } else {
          scaled.resize(kSz * wide);
          for (std::size_t i = 0; i < kSz; ++i) {
            for (std::size_t l = 0; l < wide; ++l) {
              scaled[i * wide + l] = bonds[i * wide + l] * weight[l];
            }
          }
          paths.assign(kSz * wide + 8, 0.0);
          seams::dense::multiply(false, scaled.data(), wide, bonds.data(), wide, kSz, wide, kSz,
                                 paths.data(), wide);
          t5 = pairs(weight.data(), bonds.data(), paths.data(), k, wide);
        }
        K5 = ddAdd(K5, ddMul(ddMul(t5, a01), 40.0));
      }
    }
  }
  const DD sqTot = ddAdd(ddAdd(ddAdd(ddAdd(sq1, ddMul(sq2, -2.0)), sqA4), ddMul(sqDiag, 2.0)),
                         ddMul(k4Sum, 24.0));
  const DD sqDD = ddDiv(sqTot, 8.0);

  // --- Pentagons ---
  Matrix M(size);
  const auto [T0, T1] = walkSums(B.words(), product(n, B.hi, &B.lo, A, nullptr).words(), D.data(),
                                 size, M.hi.data(), M.lo.data());
  const DD T2a = contract(product(n, M.hi, &M.lo, M.hi, &M.lo).words(), A.data(), size);

  // Compact C[w][iu][v] where iu indexes nbr[w], in 2-slice Ozaki (3 dgemms per w).
  std::vector<int> cOff(nSz + 1, 0);
  for (int w = 0; w < n; ++w) {
    cOff[static_cast<std::size_t>(w) + 1] =
        cOff[static_cast<std::size_t>(w)] + static_cast<int>(nbr[static_cast<std::size_t>(w)].size());
  }
  std::vector<int> nbrPos(nn, -1);
  for (int w = 0; w < n; ++w) {
    const auto &nb = nbr[static_cast<std::size_t>(w)];
    for (int iu = 0; iu < static_cast<int>(nb.size()); ++iu) {
      nbrPos[static_cast<std::size_t>(w) * nSz + static_cast<std::size_t>(nb[static_cast<std::size_t>(iu)])] = iu;
    }
  }
  const std::size_t cSize = static_cast<std::size_t>(cOff[nSz]) * nSz + 8;
  std::vector<double> Chi(cSize, 0.0);
  std::vector<double> Clo(cSize, 0.0);
  {
    std::vector<double> A0(size), A1(size);
    splitMatrix21(A, A0, A1);
    std::vector<double> bHi, bLo, c0, c1, cFull;
    std::vector<double> parts[3];
    const auto copyRow = [nSz](const std::vector<double> &from, int row, std::vector<double> &to) {
      const auto first =
          from.begin() + static_cast<std::ptrdiff_t>(row) * static_cast<std::ptrdiff_t>(nSz);
      to.insert(to.end(), first, first + static_cast<std::ptrdiff_t>(nSz));
    };
    for (int w = 0; w < n; ++w) {
      const auto &nb = nbr[static_cast<std::size_t>(w)];
      const int deg = static_cast<int>(nb.size());
      if (deg == 0) {
        continue;
      }
      const Row row = rowOf(w, closed);
      const std::size_t wide = filled(static_cast<std::size_t>(deg));
      bHi.resize((static_cast<std::size_t>(deg) + 1) * wide);
      bLo.resize(bHi.size());
      c0.clear();
      c1.clear();
      cFull.clear();
      for (int r = 0; r <= deg; ++r) {
        // The bonds of a neighbour x to the neighbours of w, times that of x to w.
        const int x = row.at[r];
        const std::size_t to = static_cast<std::size_t>(r) * wide;
        splitScaled(row.weight[r], A.data() + static_cast<std::size_t>(x) * nSz, row.at + 1, wide,
                    0x1p31, bHi.data() + to, bLo.data() + to);
        copyRow(A0, x, c0);
        copyRow(A1, x, c1);
        copyRow(A, x, cFull);
      }
      const std::size_t count = filled(static_cast<std::size_t>(deg) * nSz);
      const auto add = [&](std::vector<double> &part, const std::vector<double> &left,
                           const std::vector<double> &right) {
        part.assign(count, 0.0);
        seams::dense::multiply(true, left.data(), wide, right.data(), nSz,
                               static_cast<std::size_t>(deg), nSz,
                               static_cast<std::size_t>(deg) + 1, part.data(), nSz);
      };
      add(parts[0], bHi, c0);
      add(parts[1], bHi, c1);
      add(parts[2], bLo, cFull);
      // The filling runs into the next atom, whose turn is later.
      const std::size_t to = static_cast<std::size_t>(cOff[static_cast<std::size_t>(w)]) * nSz;
      fold(parts, 3, count, Chi.data() + to, Clo.data() + to);
    }
  }
  const auto cWords = [&](int w, int iu) {
    const std::size_t from = (static_cast<std::size_t>(cOff[static_cast<std::size_t>(w)]) +
                              static_cast<std::size_t>(iu)) *
                             nSz;
    return Paired{Chi.data() + from, Clo.data() + from};
  };

  DD T2b{0.0, 0.0};
  DD T3a{0.0, 0.0};
  DD T3b{0.0, 0.0};
  DD T4{0.0, 0.0};
  DD T5_d2{0.0, 0.0};
  for (int v0 = 0; v0 < n; ++v0) {
    const auto &nb0 = nbr[static_cast<std::size_t>(v0)];
    const std::size_t from = static_cast<std::size_t>(v0) * nSz;
    const Row closed0 = rowOf(v0, closed);
    const Row open0 = rowOf(v0, open);
    for (int i1 = 0; i1 < static_cast<int>(nb0.size()); ++i1) {
      const int v1 = nb0[static_cast<std::size_t>(i1)];
      const std::size_t from1 = static_cast<std::size_t>(v1) * nSz;
      const double a01 = at(v0, v1);
      const Paired c01 = cWords(v0, i1);
      T2b = ddAdd(T2b, ddMul(along(B.words(from), c01, rowOf(v1, closed)), a01));
      const Paired c10 = cWords(v1, nbrPos[from1 + static_cast<std::size_t>(v0)]);
      const auto [roof, bare, braced] =
          houseSums(B.words(from), c01, c10, D.data() + from1, closed0);
      T3a = ddAdd(T3a, ddMul(roof, a01));
      T3b = ddAdd(T3b, ddMul(bare, a01));
      T4 = ddAdd(T4, ddMul(braced, a01));
      const DD a01_2 = twoProd(a01, a01);
      T5_d2 = ddAdd(T5_d2, ddMul(ddMul(a01_2, a01_2), squaredBonds(A.data() + from1, open0)));
    }
  }
  T5_d2 = ddMul(T5_d2, 5.0);

  DD T5_d1{0.0, 0.0};
  {
    const std::vector<double> one(nSz + 8, 1.0);
    std::vector<double> W, W2;
    for (int v0 = 0; v0 < n; ++v0) {
      const auto &nb = nbr[static_cast<std::size_t>(v0)];
      const std::size_t d = nb.size();
      if (d < 3) {
        continue;
      }
      const std::size_t wide = filled(d + 8);
      W.assign(d * wide, 0.0);
      W2.assign(d * wide, 0.0);
      for (std::size_t i = 0; i < d; ++i) {
        const double a0u = at(v0, nb[i]);
        for (std::size_t j = i + 1; j < d; ++j) {
          const double w = a0u * at(v0, nb[j]) * at(nb[i], nb[j]);
          W[i * wide + j] = w;
          W[j * wide + i] = w;
        }
      }
      const int count = static_cast<int>(d);
      seams::dense::multiply(false, W.data(), wide, W.data(), wide, d, d, d, W2.data(), wide);
      T5_d1 = ddAdd(T5_d1, pairs(one.data(), W.data(), W2.data(), count, wide));
    }
    T5_d1 = ddMul(T5_d1, 10.0);
  }

  const DD T5 = ddAdd(ddAdd(K5, T5_d1), T5_d2);
  const DD pentTot = ddAdd(
      ddAdd(ddAdd(ddAdd(ddAdd(ddAdd(ddAdd(T0, ddMul(T1, -5.0)), ddMul(T2a, 5.0)), ddMul(T2b, 5.0)),
                        ddMul(T3a, -5.0)),
                  ddMul(T3b, -5.0)),
            ddMul(T4, 5.0)),
      ddMul(T5, -1.0));
  const DD pentDD = ddDiv(pentTot, 10.0);

  // Release pentagon buffers before allocating hexagon tensor T.
  Chi.clear();
  Chi.shrink_to_fit();
  Clo.clear();
  Clo.shrink_to_fit();

  // --- Hexagons via K_{3,3} even/odd decomposition (exact when A*G == 0) ---
  std::vector<double> T(nSz * nn, 0.0);
  {
    std::vector<double> Bw(nn), Cw(nn);
    for (int w = 0; w < n; ++w) {
      const auto &gn = gnbr[static_cast<std::size_t>(w)];
      const int k = static_cast<int>(gn.size());
      if (k == 0) {
        continue;
      }
      for (int r = 0; r < k; ++r) {
        const int x = gn[static_cast<std::size_t>(r)];
        const double g = gt(w, x);
        const double *arow = A.data() + static_cast<std::size_t>(x) * nSz;
        double *brow = Bw.data() + static_cast<std::size_t>(r) * nSz;
        double *crow = Cw.data() + static_cast<std::size_t>(r) * nSz;
        for (int u = 0; u < n; ++u) {
          const double a = arow[static_cast<std::size_t>(u)];
          brow[static_cast<std::size_t>(u)] = g * a;
          crow[static_cast<std::size_t>(u)] = a;
        }
      }
      seams::dense::multiply(true, Bw.data(), nSz, Cw.data(), nSz, nSz, nSz,
                             static_cast<std::size_t>(k),
                             T.data() + static_cast<std::size_t>(w) * nn, nSz);
    }
  }

  // H0
  DD H0{0.0, 0.0};
  for (int i = 0; i < n; ++i) {
    const double *Ai = A.data() + static_cast<std::size_t>(i) * nSz;
    for (int j = i + 1; j < n; ++j) {
      const double fij = 1.0 - Ai[static_cast<std::size_t>(j)];
      if (fij == 0.0) {
        continue;
      }
      const double *Aj = A.data() + static_cast<std::size_t>(j) * nSz;
      const double *Tij = T.data() + static_cast<std::size_t>(i) * nn + static_cast<std::size_t>(j) * nSz;
      const double *Tji = T.data() + static_cast<std::size_t>(j) * nn + static_cast<std::size_t>(i) * nSz;
      const DD acc =
          openTriples(Aj, Ai, Tij, Tji,
                      T.data() + static_cast<std::size_t>(i) * nSz + static_cast<std::size_t>(j),
                      nn, static_cast<std::size_t>(j) + 1, nSz);
      H0 = ddAdd(H0, ddMul(acc, fij));
    }
  }
  H0 = ddMul(H0, 0.5);

  // H1
  struct PairList {
    std::vector<int> idx;
    std::vector<double> w;
  };
  struct EdgeTri {
    int e;
    double w;
  };
  std::vector<PairList> eS0, eS4;
  std::vector<std::vector<EdgeTri>> byV2(nSz);
  for (int v1 = 0; v1 < n; ++v1) {
    for (const int v3 : nbr[static_cast<std::size_t>(v1)]) {
      if (v3 <= v1) {
        continue;
      }
      PairList p0, p4;
      for (const int u : nbr[static_cast<std::size_t>(v1)]) {
        const double g = gt(u, v3);
        if (g > 0.0) {
          p0.idx.push_back(u);
          p0.w.push_back(at(u, v1) * g);
        }
      }
      if (p0.idx.empty()) {
        continue;
      }
      for (const int u : nbr[static_cast<std::size_t>(v3)]) {
        const double g = gt(u, v1);
        if (g > 0.0) {
          p4.idx.push_back(u);
          p4.w.push_back(g * at(u, v3));
        }
      }
      if (p4.idx.empty()) {
        continue;
      }
      const int eid = static_cast<int>(eS0.size());
      eS0.push_back(std::move(p0));
      eS4.push_back(std::move(p4));
      const double a13 = at(v1, v3);
      for (const int v2 : nbr[static_cast<std::size_t>(v1)]) {
        const double a23 = at(v2, v3);
        if (a23 > 0.0) {
          byV2[static_cast<std::size_t>(v2)].push_back({eid, a13 * at(v2, v1) * a23});
        }
      }
    }
  }
  std::vector<double> M2(nn);
  seams::dense::Picked f0, f4;
  std::vector<double> row(nSz + 8);
  DD H1{0.0, 0.0};
  for (int v2 = 0; v2 < n; ++v2) {
    const double *T2 = T.data() + static_cast<std::size_t>(v2) * nn;
    const double *A2 = A.data() + static_cast<std::size_t>(v2) * nSz;
    for (int i = 0; i < n; ++i) {
      const double f2i = 1.0 - A2[static_cast<std::size_t>(i)];
      double *M2i = M2.data() + static_cast<std::size_t>(i) * nSz;
      if (f2i == 0.0) {
        std::memset(M2i, 0, nSz * sizeof(double));
        continue;
      }
      const double *Ai = A.data() + static_cast<std::size_t>(i) * nSz;
      const double *T2i = T2 + static_cast<std::size_t>(i) * nSz;
      openRow(f2i, A2, Ai, T2i, nSz, M2i);
    }
    DD accV2{0.0, 0.0};
    for (const auto &et : byV2[static_cast<std::size_t>(v2)]) {
      const auto &p0 = eS0[static_cast<std::size_t>(et.e)];
      const auto &p4 = eS4[static_cast<std::size_t>(et.e)];
      const auto pickOpen = [A2](const PairList &from, seams::dense::Picked &to) {
        to.n = 0;
        for (std::size_t i = 0; i < from.idx.size(); ++i) {
          if (A2[static_cast<std::size_t>(from.idx[i])] != 1.0) {
            to.add(from.idx[i], from.w[i]);
          }
        }
        to.close();
        return to.n > 0;
      };
      if (!pickOpen(p0, f0) || !pickOpen(p4, f4)) {
        continue;
      }
      const double s = bilinear(M2.data(), nSz, f0, f4, row.data());
      accV2 = ddAdd(accV2, twoProd(et.w, s));
    }
    H1 = ddAdd(H1, accV2);
  }
  H1 = ddMul(H1, -0.5);

  // H23 (unified exact evaluation over triples (v1, v3, v5) with T0, T2, T4 > 0,
  // using bitset intersections and the 7-term pairwise + triangle expansion)
  DD H23{0.0, 0.0};
  {
    const std::size_t nwSz = (nSz + 63) / 64;
    std::vector<std::uint64_t> aMask(nSz * nwSz, 0ULL);
    std::vector<std::uint64_t> gnMask(nSz * nwSz, 0ULL);
    for (int i = 0; i < n; ++i) {
      std::uint64_t *am = aMask.data() + static_cast<std::size_t>(i) * nwSz;
      for (const int u : nbr[static_cast<std::size_t>(i)]) {
        am[static_cast<std::size_t>(u >> 6)] |= (1ULL << (u & 63));
      }
      std::uint64_t *gm = gnMask.data() + static_cast<std::size_t>(i) * nwSz;
      for (const int u : gnbr[static_cast<std::size_t>(i)]) {
        gm[static_cast<std::size_t>(u >> 6)] |= (1ULL << (u & 63));
      }
    }
    H23 = evenOdd(n, nbr, A.data(), G.data(), aMask.data(), gnMask.data());
  }
  H23 = ddDiv(H23, 6.0);
  const DD hexDD = ddAdd(ddAdd(H0, H1), H23);
  const double tri = triDD.hi + triDD.lo;
  const double sq = sqDD.hi + sqDD.lo;
  const double pent = pentDD.hi + pentDD.lo;
  const DD totalDD = ddAdd(twoSum(tri + sq, pent), hexDD);

  out[3] = tri;
  out[4] = sq;
  out[5] = pent;
  out[6] = hexDD.hi + hexDD.lo;
  out[0] = totalDD.hi + totalDD.lo;
  return true;
}
