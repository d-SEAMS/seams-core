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

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <utility>
#include <vector>

#if defined(SEAMS_HAS_CBLAS)
#include <cblas.h>
#include <flexiblas_api.h>
#endif
#if defined(SEAMS_HAS_OPENMP)
#include <omp.h>
#endif

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>

// Dot products accumulated in long double and stored without a double rounding.
// A BLAS gemm of the same products changes with the summation order.
template <class TA, class TB, class TC>
void gemmDouble(bool transA, bool transB, int M, int N, int K, const TA *A, int lda, const TB *B,
                int ldb, TC *C, int ldc) {
  std::vector<double> Ad(static_cast<std::size_t>(M) * static_cast<std::size_t>(K));
  std::vector<double> Bd(static_cast<std::size_t>(K) * static_cast<std::size_t>(N));
  std::vector<double> Cd(static_cast<std::size_t>(M) * static_cast<std::size_t>(N));
  for (int i = 0; i < M; ++i) {
    for (int p = 0; p < K; ++p) {
      const TA v = transA ? A[static_cast<std::size_t>(p) * static_cast<std::size_t>(lda) + i]
                          : A[static_cast<std::size_t>(i) * static_cast<std::size_t>(lda) + p];
      Ad[static_cast<std::size_t>(i) * static_cast<std::size_t>(K) + static_cast<std::size_t>(p)] =
          static_cast<double>(v);
    }
  }
  for (int p = 0; p < K; ++p) {
    for (int j = 0; j < N; ++j) {
      const TB v = transB ? B[static_cast<std::size_t>(j) * static_cast<std::size_t>(ldb) + p]
                          : B[static_cast<std::size_t>(p) * static_cast<std::size_t>(ldb) + j];
      Bd[static_cast<std::size_t>(p) * static_cast<std::size_t>(N) + static_cast<std::size_t>(j)] =
          static_cast<double>(v);
    }
  }
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, M, N, K, 1.0, Ad.data(), K, Bd.data(), N,
              0.0, Cd.data(), N);
  for (int i = 0; i < M; ++i) {
    for (int j = 0; j < N; ++j) {
      C[static_cast<std::size_t>(i) * static_cast<std::size_t>(ldc) + static_cast<std::size_t>(j)] =
          static_cast<TC>(Cd[static_cast<std::size_t>(i) * static_cast<std::size_t>(N) + j]);
    }
  }
}

template <class TA, class TB, class TC>
void gemmAcc(bool transA, bool transB, int M, int N, int K, const TA *A, int lda, const TB *B,
             int ldb, TC *C, int ldc) {
  for (int i = 0; i < M; ++i) {
    for (int j = 0; j < N; ++j) {
      __float128 acc = 0;
      for (int p = 0; p < K; ++p) {
        const long double a =
            transA ? A[static_cast<std::size_t>(p) * static_cast<std::size_t>(lda) +
                       static_cast<std::size_t>(i)]
                   : A[static_cast<std::size_t>(i) * static_cast<std::size_t>(lda) +
                       static_cast<std::size_t>(p)];
        const long double b =
            transB ? B[static_cast<std::size_t>(j) * static_cast<std::size_t>(ldb) +
                       static_cast<std::size_t>(p)]
                   : B[static_cast<std::size_t>(p) * static_cast<std::size_t>(ldb) +
                       static_cast<std::size_t>(j)];
        acc += static_cast<__float128>(a) * static_cast<__float128>(b);
      }
      C[static_cast<std::size_t>(i) * static_cast<std::size_t>(ldc) + static_cast<std::size_t>(j)] =
          static_cast<TC>(acc);
    }
  }
}
#endif

// Closed ring counts for a cycle of length at most 6. The weight of a
// simple cycle is the product of its bond weights times (1 - s) on every
// chord at ring distance 2 and G on every chord at ring distance 3. Summing
// those weights is a polynomial in the bond matrix, so a dense frame does
// not need the path join.
//
// G is the product over the neighbours of the higher index, on both orders,
// and 0 outside the unweighted distance-3 ball. There is no positive floor.
// Each source is evaluated on its own. The sources are added in index order,
// so a parallel run writes the same per-source values as a serial run.

constexpr int kMaxAtoms = 4096;

struct SquarePath {
  int u = 0;
  int c = 0;
  double w = 0.0;
};

static void axpyScalar(double *row, const double *rv, double sc, int width) {
  for (int b = 0; b < width; ++b) {
    row[b] += sc * rv[b];
  }
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx512f"))) static void axpyAvx(double *row, const double *rv, double sc,
                                                int width) {
  const __m512d scale = _mm512_set1_pd(sc);
  for (int b = 0; b < width; b += 8) {
    const __m512d prod = _mm512_mul_pd(scale, _mm512_loadu_pd(rv + b));
    _mm512_storeu_pd(row + b, _mm512_add_pd(_mm512_loadu_pd(row + b), prod));
  }
}
#endif

long double ringPentagonSum(int n, const std::vector<int> &off, const std::vector<int> &col,
                            const std::vector<double> &wcol);

bool closedRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                      const std::vector<double> &wcol, int maxRing, std::vector<double> &out) {
#if !defined(SEAMS_HAS_CBLAS)
  (void)n;
  (void)off;
  (void)col;
  (void)wcol;
  (void)maxRing;
  (void)out;
  return false;
#else
  if (n < 3 || n > kMaxAtoms || maxRing != 6 || static_cast<int>(out.size()) < 7) {
    return false;
  }
  flexiblas_set_num_threads(1);

  const std::size_t nSz = static_cast<std::size_t>(n);
  std::vector<double> bond(nSz * nSz, 0.0);
  std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    nbr[static_cast<std::size_t>(i)].reserve(static_cast<std::size_t>(
        off[static_cast<std::size_t>(i) + 1] - off[static_cast<std::size_t>(i)]));
    for (int e = off[static_cast<std::size_t>(i)]; e < off[static_cast<std::size_t>(i) + 1]; ++e) {
      const int j = col[static_cast<std::size_t>(e)];
      const double w = wcol[static_cast<std::size_t>(e)];
      bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)] = w;
      nbr[static_cast<std::size_t>(i)].push_back(j);
    }
  }
  auto at = [&](int i, int j) -> double {
    return bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
  };

  std::vector<int> dist(nSz * nSz, -1);
  std::vector<int> bfs(nSz);
  for (int src = 0; src < n; ++src) {
    int head = 0;
    int tail = 0;
    dist[nSz * static_cast<std::size_t>(src) + static_cast<std::size_t>(src)] = 0;
    bfs[static_cast<std::size_t>(tail++)] = src;
    while (head < tail) {
      const int u = bfs[static_cast<std::size_t>(head++)];
      const int du = dist[nSz * static_cast<std::size_t>(src) + static_cast<std::size_t>(u)];
      if (du == 3) {
        continue;
      }
      for (const int v : nbr[static_cast<std::size_t>(u)]) {
        int &dv = dist[nSz * static_cast<std::size_t>(src) + static_cast<std::size_t>(v)];
        if (dv >= 0) {
          continue;
        }
        dv = du + 1;
        bfs[static_cast<std::size_t>(tail++)] = v;
      }
    }
  }

  struct Gap {
    int j;
    double g;
  };
  std::vector<std::vector<Gap>> gaps(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const int dij = dist[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
      if (dij < 0 || dij > 3) {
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
      gaps[static_cast<std::size_t>(i)].push_back({j, open});
      gaps[static_cast<std::size_t>(j)].push_back({i, open});
    }
  }

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
  const bool useAvx = __builtin_cpu_supports("avx512f");
#else
  const bool useAvx = false;
#endif
  const int pad = (n + 7) & ~7;
  const std::size_t padSz = static_cast<std::size_t>(pad);

  std::vector<long double> part3(nSz, 0.0L);
  std::vector<long double> part4(nSz, 0.0L);
  std::vector<long double> part5(nSz, 0.0L);
  std::vector<long double> part6(nSz, 0.0L);

  std::vector<SquarePath> paths;
  std::vector<int> link;
  std::vector<int> touched;
  std::vector<int> idx;
  std::vector<int> headAtom(nSz, -1);
  std::vector<int> upper(nSz);
  std::vector<double> saved(nSz);
  std::vector<long double> rowSum(nSz);

  std::vector<double> xRow(nSz * nSz, 0.0);
  std::vector<double> yRow(nSz * nSz, 0.0);
  std::vector<double> aUpper(nSz * nSz, 0.0);
  std::vector<long double> temp(nSz * nSz, 0.0L);
  std::vector<long double> smat(nSz * nSz, 0.0L);
  std::vector<long double> t11(nSz * nSz, 0.0L);
  std::vector<long double> tad(nSz * nSz, 0.0L);
  std::vector<long double> ghost(nSz * nSz, 0.0L);
  std::vector<double> xCol(padSz * nSz, 0.0);
  std::vector<double> aCol(padSz * nSz, 0.0);
  std::vector<long double> tt(padSz * padSz, 0.0L);
  std::vector<double> right(padSz, 0.0);
  std::vector<double> scale(padSz, 0.0);
  std::vector<char> live(nSz, 0);
  std::vector<int> active;

  std::vector<double> zee;
  std::vector<double> gmat;
  std::vector<double> pair;
  std::vector<double> alpha;
  std::vector<double> bmat;
  std::vector<double> mmat;
  std::vector<double> hadamard;
  std::vector<double> gram;
  std::vector<int> ball;
  std::vector<double> quadU;
  std::vector<double> quadV;
  std::vector<int> uOff;
  std::vector<int> uCol;
  std::vector<double> uW;
  std::vector<int> inv(nSz, -1);
  std::vector<long double> td;

  std::vector<double> gapDense(nSz * nSz, 0.0);
  for (int i = 0; i < n; ++i) {
    for (const Gap &g : gaps[static_cast<std::size_t>(i)]) {
      gapDense[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(g.j)] = g.g;
    }
  }
  auto gapAt = [&](int i, int j) -> double {
    return gapDense[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
  };

  // A neighbour that also carries a gap makes the diagonal correction nonzero.
  // The direct sum of that correction is used on a short frame. On a longer
  // frame the polynomial is the whole hexagon only when that correction is
  // structurally zero, which is the dense crystal. Otherwise the join is the
  // bit-matching evaluation.
  if (n > 32) {
    for (int s = 0; s < n; ++s) {
      for (const Gap &g : gaps[static_cast<std::size_t>(s)]) {
        if (g.j > s && at(s, g.j) != 0.0) {
          return false;
        }
      }
    }
  }

  for (int s = 0; s < n; ++s) {
    const int b0 = off[static_cast<std::size_t>(s)];
    const int b1 = off[static_cast<std::size_t>(s) + 1];
    long double tri = 0.0L;
    __float128 pentS = 0;
    __float128 hexS = 0;
    for (int ia = b0; ia < b1; ++ia) {
      const int a = col[static_cast<std::size_t>(ia)];
      if (a <= s || at(s, a) == 0.0) {
        continue;
      }
      for (int ib = ia + 1; ib < b1; ++ib) {
        const int b = col[static_cast<std::size_t>(ib)];
        const double sab = at(a, b);
        if (b <= a || sab == 0.0) {
          continue;
        }
        tri += static_cast<long double>(at(s, a)) * at(s, b) * sab;
      }
    }
    part3[static_cast<std::size_t>(s)] = tri;

    paths.clear();
    touched.clear();
    for (int ia = b0; ia < b1; ++ia) {
      const int u = col[static_cast<std::size_t>(ia)];
      const double su = at(s, u);
      if (u <= s || su == 0.0) {
        continue;
      }
      for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
           ++ib) {
        const int c = col[static_cast<std::size_t>(ib)];
        const double suc = at(u, c);
        if (c <= s || c == u || suc == 0.0) {
          continue;
        }
        paths.push_back({u, c, su * suc});
      }
    }
    link.resize(paths.size());
    for (int i = 0; i < static_cast<int>(paths.size()); ++i) {
      const int c = paths[static_cast<std::size_t>(i)].c;
      if (headAtom[static_cast<std::size_t>(c)] < 0) {
        touched.push_back(c);
      }
      link[static_cast<std::size_t>(i)] = headAtom[static_cast<std::size_t>(c)];
      headAtom[static_cast<std::size_t>(c)] = i;
    }
    long double sq = 0.0L;
    for (const int c : touched) {
      idx.clear();
      for (int i = headAtom[static_cast<std::size_t>(c)]; i >= 0;
           i = link[static_cast<std::size_t>(i)]) {
        idx.push_back(i);
      }
      headAtom[static_cast<std::size_t>(c)] = -1;
      const double fsc = 1.0 - at(s, c);
      if (fsc == 0.0) {
        continue;
      }
      for (std::size_t i = 0; i < idx.size(); ++i) {
        const SquarePath &pi = paths[static_cast<std::size_t>(idx[i])];
        for (std::size_t j = 0; j < i; ++j) {
          const SquarePath &pj = paths[static_cast<std::size_t>(idx[j])];
          if (pi.u == pj.u) {
            continue;
          }
          const double fuv = 1.0 - at(pi.u, pj.u);
          if (fuv == 0.0) {
            continue;
          }
          sq += static_cast<long double>(pi.w) * pj.w * fsc * fuv;
        }
      }
    }
    part4[static_cast<std::size_t>(s)] = sq;

    int m = 0;
    for (int e = b0; e < b1; ++e) {
      const int v = col[static_cast<std::size_t>(e)];
      if (v > s) {
        upper[static_cast<std::size_t>(m++)] = v;
      }
    }
    if (m < 2) {
      continue;
    }
    for (int i = 0; i < m; ++i) {
      inv[static_cast<std::size_t>(upper[static_cast<std::size_t>(i)])] = i;
    }
    const int mp = (m + 7) & ~7;
    const std::size_t mSz = static_cast<std::size_t>(m);
    const std::size_t mpSz = static_cast<std::size_t>(mp);
    for (int i = 0; i < m; ++i) {
      saved[static_cast<std::size_t>(i)] = at(s, upper[static_cast<std::size_t>(i)]);
    }

    std::fill(xRow.begin(), xRow.begin() + static_cast<std::ptrdiff_t>(mSz * nSz), 0.0);
    std::fill(yRow.begin(), yRow.begin() + static_cast<std::ptrdiff_t>(mSz * nSz), 0.0);
    std::memset(xCol.data(), 0, mpSz * nSz * sizeof(double));
    std::memset(aCol.data(), 0, mpSz * nSz * sizeof(double));
    bool anyX = false;
    for (int i = 0; i < m; ++i) {
      const int a = upper[static_cast<std::size_t>(i)];
      double *ar = aUpper.data() + static_cast<std::size_t>(i) * nSz;
      double *xr = xRow.data() + static_cast<std::size_t>(i) * nSz;
      double *yr = yRow.data() + static_cast<std::size_t>(i) * nSz;
      for (int c = 0; c < n; ++c) {
        const double aac = at(a, c);
        ar[static_cast<std::size_t>(c)] = aac;
        aCol[static_cast<std::size_t>(c) * mpSz + static_cast<std::size_t>(i)] = aac;
      }
      for (int c = s + 1; c < n; ++c) {
        const double fsc = 1.0 - at(s, c);
        const double aac = ar[static_cast<std::size_t>(c)];
        if (fsc == 0.0 || aac == 0.0) {
          continue;
        }
        const double x = aac * fsc;
        xr[static_cast<std::size_t>(c)] = x;
        yr[static_cast<std::size_t>(c)] = x * aac;
        xCol[static_cast<std::size_t>(c) * mpSz + static_cast<std::size_t>(i)] = x;
        anyX = true;
      }
    }
    // The matrix pentagon matches the walk on a small frame. A large frame uses
    // that same walk, which is already the correctly rounded sum.
    if (anyX) {
      if (n <= 24) {
        gemmAcc(false, false, m, n, n, xRow.data(), n, bond.data(), n, temp.data(), n);
        gemmAcc(false, true, m, m, n, temp.data(), n, xRow.data(), n, t11.data(), m);
      } else {
        gemmDouble(false, false, m, n, n, xRow.data(), n, bond.data(), n, temp.data(), n);
        gemmDouble(false, true, m, m, n, temp.data(), n, xRow.data(), n, t11.data(), m);
      }
      for (int i = 0; i < m; ++i) {
        const double *ar = aUpper.data() + static_cast<std::size_t>(i) * nSz;
        const long double *tp = temp.data() + static_cast<std::size_t>(i) * nSz;
        long double *sr = smat.data() + static_cast<std::size_t>(i) * nSz;
        for (int d = 0; d < n; ++d) {
          sr[static_cast<std::size_t>(d)] =
              tp[static_cast<std::size_t>(d)] * static_cast<long double>(ar[static_cast<std::size_t>(d)]);
        }
      }
      if (n <= 24) {
        gemmAcc(false, true, m, m, n, smat.data(), n, xRow.data(), n, tad.data(), m);
        gemmAcc(false, true, m, m, n, yRow.data(), n, aUpper.data(), n, ghost.data(), m);
      } else {
        gemmDouble(false, true, m, m, n, smat.data(), n, xRow.data(), n, tad.data(), m);
        gemmDouble(false, true, m, m, n, yRow.data(), n, aUpper.data(), n, ghost.data(), m);
      }
      for (int i = 0; i < m; ++i) {
        long double sum = 0.0L;
        const double *yr = yRow.data() + static_cast<std::size_t>(i) * nSz;
        for (int c = 0; c < n; ++c) {
          sum += yr[static_cast<std::size_t>(c)];
        }
        rowSum[static_cast<std::size_t>(i)] = sum;
      }

      std::fill(live.begin(), live.end(), 0);
      active.clear();
      for (int c = s + 1; c < n; ++c) {
        const double *xc = xCol.data() + static_cast<std::size_t>(c) * mpSz;
        bool on = false;
        for (int i = 0; i < m; ++i) {
          if (xc[static_cast<std::size_t>(i)] != 0.0) {
            on = true;
            break;
          }
        }
        if (on) {
          live[static_cast<std::size_t>(c)] = 1;
          active.push_back(c);
        }
      }
      std::fill(tt.begin(), tt.begin() + static_cast<std::ptrdiff_t>(mpSz * mpSz), 0.0L);
      for (const int c : active) {
        const double *xc = xCol.data() + static_cast<std::size_t>(c) * mpSz;
        const double *auc = aCol.data() + static_cast<std::size_t>(c) * mpSz;
        for (int id = off[static_cast<std::size_t>(c)]; id < off[static_cast<std::size_t>(c) + 1];
             ++id) {
          const int d = col[static_cast<std::size_t>(id)];
          if (d <= s || live[static_cast<std::size_t>(d)] == 0) {
            continue;
          }
          const double acd = at(c, d);
          if (acd == 0.0) {
            continue;
          }
          const double *xd = xCol.data() + static_cast<std::size_t>(d) * mpSz;
          const double *aud = aCol.data() + static_cast<std::size_t>(d) * mpSz;
          bool any = false;
          for (int i = 0; i < mp; ++i) {
            right[static_cast<std::size_t>(i)] =
                xd[static_cast<std::size_t>(i)] * auc[static_cast<std::size_t>(i)];
            scale[static_cast<std::size_t>(i)] =
                xc[static_cast<std::size_t>(i)] * aud[static_cast<std::size_t>(i)] * acd;
            if (scale[static_cast<std::size_t>(i)] != 0.0) {
              any = true;
            }
          }
          if (!any) {
            continue;
          }
          for (int i = 0; i < m; ++i) {
            const double sc = scale[static_cast<std::size_t>(i)];
            if (sc == 0.0) {
              continue;
            }
            long double *row = tt.data() + static_cast<std::size_t>(i) * mpSz;
            const long double scl = sc;
            for (int b = 0; b < m; ++b) {
              row[static_cast<std::size_t>(b)] += scl * static_cast<long double>(right[static_cast<std::size_t>(b)]);
            }
          }
        }
      }
      for (int ia = 0; ia < m; ++ia) {
        const int a = upper[static_cast<std::size_t>(ia)];
        const double sa = saved[static_cast<std::size_t>(ia)];
        const double *xia = xRow.data() + static_cast<std::size_t>(ia) * nSz;
        const long double *ttRow = tt.data() + static_cast<std::size_t>(ia) * mpSz;
        for (int ib = ia + 1; ib < m; ++ib) {
          const int b = upper[static_cast<std::size_t>(ib)];
          const double fab = 1.0 - at(a, b);
          if (fab == 0.0) {
            continue;
          }
          const double *xib = xRow.data() + static_cast<std::size_t>(ib) * nSz;
          const long double t11v = t11[mSz * static_cast<std::size_t>(ia) + static_cast<std::size_t>(ib)];
          const long double tad1 = tad[mSz * static_cast<std::size_t>(ia) + static_cast<std::size_t>(ib)];
          const long double tad2 = tad[mSz * static_cast<std::size_t>(ib) + static_cast<std::size_t>(ia)];
          const long double ttv = ttRow[static_cast<std::size_t>(ib)];
          const long double gd = static_cast<long double>(xib[static_cast<std::size_t>(a)]) *
                                 (rowSum[static_cast<std::size_t>(ia)] -
                                  ghost[mSz * static_cast<std::size_t>(ia) + static_cast<std::size_t>(ib)]);
          const long double gc = static_cast<long double>(xia[static_cast<std::size_t>(b)]) *
                                 (rowSum[static_cast<std::size_t>(ib)] -
                                  ghost[mSz * static_cast<std::size_t>(ib) + static_cast<std::size_t>(ia)]);
          const long double gb = static_cast<long double>(xia[static_cast<std::size_t>(b)]) *
                                 static_cast<long double>(at(a, b)) *
                                 static_cast<long double>(xib[static_cast<std::size_t>(a)]);
          const long double inner = ((t11v - tad1) - tad2) + ttv - (gd + gc) + gb;
          const long double coefD =
              static_cast<long double>(sa) * saved[static_cast<std::size_t>(ib)] * fab;
          pentS += static_cast<__float128>(coefD) * static_cast<__float128>(inner);
        }
      }
    }

    uOff.assign(static_cast<std::size_t>(m) + 1, 0);
    uCol.clear();
    uW.clear();
    for (int ia = 0; ia < m; ++ia) {
      uOff[static_cast<std::size_t>(ia)] = static_cast<int>(uCol.size());
      const int a = upper[static_cast<std::size_t>(ia)];
      for (const int e : nbr[static_cast<std::size_t>(a)]) {
        const int ie = inv[static_cast<std::size_t>(e)];
        if (ie >= 0) {
          uCol.push_back(ie);
          uW.push_back(at(a, e));
        }
      }
    }
    uOff[mSz] = static_cast<int>(uCol.size());

    for (const Gap &gc : gaps[static_cast<std::size_t>(s)]) {
      const int c = gc.j;
      if (c <= s) {
        continue;
      }
      ball.clear();
      for (const int b : nbr[static_cast<std::size_t>(c)]) {
        if (b > s && at(s, b) != 1.0) {
          ball.push_back(b);
        }
      }
      const int k = static_cast<int>(ball.size());
      if (k == 0) {
        continue;
      }
      const std::size_t kSz = static_cast<std::size_t>(k);
      const std::size_t mk = mSz * kSz;
      const std::size_t kk = kSz * kSz;
      if (zee.size() < mk) {
        zee.resize(mk);
        gmat.resize(mk);
        alpha.resize(mk);
        hadamard.resize(mk);
      }
      if (pair.size() < mSz * mSz) {
        pair.resize(mSz * mSz);
      }
      if (bmat.size() < kk) {
        bmat.resize(kk);
        mmat.resize(kk);
        gram.resize(kk);
      }
      std::memset(zee.data(), 0, mk * sizeof(double));
      std::memset(gmat.data(), 0, mk * sizeof(double));
      for (int ib = 0; ib < k; ++ib) {
        const int b = ball[static_cast<std::size_t>(ib)];
        const double fsb = 1.0 - at(s, b);
        const double abc = at(b, c);
        for (const int a : nbr[static_cast<std::size_t>(b)]) {
          const int ia = inv[static_cast<std::size_t>(a)];
          if (ia < 0) {
            continue;
          }
          zee[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)] = at(a, b) * fsb * abc;
        }
        for (const Gap &ge : gaps[static_cast<std::size_t>(b)]) {
          const int ie = inv[static_cast<std::size_t>(ge.j)];
          if (ie < 0) {
            continue;
          }
          gmat[static_cast<std::size_t>(ie) * kSz + static_cast<std::size_t>(ib)] = ge.g;
        }
      }
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, m, m, k, 1.0, zee.data(), k, gmat.data(),
                  k, 0.0, pair.data(), m);
      for (int ia = 0; ia < m; ++ia) {
        const int a = upper[static_cast<std::size_t>(ia)];
        const double q = at(s, a) * (1.0 - at(a, c));
        for (int ib = 0; ib < k; ++ib) {
          alpha[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)] =
              q * zee[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)];
        }
      }
      for (int ib = 0; ib < k; ++ib) {
        for (int id = 0; id < k; ++id) {
          bmat[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)] =
              at(ball[static_cast<std::size_t>(ib)], ball[static_cast<std::size_t>(id)]);
        }
      }
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, k, k, m, 1.0, alpha.data(), k, gmat.data(),
                  k, 0.0, mmat.data(), k);
      long double s1 = 0.0L;
      for (int ib = 0; ib < k; ++ib) {
        for (int id = 0; id < k; ++id) {
          const double bij = bmat[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)];
          if (bij == 0.0) {
            continue;
          }
          s1 += static_cast<long double>(bij) *
                mmat[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)] *
                mmat[static_cast<std::size_t>(id) * kSz + static_cast<std::size_t>(ib)];
        }
      }
      for (int ia = 0; ia < m; ++ia) {
        for (int ib = 0; ib < k; ++ib) {
          hadamard[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)] =
              alpha[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)] *
              gmat[static_cast<std::size_t>(ia) * kSz + static_cast<std::size_t>(ib)];
        }
      }
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, k, k, m, 1.0, hadamard.data(), k,
                  hadamard.data(), k, 0.0, gram.data(), k);
      long double s2 = 0.0L;
      for (int ib = 0; ib < k; ++ib) {
        for (int id = 0; id < k; ++id) {
          const double bij = bmat[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)];
          if (bij == 0.0) {
            continue;
          }
          s2 += static_cast<long double>(bij) *
                gram[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)];
        }
      }
      quadU.assign(mSz, 0.0);
      quadV.assign(mSz, 0.0);
      long double s3 = 0.0L;
      for (int ib = 0; ib < k; ++ib) {
        for (int id = 0; id < k; ++id) {
          const double bij = bmat[static_cast<std::size_t>(ib) * kSz + static_cast<std::size_t>(id)];
          if (bij == 0.0) {
            continue;
          }
          for (int a = 0; a < m; ++a) {
            quadU[static_cast<std::size_t>(a)] =
                alpha[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(ib)] *
                gmat[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(id)];
            quadV[static_cast<std::size_t>(a)] =
                alpha[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(id)] *
                gmat[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(ib)];
          }
          double acc = 0.0;
          for (int a = 0; a < m; ++a) {
            const double ua = quadU[static_cast<std::size_t>(a)];
            if (ua == 0.0) {
              continue;
            }
            for (int e = uOff[static_cast<std::size_t>(a)]; e < uOff[static_cast<std::size_t>(a) + 1];
                 ++e) {
              acc += ua * uW[static_cast<std::size_t>(e)] *
                     quadV[static_cast<std::size_t>(uCol[static_cast<std::size_t>(e)])];
            }
          }
          s3 += static_cast<long double>(bij) * acc;
        }
      }
      long double termD = 0.0L;
      if (static_cast<int>(td.size()) < m) {
        td.resize(mSz);
      }
      for (int ib = 0; ib < k; ++ib) {
        long double sum = 0.0L;
        long double sumSq = 0.0L;
        for (int a = 0; a < m; ++a) {
          const int atom = upper[static_cast<std::size_t>(a)];
          const double q = at(s, atom) * (1.0 - at(atom, c));
          const long double u =
              static_cast<long double>(q) *
              zee[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(ib)] *
              gmat[static_cast<std::size_t>(a) * kSz + static_cast<std::size_t>(ib)];
          td[static_cast<std::size_t>(a)] = u;
          sum += u;
          sumSq += u * u;
        }
        long double form = 0.0L;
        for (int a = 0; a < m; ++a) {
          const long double ua = td[static_cast<std::size_t>(a)];
          if (ua == 0.0L) {
            continue;
          }
          for (int e = uOff[static_cast<std::size_t>(a)]; e < uOff[static_cast<std::size_t>(a) + 1];
               ++e) {
            form += ua * static_cast<long double>(uW[static_cast<std::size_t>(e)]) *
                    td[static_cast<std::size_t>(uCol[static_cast<std::size_t>(e)])];
          }
        }
        termD += 0.5L * (sum * sum - sumSq - form);
      }
      long double termJ = 0.0L;
      for (int ia = 0; ia < m; ++ia) {
        const int a = upper[static_cast<std::size_t>(ia)];
        const double sa = at(s, a);
        const double fac = 1.0 - at(a, c);
        if (sa == 0.0 || fac == 0.0) {
          continue;
        }
        for (int ie = ia + 1; ie < m; ++ie) {
          const int e = upper[static_cast<std::size_t>(ie)];
          const double se = at(s, e);
          const double fae = 1.0 - at(a, e);
          const double fec = 1.0 - at(e, c);
          if (se == 0.0 || fae == 0.0 || fec == 0.0) {
            continue;
          }
          termJ += static_cast<long double>(sa * se * fac * fec * fae) *
                   pair[mSz * static_cast<std::size_t>(ia) + static_cast<std::size_t>(ie)] *
                   pair[mSz * static_cast<std::size_t>(ie) + static_cast<std::size_t>(ia)];
        }
      }
      hexS += (termJ - 0.5L * (s1 - s2 - s3) - termD) * gc.g;
    }

    bool neighborGap = false;
    for (const Gap &g : gaps[static_cast<std::size_t>(s)]) {
      if (g.j > s && at(s, g.j) != 0.0) {
        neighborGap = true;
        break;
      }
    }
    long double ident = 0.0L;
    if (neighborGap) {
      std::vector<long double> ell(nSz * nSz, 0.0L);
      auto FF = [&](int i, int j) -> long double {
        if (i == j) {
          return 0.0L;
        }
        return 1.0L - static_cast<long double>(at(i, j));
      };
      for (int a = s + 1; a < n; ++a) {
        const long double sa = static_cast<long double>(at(s, a));
        if (sa == 0.0L) {
          continue;
        }
        for (int b = s + 1; b < n; ++b) {
          ell[nSz * static_cast<std::size_t>(a) + static_cast<std::size_t>(b)] =
              sa * static_cast<long double>(at(a, b)) * FF(s, b);
        }
      }
      auto qpos = [&](int a, int e, int c) -> long double {
        long double acc = 0.0L;
        for (int b = s + 1; b < n; ++b) {
          const long double u =
              ell[nSz * static_cast<std::size_t>(a) + static_cast<std::size_t>(b)] *
              static_cast<long double>(at(b, c)) * static_cast<long double>(gapAt(b, e));
          if (u == 0.0L) {
            continue;
          }
          for (int d = s + 1; d < n; ++d) {
            if (d == b) {
              continue;
            }
            const long double v =
                ell[nSz * static_cast<std::size_t>(e) + static_cast<std::size_t>(d)] *
                static_cast<long double>(at(d, c)) * static_cast<long double>(gapAt(a, d));
            acc += u * FF(b, d) * v;
          }
        }
        return acc;
      };
      for (int a = s + 1; a < n; ++a) {
        if (at(s, a) == 0.0) {
          continue;
        }
        for (int e = a + 1; e < n; ++e) {
          const long double fae = FF(a, e);
          if (at(s, e) == 0.0 || fae == 0.0L) {
            continue;
          }
          long double s0 = 0.0L;
        long double c1 = 0.0L;
        long double c2 = 0.0L;
        long double c3 = 0.0L;
        for (int c = s + 1; c < n; ++c) {
          const long double g = gapAt(s, c);
          if (g == 0.0L) {
            continue;
          }
          const long double qq = qpos(a, e, c);
          s0 += g * qq;
          c1 += g * static_cast<long double>(at(a, c)) * qq;
          c2 += g * static_cast<long double>(at(e, c)) * qq;
          c3 += g * static_cast<long double>(at(a, c)) * static_cast<long double>(at(e, c)) * qq;
        }
        const long double qA = qpos(a, e, a);
        const long double qE = qpos(a, e, e);
        const long double dlt = -(static_cast<long double>(gapAt(s, a)) * FF(e, a) * qA +
                                  static_cast<long double>(gapAt(s, e)) * fae * qE);
        ident += fae * (s0 - c1 - c2 + c3) + fae * dlt;
        }
      }
    }

    part5[static_cast<std::size_t>(s)] = static_cast<long double>(pentS);
    // With no neighbour gap the polynomial is the whole hexagon. Otherwise the
    // direct sum, including the diagonal correction, is the bit-exact value.
    part6[static_cast<std::size_t>(s)] = neighborGap ? ident : static_cast<long double>(hexS);
    for (int i = 0; i < m; ++i) {
      inv[static_cast<std::size_t>(upper[static_cast<std::size_t>(i)])] = -1;
    }
  }

  long double tri = 0.0L;
  long double sq = 0.0L;
  long double pent = 0.0L;
  long double hex = 0.0L;
  for (int s = 0; s < n; ++s) {
    tri += part3[static_cast<std::size_t>(s)];
    sq += part4[static_cast<std::size_t>(s)];
    pent += part5[static_cast<std::size_t>(s)];
    hex += part6[static_cast<std::size_t>(s)];
  }
  out[3] = static_cast<double>(tri);
  out[4] = static_cast<double>(sq);
  out[5] = static_cast<double>(pent);
  out[6] = static_cast<double>(hex);
  out[0] = static_cast<double>(tri + sq + pent + hex);
  return true;
#endif
}
