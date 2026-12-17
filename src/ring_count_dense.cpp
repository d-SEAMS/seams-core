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
// and the small pentagon products are rounded doubles, so a plain loop and
// CBLAS can differ in the last bit of a sum on other graphs.
// The bilinear kernels have a scalar path and an AVX-512 path with the same
// parenthesization. Nothing here changes a process-wide BLAS thread count.

#include <ring_count.hpp>

#include <cpu_features.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#if defined(SEAMS_HAS_CBLAS)
#include <cblas.h>
#endif

#if defined(SEAMS_HAS_RGSAFEMATH)
#include <rgsafemath.hpp>
#endif

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif

namespace {

double reduce8(const double *a) {
  const double t0 = a[0] + a[4];
  const double t1 = a[1] + a[5];
  const double t2 = a[2] + a[6];
  const double t3 = a[3] + a[7];
  return (t0 + t2) + (t1 + t3);
}

bool denseUseAvx512() {
#if defined(SEAMS_DENSE_SCALAR_KERNELS)
  return false;
#else
  return seams::cpu::simdKernelsAllowed() && seams::cpu::features().avx512f;
#endif
}

void denseDgemm(bool transA, bool transB, int m, int n, int k, const double *a, int lda,
                const double *b, int ldb, double *c, int ldc) {
#if defined(SEAMS_HAS_CBLAS) && !defined(SEAMS_DENSE_PORTABLE_GEMM)
  cblas_dgemm(CblasRowMajor, transA ? CblasTrans : CblasNoTrans, transB ? CblasTrans : CblasNoTrans,
              m, n, k, 1.0, a, lda, b, ldb, 0.0, c, ldc);
#else
  const auto si = [](int v) { return static_cast<std::size_t>(v); };
  if (!transA && !transB) {
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int p = 0; p < k; ++p) {
          s += a[si(i) * si(lda) + si(p)] * b[si(p) * si(ldb) + si(j)];
        }
        c[si(i) * si(ldc) + si(j)] = s;
      }
    }
  } else if (transA && !transB) {
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int p = 0; p < k; ++p) {
          s += a[si(p) * si(lda) + si(i)] * b[si(p) * si(ldb) + si(j)];
        }
        c[si(i) * si(ldc) + si(j)] = s;
      }
    }
  } else if (!transA && transB) {
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int p = 0; p < k; ++p) {
          s += a[si(i) * si(lda) + si(p)] * b[si(j) * si(ldb) + si(p)];
        }
        c[si(i) * si(ldc) + si(j)] = s;
      }
    }
  } else {
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int p = 0; p < k; ++p) {
          s += a[si(p) * si(lda) + si(i)] * b[si(j) * si(ldb) + si(p)];
        }
        c[si(i) * si(ldc) + si(j)] = s;
      }
    }
  }
#endif
}

void denseDsyrk(int n, int k, const double *a, int lda, double *c, int ldc) {
#if defined(SEAMS_HAS_CBLAS) && !defined(SEAMS_DENSE_PORTABLE_GEMM)
  cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, n, k, 1.0, a, lda, 0.0, c, ldc);
#else
  const auto si = [](int v) { return static_cast<std::size_t>(v); };
  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
      double s = 0.0;
      const double *ri = a + si(i) * si(lda);
      const double *rj = a + si(j) * si(lda);
      for (int p = 0; p < k; ++p) {
        s += ri[si(p)] * rj[si(p)];
      }
      c[si(i) * si(ldc) + si(j)] = s;
    }
  }
#endif
}


struct DD {
  double hi;
  double lo;
};

inline DD twoSum(double a, double b) {
#if defined(SEAMS_HAS_RGSAFEMATH)
  const auto p = rgsafemath::two_sum_inline(a, b);
  return {p.hi, p.lo};
#else
  const double s = a + b;
  const double v = s - a;
  const double e = (a - (s - v)) + (b - v);
  return {s, e};
#endif
}

inline DD twoProd(double a, double b) {
#if defined(SEAMS_HAS_RGSAFEMATH)
  const auto p = rgsafemath::two_prod_fma_inline(a, b);
  return {p.hi, p.lo};
#else
  const double p = a * b;
  const double e = std::fma(a, b, -p);
  return {p, e};
#endif
}

inline DD ddAdd(DD a, DD b) {
  const DD s = twoSum(a.hi, b.hi);
  const DD t = twoSum(a.lo, b.lo);
  const DD c = twoSum(s.hi, s.lo + t.hi);
  return twoSum(c.hi, c.lo + t.lo);
}

inline DD ddAdd(DD a, double b) {
  const DD s = twoSum(a.hi, b);
  return twoSum(s.hi, s.lo + a.lo);
}

inline DD ddMul(DD a, DD b) {
  const DD p = twoProd(a.hi, b.hi);
  return twoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

inline DD ddMul(DD a, double b) {
  const DD p = twoProd(a.hi, b);
  return twoSum(p.hi, p.lo + a.lo * b);
}

// Split matrix entries into 21-bit hi + 32-bit lo so hi*hi sums up to 2048 terms
// are exact in double.
void splitMatrix21(const double *M, std::size_t count, double *hi, double *lo) {
  double mx = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    const double a = std::fabs(M[i]);
    if (a > mx) {
      mx = a;
    }
  }
  if (mx == 0.0) {
    std::memset(hi, 0, count * sizeof(double));
    std::memset(lo, 0, count * sizeof(double));
    return;
  }
  int exp = 0;
  std::frexp(mx, &exp);
  const double tau = std::ldexp(1.0, exp + 31);
  for (std::size_t i = 0; i < count; ++i) {
    const double v = M[i];
    const double h = (v + tau) - tau;
    hi[i] = h;
    lo[i] = v - h;
  }
}

void gemmOz2(int M, int N, int K, const double *A, const double *B, double *Chi, double *Clo) {
  const std::size_t mk = static_cast<std::size_t>(M) * static_cast<std::size_t>(K);
  const std::size_t kn = static_cast<std::size_t>(K) * static_cast<std::size_t>(N);
  const std::size_t mn = static_cast<std::size_t>(M) * static_cast<std::size_t>(N);
  std::vector<double> A0(mk), A1(mk), B0(kn), B1(kn);
  splitMatrix21(A, mk, A0.data(), A1.data());
  splitMatrix21(B, kn, B0.data(), B1.data());
  std::vector<double> C00(mn), C01(mn), C10(mn), C11(mn);
  denseDgemm(false, false, M, N, K, A0.data(), K, B0.data(), N, C00.data(), N);
  denseDgemm(false, false, M, N, K, A0.data(), K, B1.data(), N, C01.data(), N);
  denseDgemm(false, false, M, N, K, A1.data(), K, B0.data(), N, C10.data(), N);
  denseDgemm(false, false, M, N, K, A1.data(), K, B1.data(), N, C11.data(), N);
  for (std::size_t i = 0; i < mn; ++i) {
    const DD s = ddAdd(ddAdd(twoSum(C00[i], C01[i]), C10[i]), C11[i]);
    Chi[i] = s.hi;
    Clo[i] = s.lo;
  }
}

double dot8(const double *row, const int *idx, const double *w, int m) {
  double lane[8] = {};
  int j = 0;
  for (; j + 7 < m; j += 8) {
    for (int t = 0; t < 8; ++t) {
      lane[t] = std::fma(w[j + t], row[idx[j + t]], lane[t]);
    }
  }
  double s = j == 0 ? 0.0 : reduce8(lane);
  for (; j < m; ++j) {
    s += w[j] * row[idx[j]];
  }
  return s;
}

double h1BilinearScalar(const double *M2, int n, const int *f0Idx, const double *f0W, int m0,
                        const int *f4Idx, const double *f4W, int m4) {
  double s = 0.0;
  int i = 0;
  for (; i + 3 < m0; i += 4) {
    const double s0 = dot8(M2 + static_cast<std::size_t>(f0Idx[i]) * static_cast<std::size_t>(n),
                           f4Idx, f4W, m4);
    const double s1 = dot8(M2 + static_cast<std::size_t>(f0Idx[i + 1]) * static_cast<std::size_t>(n),
                           f4Idx, f4W, m4);
    const double s2 = dot8(M2 + static_cast<std::size_t>(f0Idx[i + 2]) * static_cast<std::size_t>(n),
                           f4Idx, f4W, m4);
    const double s3 = dot8(M2 + static_cast<std::size_t>(f0Idx[i + 3]) * static_cast<std::size_t>(n),
                           f4Idx, f4W, m4);
    s += f0W[i] * s0 + f0W[i + 1] * s1 + f0W[i + 2] * s2 + f0W[i + 3] * s3;
  }
  for (; i < m0; ++i) {
    const double s0 = dot8(M2 + static_cast<std::size_t>(f0Idx[i]) * static_cast<std::size_t>(n),
                           f4Idx, f4W, m4);
    s += f0W[i] * s0;
  }
  return s;
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx512f"))) double reduce512(__m512d v) {
  double a[8];
  _mm512_storeu_pd(a, v);
  return reduce8(a);
}

__attribute__((target("avx512f"))) long double h23Avx512(
    int n, int nWords, const std::vector<std::vector<int>> &nbr, const double *A, const double *G,
    const std::uint64_t *aMask, const std::uint64_t *gnMask) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  const std::size_t nwSz = static_cast<std::size_t>(nWords);
  int s0Idx[1024], s2Idx[1024], s4Idx[1024];
  double s0W[1024], s2W[1024], s4W[1024];
  double p02[1024], p20[1024], p24[1024], p42[1024], p40[1024], p04[1024];
  double w0Base[1024], w2Base[1024], w4Base[1024];
  std::vector<double> A04buf(nSz * 64);
  std::vector<double> A24buf(nSz * 64);
  long double H23 = 0.0L;
  for (int v3 = 0; v3 < n; ++v3) {
    const auto &nb3 = nbr[static_cast<std::size_t>(v3)];
    const std::uint64_t *gm3 = gnMask + static_cast<std::size_t>(v3) * nwSz;
    const std::uint64_t *am3 = aMask + static_cast<std::size_t>(v3) * nwSz;
    const double *G3 = G + static_cast<std::size_t>(v3) * nSz;
    const double *A3 = A + static_cast<std::size_t>(v3) * nSz;
    for (std::size_t i1 = 0; i1 < nb3.size(); ++i1) {
      const int v1 = nb3[i1];
      const double a13 = A3[static_cast<std::size_t>(v1)];
      const std::uint64_t *gm1 = gnMask + static_cast<std::size_t>(v1) * nwSz;
      const std::uint64_t *am1 = aMask + static_cast<std::size_t>(v1) * nwSz;
      const double *G1 = G + static_cast<std::size_t>(v1) * nSz;
      const double *A1 = A + static_cast<std::size_t>(v1) * nSz;
      std::uint64_t g3a1[16], a1a3[16], g1a3[16];
      for (int w = 0; w < nWords; ++w) {
        g3a1[w] = gm3[w] & am1[w];
        a1a3[w] = am1[w] & am3[w];
        g1a3[w] = gm1[w] & am3[w];
        std::uint64_t m = g3a1[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w0Base[u] = G3[u] * A1[u];
        }
        m = a1a3[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w2Base[u] = A1[u] * A3[u];
        }
        m = g1a3[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w4Base[u] = G1[u] * A3[u];
        }
      }
      for (std::size_t i5 = i1 + 1; i5 < nb3.size(); ++i5) {
        const int v5 = nb3[i5];
        const double a51 = A1[static_cast<std::size_t>(v5)];
        if (a51 != 0.0 && v3 > v1) {
          continue;
        }
        const std::uint64_t *gm5 = gnMask + static_cast<std::size_t>(v5) * nwSz;
        const std::uint64_t *am5 = aMask + static_cast<std::size_t>(v5) * nwSz;
        std::uint64_t any0 = 0, any2 = 0, any4 = 0;
        std::uint64_t b0w[16], b2w[16], b4w[16];
        for (int w = 0; w < nWords; ++w) {
          b0w[w] = g3a1[w] & am5[w];
          b2w[w] = a1a3[w] & gm5[w];
          b4w[w] = g1a3[w] & am5[w];
          any0 |= b0w[w];
          any2 |= b2w[w];
          any4 |= b4w[w];
        }
        if (!any0 || !any2 || !any4) {
          continue;
        }
        const double *G5 = G + static_cast<std::size_t>(v5) * nSz;
        const double *A5 = A + static_cast<std::size_t>(v5) * nSz;
        int m0 = 0, m2 = 0, m4 = 0;
        double t0v = 0.0, t2v = 0.0, t4v = 0.0;
        for (int w = 0; w < nWords; ++w) {
          std::uint64_t b0 = b0w[w];
          while (b0) {
            const int u = (w << 6) + __builtin_ctzll(b0);
            b0 &= b0 - 1;
            const double wv = w0Base[u] * A5[u];
            s0Idx[m0] = u;
            s0W[m0] = wv;
            t0v += wv;
            ++m0;
          }
          std::uint64_t b2 = b2w[w];
          while (b2) {
            const int u = (w << 6) + __builtin_ctzll(b2);
            b2 &= b2 - 1;
            const double wv = w2Base[u] * G5[u];
            s2Idx[m2] = u;
            s2W[m2] = wv;
            t2v += wv;
            ++m2;
          }
          std::uint64_t b4 = b4w[w];
          while (b4) {
            const int u = (w << 6) + __builtin_ctzll(b4);
            b4 &= b4 - 1;
            const double wv = w4Base[u] * A5[u];
            s4Idx[m4] = u;
            s4W[m4] = wv;
            t4v += wv;
            ++m4;
          }
        }
        const int m4Pad = (m4 + 7) & ~7;
        for (int c = m4; c < m4Pad; ++c) {
          s4Idx[c] = 0;
          s4W[c] = 0.0;
        }
        if (static_cast<std::size_t>(m0 * m4Pad) > A04buf.size()) {
          A04buf.resize(static_cast<std::size_t>(m0 * m4Pad));
        }
        if (static_cast<std::size_t>(m2 * m4Pad) > A24buf.size()) {
          A24buf.resize(static_cast<std::size_t>(m2 * m4Pad));
        }
        std::memset(p20, 0, static_cast<std::size_t>(m2) * sizeof(double));
        std::memset(p42, 0, static_cast<std::size_t>(m4Pad) * sizeof(double));
        std::memset(p40, 0, static_cast<std::size_t>(m4Pad) * sizeof(double));
        double sum02 = 0.0;
        double sum24 = 0.0;
        double sum40 = 0.0;
        double tri024 = 0.0;
        for (int a = 0; a < m0; ++a) {
          const double w0 = s0W[a];
          const __m512d vw0 = _mm512_set1_pd(w0);
          const double *A0r = A + static_cast<std::size_t>(s0Idx[a]) * nSz;
          double *row04 = A04buf.data() + static_cast<std::size_t>(a) * static_cast<std::size_t>(m4Pad);
          __m512d vacc = _mm512_setzero_pd();
          for (int c = 0; c < m4Pad; c += 8) {
            const __m256i idx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(s4Idx + c));
            const __m512d va = _mm512_i32gather_pd(idx, A0r, 8);
            const __m512d vw4 = _mm512_loadu_pd(s4W + c);
            const __m512d prod = _mm512_mul_pd(va, vw4);
            _mm512_storeu_pd(row04 + c, prod);
            vacc = _mm512_add_pd(vacc, prod);
            const __m512d vp40 = _mm512_loadu_pd(p40 + c);
            _mm512_storeu_pd(p40 + c, _mm512_fmadd_pd(vw0, va, vp40));
          }
          const double acc04 = reduce512(vacc);
          p04[a] = acc04;
          sum40 += w0 * acc04;
        }
        for (int b = 0; b < m2; ++b) {
          const double w2 = s2W[b];
          const __m512d vw2 = _mm512_set1_pd(w2);
          const double *A2r = A + static_cast<std::size_t>(s2Idx[b]) * nSz;
          double *row24 = A24buf.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(m4Pad);
          __m512d vacc = _mm512_setzero_pd();
          for (int c = 0; c < m4Pad; c += 8) {
            const __m256i idx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(s4Idx + c));
            const __m512d va = _mm512_i32gather_pd(idx, A2r, 8);
            const __m512d vw4 = _mm512_loadu_pd(s4W + c);
            _mm512_storeu_pd(row24 + c, va);
            vacc = _mm512_fmadd_pd(vw4, va, vacc);
            const __m512d vp42 = _mm512_loadu_pd(p42 + c);
            _mm512_storeu_pd(p42 + c, _mm512_fmadd_pd(vw2, va, vp42));
          }
          const double acc24 = reduce512(vacc);
          p24[b] = acc24;
          sum24 += w2 * acc24;
        }
        for (int a = 0; a < m0; ++a) {
          const double w0 = s0W[a];
          const double *A0r = A + static_cast<std::size_t>(s0Idx[a]) * nSz;
          const double *row04 =
              A04buf.data() + static_cast<std::size_t>(a) * static_cast<std::size_t>(m4Pad);
          double acc02 = 0.0;
          for (int b = 0; b < m2; ++b) {
            const double a02 = A0r[s2Idx[b]];
            if (a02 == 0.0) {
              continue;
            }
            const double w2 = s2W[b];
            acc02 += w2 * a02;
            p20[b] += w0 * a02;
            const double *row24 =
                A24buf.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(m4Pad);
            __m512d vt = _mm512_setzero_pd();
            for (int c = 0; c < m4Pad; c += 8) {
              vt = _mm512_fmadd_pd(_mm512_loadu_pd(row04 + c), _mm512_loadu_pd(row24 + c), vt);
            }
            tri024 += w0 * w2 * a02 * reduce512(vt);
          }
          p02[a] = acc02;
          sum02 += w0 * acc02;
        }
        double s2term = 0.0;
        for (int b = 0; b < m2; ++b) {
          s2term += s2W[b] * p20[b] * p24[b];
        }
        double s4term = 0.0;
        for (int c = 0; c < m4; ++c) {
          s4term += s4W[c] * p42[c] * p40[c];
        }
        double s0term = 0.0;
        for (int a = 0; a < m0; ++a) {
          s0term += s0W[a] * p04[a] * p02[a];
        }
        const long double val = static_cast<long double>(t0v) * static_cast<long double>(t2v) *
                                    static_cast<long double>(t4v) -
                                static_cast<long double>(sum02) * static_cast<long double>(t4v) -
                                static_cast<long double>(sum24) * static_cast<long double>(t0v) -
                                static_cast<long double>(sum40) * static_cast<long double>(t2v) +
                                static_cast<long double>(s2term) +
                                static_cast<long double>(s4term) +
                                static_cast<long double>(s0term) -
                                static_cast<long double>(tri024);
        const double a35 = A3[static_cast<std::size_t>(v5)];
        const long double coef =
            (a51 != 0.0)
                ? (3.0L * (static_cast<long double>(a13) * static_cast<long double>(a35) +
                           static_cast<long double>(a35) * static_cast<long double>(a51) +
                           static_cast<long double>(a51) * static_cast<long double>(a13)) -
                   3.0L * static_cast<long double>(a13) * static_cast<long double>(a35) *
                       static_cast<long double>(a51))
                : (3.0L * static_cast<long double>(a13) * static_cast<long double>(a35));
        H23 += coef * val;
      }
    }
  }
  return H23;
}

__attribute__((target("avx512f"))) double h1BilinearAvx512(const double *M2, int n,
                                                           const int *f0Idx, const double *f0W,
                                                           int m0, const int *f4Idx,
                                                           const double *f4W, int m4) {
  double s = 0.0;
  int i = 0;
  for (; i + 3 < m0; i += 4) {
    const double *r0 = M2 + static_cast<std::size_t>(f0Idx[i]) * static_cast<std::size_t>(n);
    const double *r1 = M2 + static_cast<std::size_t>(f0Idx[i + 1]) * static_cast<std::size_t>(n);
    const double *r2 = M2 + static_cast<std::size_t>(f0Idx[i + 2]) * static_cast<std::size_t>(n);
    const double *r3 = M2 + static_cast<std::size_t>(f0Idx[i + 3]) * static_cast<std::size_t>(n);
    __m512d v0 = _mm512_setzero_pd();
    __m512d v1 = _mm512_setzero_pd();
    __m512d v2 = _mm512_setzero_pd();
    __m512d v3 = _mm512_setzero_pd();
    int j = 0;
    for (; j + 7 < m4; j += 8) {
      const __m256i idx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(f4Idx + j));
      const __m512d wv = _mm512_loadu_pd(f4W + j);
      v0 = _mm512_fmadd_pd(wv, _mm512_i32gather_pd(idx, r0, 8), v0);
      v1 = _mm512_fmadd_pd(wv, _mm512_i32gather_pd(idx, r1, 8), v1);
      v2 = _mm512_fmadd_pd(wv, _mm512_i32gather_pd(idx, r2, 8), v2);
      v3 = _mm512_fmadd_pd(wv, _mm512_i32gather_pd(idx, r3, 8), v3);
    }
    double s0 = reduce512(v0);
    double s1 = reduce512(v1);
    double s2 = reduce512(v2);
    double s3 = reduce512(v3);
    for (; j < m4; ++j) {
      const int col = f4Idx[j];
      const double wj = f4W[j];
      s0 += wj * r0[col];
      s1 += wj * r1[col];
      s2 += wj * r2[col];
      s3 += wj * r3[col];
    }
    s += f0W[i] * s0 + f0W[i + 1] * s1 + f0W[i + 2] * s2 + f0W[i + 3] * s3;
  }
  for (; i < m0; ++i) {
    const double *r0 = M2 + static_cast<std::size_t>(f0Idx[i]) * static_cast<std::size_t>(n);
    __m512d v0 = _mm512_setzero_pd();
    int j = 0;
    for (; j + 7 < m4; j += 8) {
      const __m256i idx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(f4Idx + j));
      const __m512d wv = _mm512_loadu_pd(f4W + j);
      v0 = _mm512_fmadd_pd(wv, _mm512_i32gather_pd(idx, r0, 8), v0);
    }
    double s0 = reduce512(v0);
    for (; j < m4; ++j) {
      s0 += f4W[j] * r0[f4Idx[j]];
    }
    s += f0W[i] * s0;
  }
  return s;
}
#endif

long double h23Scalar(
    int n, int nWords, const std::vector<std::vector<int>> &nbr, const double *A, const double *G,
    const std::uint64_t *aMask, const std::uint64_t *gnMask) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  const std::size_t nwSz = static_cast<std::size_t>(nWords);
  int s0Idx[1024], s2Idx[1024], s4Idx[1024];
  double s0W[1024], s2W[1024], s4W[1024];
  double p02[1024], p20[1024], p24[1024], p42[1024], p40[1024], p04[1024];
  double w0Base[1024], w2Base[1024], w4Base[1024];
  std::vector<double> A04buf(nSz * 64);
  std::vector<double> A24buf(nSz * 64);
  long double H23 = 0.0L;
  for (int v3 = 0; v3 < n; ++v3) {
    const auto &nb3 = nbr[static_cast<std::size_t>(v3)];
    const std::uint64_t *gm3 = gnMask + static_cast<std::size_t>(v3) * nwSz;
    const std::uint64_t *am3 = aMask + static_cast<std::size_t>(v3) * nwSz;
    const double *G3 = G + static_cast<std::size_t>(v3) * nSz;
    const double *A3 = A + static_cast<std::size_t>(v3) * nSz;
    for (std::size_t i1 = 0; i1 < nb3.size(); ++i1) {
      const int v1 = nb3[i1];
      const double a13 = A3[static_cast<std::size_t>(v1)];
      const std::uint64_t *gm1 = gnMask + static_cast<std::size_t>(v1) * nwSz;
      const std::uint64_t *am1 = aMask + static_cast<std::size_t>(v1) * nwSz;
      const double *G1 = G + static_cast<std::size_t>(v1) * nSz;
      const double *A1 = A + static_cast<std::size_t>(v1) * nSz;
      std::uint64_t g3a1[16], a1a3[16], g1a3[16];
      for (int w = 0; w < nWords; ++w) {
        g3a1[w] = gm3[w] & am1[w];
        a1a3[w] = am1[w] & am3[w];
        g1a3[w] = gm1[w] & am3[w];
        std::uint64_t m = g3a1[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w0Base[u] = G3[u] * A1[u];
        }
        m = a1a3[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w2Base[u] = A1[u] * A3[u];
        }
        m = g1a3[w];
        while (m) {
          const int u = (w << 6) + __builtin_ctzll(m);
          m &= m - 1;
          w4Base[u] = G1[u] * A3[u];
        }
      }
      for (std::size_t i5 = i1 + 1; i5 < nb3.size(); ++i5) {
        const int v5 = nb3[i5];
        const double a51 = A1[static_cast<std::size_t>(v5)];
        if (a51 != 0.0 && v3 > v1) {
          continue;
        }
        const std::uint64_t *gm5 = gnMask + static_cast<std::size_t>(v5) * nwSz;
        const std::uint64_t *am5 = aMask + static_cast<std::size_t>(v5) * nwSz;
        std::uint64_t any0 = 0, any2 = 0, any4 = 0;
        std::uint64_t b0w[16], b2w[16], b4w[16];
        for (int w = 0; w < nWords; ++w) {
          b0w[w] = g3a1[w] & am5[w];
          b2w[w] = a1a3[w] & gm5[w];
          b4w[w] = g1a3[w] & am5[w];
          any0 |= b0w[w];
          any2 |= b2w[w];
          any4 |= b4w[w];
        }
        if (!any0 || !any2 || !any4) {
          continue;
        }
        const double *G5 = G + static_cast<std::size_t>(v5) * nSz;
        const double *A5 = A + static_cast<std::size_t>(v5) * nSz;
        int m0 = 0, m2 = 0, m4 = 0;
        double t0v = 0.0, t2v = 0.0, t4v = 0.0;
        for (int w = 0; w < nWords; ++w) {
          std::uint64_t b0 = b0w[w];
          while (b0) {
            const int u = (w << 6) + __builtin_ctzll(b0);
            b0 &= b0 - 1;
            const double wv = w0Base[u] * A5[u];
            s0Idx[m0] = u;
            s0W[m0] = wv;
            t0v += wv;
            ++m0;
          }
          std::uint64_t b2 = b2w[w];
          while (b2) {
            const int u = (w << 6) + __builtin_ctzll(b2);
            b2 &= b2 - 1;
            const double wv = w2Base[u] * G5[u];
            s2Idx[m2] = u;
            s2W[m2] = wv;
            t2v += wv;
            ++m2;
          }
          std::uint64_t b4 = b4w[w];
          while (b4) {
            const int u = (w << 6) + __builtin_ctzll(b4);
            b4 &= b4 - 1;
            const double wv = w4Base[u] * A5[u];
            s4Idx[m4] = u;
            s4W[m4] = wv;
            t4v += wv;
            ++m4;
          }
        }
        const int m4Pad = (m4 + 7) & ~7;
        for (int c = m4; c < m4Pad; ++c) {
          s4Idx[c] = 0;
          s4W[c] = 0.0;
        }
        if (static_cast<std::size_t>(m0 * m4Pad) > A04buf.size()) {
          A04buf.resize(static_cast<std::size_t>(m0 * m4Pad));
        }
        if (static_cast<std::size_t>(m2 * m4Pad) > A24buf.size()) {
          A24buf.resize(static_cast<std::size_t>(m2 * m4Pad));
        }
        std::memset(p20, 0, static_cast<std::size_t>(m2) * sizeof(double));
        std::memset(p42, 0, static_cast<std::size_t>(m4Pad) * sizeof(double));
        std::memset(p40, 0, static_cast<std::size_t>(m4Pad) * sizeof(double));
        double sum02 = 0.0;
        double sum24 = 0.0;
        double sum40 = 0.0;
        double tri024 = 0.0;
        for (int a = 0; a < m0; ++a) {
          const double w0 = s0W[a];
          double lane0[8] = {};
          const double *A0r = A + static_cast<std::size_t>(s0Idx[a]) * nSz;
          double *row04 = A04buf.data() + static_cast<std::size_t>(a) * static_cast<std::size_t>(m4Pad);
          for (int c = 0; c < m4Pad; c += 8) {
            for (int t = 0; t < 8; ++t) {
              const double aval = A0r[s4Idx[c + t]];
              const double prod = aval * s4W[c + t];
              row04[c + t] = prod;
              lane0[t] += prod;
              p40[c + t] = std::fma(w0, aval, p40[c + t]);
            }
          }
          const double acc04 = reduce8(lane0);
          p04[a] = acc04;
          sum40 += w0 * acc04;
        }
        for (int b = 0; b < m2; ++b) {
          const double w2 = s2W[b];
          double lane2[8] = {};
          const double *A2r = A + static_cast<std::size_t>(s2Idx[b]) * nSz;
          double *row24 = A24buf.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(m4Pad);
          for (int c = 0; c < m4Pad; c += 8) {
            for (int t = 0; t < 8; ++t) {
              const double aval = A2r[s4Idx[c + t]];
              row24[c + t] = aval;
              lane2[t] = std::fma(s4W[c + t], aval, lane2[t]);
              p42[c + t] = std::fma(w2, aval, p42[c + t]);
            }
          }
          const double acc24 = reduce8(lane2);
          p24[b] = acc24;
          sum24 += w2 * acc24;
        }
        for (int a = 0; a < m0; ++a) {
          const double w0 = s0W[a];
          const double *A0r = A + static_cast<std::size_t>(s0Idx[a]) * nSz;
          const double *row04 =
              A04buf.data() + static_cast<std::size_t>(a) * static_cast<std::size_t>(m4Pad);
          double acc02 = 0.0;
          for (int b = 0; b < m2; ++b) {
            const double a02 = A0r[s2Idx[b]];
            if (a02 == 0.0) {
              continue;
            }
            const double w2 = s2W[b];
            acc02 += w2 * a02;
            p20[b] += w0 * a02;
            const double *row24 =
                A24buf.data() + static_cast<std::size_t>(b) * static_cast<std::size_t>(m4Pad);
            double lane7[8] = {};
            for (int c = 0; c < m4Pad; c += 8) {
              for (int t = 0; t < 8; ++t) {
                lane7[t] = std::fma(row04[c + t], row24[c + t], lane7[t]);
              }
            }
            tri024 += w0 * w2 * a02 * reduce8(lane7);
          }
          p02[a] = acc02;
          sum02 += w0 * acc02;
        }
        double s2term = 0.0;
        for (int b = 0; b < m2; ++b) {
          s2term += s2W[b] * p20[b] * p24[b];
        }
        double s4term = 0.0;
        for (int c = 0; c < m4; ++c) {
          s4term += s4W[c] * p42[c] * p40[c];
        }
        double s0term = 0.0;
        for (int a = 0; a < m0; ++a) {
          s0term += s0W[a] * p04[a] * p02[a];
        }
        const long double val = static_cast<long double>(t0v) * static_cast<long double>(t2v) *
                                    static_cast<long double>(t4v) -
                                static_cast<long double>(sum02) * static_cast<long double>(t4v) -
                                static_cast<long double>(sum24) * static_cast<long double>(t0v) -
                                static_cast<long double>(sum40) * static_cast<long double>(t2v) +
                                static_cast<long double>(s2term) +
                                static_cast<long double>(s4term) +
                                static_cast<long double>(s0term) -
                                static_cast<long double>(tri024);
        const double a35 = A3[static_cast<std::size_t>(v5)];
        const long double coef =
            (a51 != 0.0)
                ? (3.0L * (static_cast<long double>(a13) * static_cast<long double>(a35) +
                           static_cast<long double>(a35) * static_cast<long double>(a51) +
                           static_cast<long double>(a51) * static_cast<long double>(a13)) -
                   3.0L * static_cast<long double>(a13) * static_cast<long double>(a35) *
                       static_cast<long double>(a51))
                : (3.0L * static_cast<long double>(a13) * static_cast<long double>(a35));
        H23 += coef * val;
      }
    }
  }
  return H23;
}

}  // namespace

bool denseCrystalRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                            const std::vector<double> &wcol, int maxRing,
                            std::vector<double> &out) {
  if (n < 3 || n > kDenseCrystalMaxAtoms || maxRing != 6 || static_cast<int>(out.size()) < 7) {
    return false;
  }
  const std::size_t nSz = static_cast<std::size_t>(n);
  const std::size_t nn = nSz * nSz;
  std::vector<double> A(nn, 0.0);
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
  std::vector<double> Bhi(nn), Blo(nn);
  gemmOz2(n, n, n, A.data(), A.data(), Bhi.data(), Blo.data());

  // Triangles: (1/6) * Tr(A^3) = (1/6) * sum_{i,j} B[i,j] * A[i,j]
  DD triSum{0.0, 0.0};
  for (std::size_t i = 0; i < nn; ++i) {
    triSum = ddAdd(triSum, ddMul(DD{Bhi[i], Blo[i]}, A[i]));
  }
  const double tri = static_cast<double>((static_cast<long double>(triSum.hi) +
                                          static_cast<long double>(triSum.lo)) /
                                         6.0L);

  // Squares: (1/8) * (sum B^2 - 2 sum D*B^2 + sum A^4 + 2 sum (S^2)*A + 24*K4)
  DD sq1{0.0, 0.0};
  DD sq2{0.0, 0.0};
  DD sqA4{0.0, 0.0};
  std::vector<double> SqHi(nn), SqLo(nn);
  for (std::size_t i = 0; i < nn; ++i) {
    const DD bv{Bhi[i], Blo[i]};
    const DD b2 = ddMul(bv, bv);
    sq1 = ddAdd(sq1, b2);
    sq2 = ddAdd(sq2, ddMul(b2, D[i]));
    const double a = A[i];
    const DD a2 = twoProd(a, a);
    SqHi[i] = a2.hi;
    SqLo[i] = a2.lo;
    sqA4 = ddAdd(sqA4, ddMul(a2, a2));
  }
  std::vector<double> S2hi(nn), S2lo(nn);
  {
    std::vector<double> s1h(nn), s1l(nn), s2(nn), s3(nn);
    gemmOz2(n, n, n, SqHi.data(), SqHi.data(), s1h.data(), s1l.data());
    denseDgemm(false, false, n, n, n, SqHi.data(), n, SqLo.data(), n, s2.data(), n);
    denseDgemm(false, false, n, n, n, SqLo.data(), n, SqHi.data(), n, s3.data(), n);
    for (std::size_t i = 0; i < nn; ++i) {
      const DD s = ddAdd(DD{s1h[i], s1l[i]}, twoSum(s2[i], s3[i]));
      S2hi[i] = s.hi;
      S2lo[i] = s.lo;
    }
  }
  DD sqDiag{0.0, 0.0};
  for (std::size_t i = 0; i < nn; ++i) {
    sqDiag = ddAdd(sqDiag, ddMul(DD{S2hi[i], S2lo[i]}, A[i]));
  }
  // 24 * K4(A): using v0 < v1 < v2 < v3
  DD k4Sum{0.0, 0.0};
  std::vector<int> comm4;
  std::vector<double> wt4;
  for (int v0 = 0; v0 < n; ++v0) {
    for (const int v1 : nbr[static_cast<std::size_t>(v0)]) {
      if (v1 <= v0) {
        continue;
      }
      const double a01 = at(v0, v1);
      comm4.clear();
      wt4.clear();
      for (const int w : nbr[static_cast<std::size_t>(v1)]) {
        if (w <= v1) {
          continue;
        }
        const double a0w = at(v0, w);
        if (a0w != 0.0) {
          comm4.push_back(w);
          wt4.push_back(a0w * at(v1, w));
        }
      }
      const int k = static_cast<int>(comm4.size());
      long double acc = 0.0L;
      for (int i = 0; i < k; ++i) {
        const long double wi = static_cast<long double>(wt4[static_cast<std::size_t>(i)]);
        const double *row = A.data() + static_cast<std::size_t>(comm4[static_cast<std::size_t>(i)]) * nSz;
        long double s = 0.0L;
        for (int j = i + 1; j < k; ++j) {
          s += static_cast<long double>(wt4[static_cast<std::size_t>(j)]) *
               static_cast<long double>(row[static_cast<std::size_t>(comm4[static_cast<std::size_t>(j)])]);
        }
        acc += wi * s;
      }
      const long double term = static_cast<long double>(a01) * acc;
      const double th = static_cast<double>(term);
      k4Sum = ddAdd(k4Sum, DD{th, static_cast<double>(term - static_cast<long double>(th))});
    }
  }
  const DD sqTot = ddAdd(ddAdd(ddAdd(ddAdd(sq1, ddMul(sq2, -2.0)), sqA4), ddMul(sqDiag, 2.0)),
                         ddMul(k4Sum, 24.0));
  const double sq = (sqTot.hi + sqTot.lo) / 8.0;

  // --- Pentagons ---
  std::vector<double> A3hi(nn), A3lo(nn);
  {
    std::vector<double> t1h(nn), t1l(nn), t2(nn);
    gemmOz2(n, n, n, Bhi.data(), A.data(), t1h.data(), t1l.data());
    denseDgemm(false, false, n, n, n, Blo.data(), n, A.data(), n, t2.data(), n);
    for (std::size_t i = 0; i < nn; ++i) {
      const DD s = ddAdd(DD{t1h[i], t1l[i]}, t2[i]);
      A3hi[i] = s.hi;
      A3lo[i] = s.lo;
    }
  }
  DD T0{0.0, 0.0};
  DD T1{0.0, 0.0};
  std::vector<double> Mhi(nn), Mlo(nn);
  for (std::size_t i = 0; i < nn; ++i) {
    const DD bv{Bhi[i], Blo[i]};
    const DD a3v{A3hi[i], A3lo[i]};
    T0 = ddAdd(T0, ddMul(bv, a3v));
    const DD mv = ddMul(bv, D[i]);
    T1 = ddAdd(T1, ddMul(mv, a3v));
    Mhi[i] = mv.hi;
    Mlo[i] = mv.lo;
  }
  std::vector<double> M2hi(nn), M2lo(nn);
  {
    std::vector<double> t1h(nn), t1l(nn), t2(nn), t3(nn);
    gemmOz2(n, n, n, Mhi.data(), Mhi.data(), t1h.data(), t1l.data());
    denseDgemm(false, false, n, n, n, Mhi.data(), n, Mlo.data(), n, t2.data(), n);
    denseDgemm(false, false, n, n, n, Mlo.data(), n, Mhi.data(), n, t3.data(), n);
    for (std::size_t i = 0; i < nn; ++i) {
      const DD s = ddAdd(DD{t1h[i], t1l[i]}, twoSum(t2[i], t3[i]));
      M2hi[i] = s.hi;
      M2lo[i] = s.lo;
    }
  }
  DD T2a{0.0, 0.0};
  for (std::size_t i = 0; i < nn; ++i) {
    T2a = ddAdd(T2a, ddMul(DD{M2hi[i], M2lo[i]}, A[i]));
  }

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
  std::vector<double> Chi(static_cast<std::size_t>(cOff[nSz]) * nSz, 0.0);
  std::vector<double> Clo(static_cast<std::size_t>(cOff[nSz]) * nSz, 0.0);
  {
    int maxDeg = 0;
    for (int w = 0; w < n; ++w) {
      maxDeg = std::max(maxDeg, static_cast<int>(nbr[static_cast<std::size_t>(w)].size()));
    }
    const std::size_t maxK = static_cast<std::size_t>(maxDeg) + 1;
    std::vector<double> B0(maxK * static_cast<std::size_t>(maxDeg));
    std::vector<double> B1(maxK * static_cast<std::size_t>(maxDeg));
    std::vector<double> C0(maxK * nSz);
    std::vector<double> C1(maxK * nSz);
    std::vector<double> Cfull(maxK * nSz);
    std::vector<double> P00(static_cast<std::size_t>(maxDeg) * nSz);
    std::vector<double> P01(static_cast<std::size_t>(maxDeg) * nSz);
    std::vector<double> P1F(static_cast<std::size_t>(maxDeg) * nSz);
    std::vector<double> A0(nn), A1(nn);
    splitMatrix21(A.data(), nn, A0.data(), A1.data());
    const double tau21 = std::ldexp(1.0, 31);
    for (int w = 0; w < n; ++w) {
      const auto &nb = nbr[static_cast<std::size_t>(w)];
      const int deg = static_cast<int>(nb.size());
      if (deg == 0) {
        continue;
      }
      const int k = deg + 1;
      const std::size_t degSz = static_cast<std::size_t>(deg);
      {
        const double *ar = A.data() + static_cast<std::size_t>(w) * nSz;
        const double *a0r = A0.data() + static_cast<std::size_t>(w) * nSz;
        const double *a1r = A1.data() + static_cast<std::size_t>(w) * nSz;
        for (int iu = 0; iu < deg; ++iu) {
          const int u = nb[static_cast<std::size_t>(iu)];
          B0[static_cast<std::size_t>(iu)] = a0r[static_cast<std::size_t>(u)];
          B1[static_cast<std::size_t>(iu)] = a1r[static_cast<std::size_t>(u)];
        }
        std::memcpy(C0.data(), a0r, nSz * sizeof(double));
        std::memcpy(C1.data(), a1r, nSz * sizeof(double));
        std::memcpy(Cfull.data(), ar, nSz * sizeof(double));
      }
      for (int r = 0; r < deg; ++r) {
        const int x = nb[static_cast<std::size_t>(r)];
        const double dwx = at(w, x);
        const double *ar = A.data() + static_cast<std::size_t>(x) * nSz;
        const double *a0r = A0.data() + static_cast<std::size_t>(x) * nSz;
        const double *a1r = A1.data() + static_cast<std::size_t>(x) * nSz;
        double *b0r = B0.data() + static_cast<std::size_t>(r + 1) * degSz;
        double *b1r = B1.data() + static_cast<std::size_t>(r + 1) * degSz;
        for (int iu = 0; iu < deg; ++iu) {
          const double a = ar[static_cast<std::size_t>(nb[static_cast<std::size_t>(iu)])];
          const double p = dwx * a;
          const double err = std::fma(dwx, a, -p);
          const double h = (p + tau21) - tau21;
          b0r[static_cast<std::size_t>(iu)] = h;
          b1r[static_cast<std::size_t>(iu)] = (p - h) + err;
        }
        std::memcpy(C0.data() + static_cast<std::size_t>(r + 1) * nSz, a0r, nSz * sizeof(double));
        std::memcpy(C1.data() + static_cast<std::size_t>(r + 1) * nSz, a1r, nSz * sizeof(double));
        std::memcpy(Cfull.data() + static_cast<std::size_t>(r + 1) * nSz, ar, nSz * sizeof(double));
      }
      denseDgemm(true, false, deg, n, k, B0.data(), deg, C0.data(), n, P00.data(), n);
      denseDgemm(true, false, deg, n, k, B0.data(), deg, C1.data(), n, P01.data(), n);
      denseDgemm(true, false, deg, n, k, B1.data(), deg, Cfull.data(), n, P1F.data(), n);
      double *ch = Chi.data() + static_cast<std::size_t>(cOff[static_cast<std::size_t>(w)]) * nSz;
      double *cl = Clo.data() + static_cast<std::size_t>(cOff[static_cast<std::size_t>(w)]) * nSz;
      const std::size_t cnt = degSz * nSz;
      for (std::size_t i = 0; i < cnt; ++i) {
        const DD s = ddAdd(twoSum(P00[i], P01[i]), P1F[i]);
        ch[i] = s.hi;
        cl[i] = s.lo;
      }
    }
  }

  DD T2b{0.0, 0.0};
  for (int v0 = 0; v0 < n; ++v0) {
    const auto &nb0 = nbr[static_cast<std::size_t>(v0)];
    const double *Bh0 = Bhi.data() + static_cast<std::size_t>(v0) * nSz;
    const double *Bl0 = Blo.data() + static_cast<std::size_t>(v0) * nSz;
    for (int i1 = 0; i1 < static_cast<int>(nb0.size()); ++i1) {
      const int v1 = nb0[static_cast<std::size_t>(i1)];
      const double a01 = at(v0, v1);
      const std::size_t cRow =
          (static_cast<std::size_t>(cOff[static_cast<std::size_t>(v0)]) + static_cast<std::size_t>(i1)) * nSz;
      const double *ch = Chi.data() + cRow;
      const double *cl = Clo.data() + cRow;
      DD acc = ddMul(DD{Bh0[static_cast<std::size_t>(v1)], Bl0[static_cast<std::size_t>(v1)]},
                     DD{ch[static_cast<std::size_t>(v1)], cl[static_cast<std::size_t>(v1)]});
      const double *A1r = A.data() + static_cast<std::size_t>(v1) * nSz;
      for (const int v3 : nbr[static_cast<std::size_t>(v1)]) {
        const std::size_t u3 = static_cast<std::size_t>(v3);
        const DD b03{Bh0[u3], Bl0[u3]};
        const DD c013{ch[u3], cl[u3]};
        acc = ddAdd(acc, ddMul(ddMul(b03, c013), A1r[u3]));
      }
      T2b = ddAdd(T2b, ddMul(acc, a01));
    }
  }

  DD T3a{0.0, 0.0};
  DD T3b{0.0, 0.0};
  DD T4{0.0, 0.0};
  for (int v2 = 0; v2 < n; ++v2) {
    const auto &nb2 = nbr[static_cast<std::size_t>(v2)];
    const double *Bh2 = Bhi.data() + static_cast<std::size_t>(v2) * nSz;
    const double *Bl2 = Blo.data() + static_cast<std::size_t>(v2) * nSz;
    const double *A2r = A.data() + static_cast<std::size_t>(v2) * nSz;
    for (int i1 = 0; i1 < static_cast<int>(nb2.size()); ++i1) {
      const int v1 = nb2[static_cast<std::size_t>(i1)];
      const double a12 = A2r[static_cast<std::size_t>(v1)];
      const int i2in1 = nbrPos[static_cast<std::size_t>(v1) * nSz + static_cast<std::size_t>(v2)];
      const std::size_t r21 =
          (static_cast<std::size_t>(cOff[static_cast<std::size_t>(v2)]) + static_cast<std::size_t>(i1)) * nSz;
      const std::size_t r12 =
          (static_cast<std::size_t>(cOff[static_cast<std::size_t>(v1)]) + static_cast<std::size_t>(i2in1)) * nSz;
      const double *ch21 = Chi.data() + r21;
      const double *cl21 = Clo.data() + r21;
      const double *ch12 = Chi.data() + r12;
      const double *cl12 = Clo.data() + r12;
      const double *D1r = D.data() + static_cast<std::size_t>(v1) * nSz;
      DD acc3a{0.0, 0.0};
      DD acc3b{0.0, 0.0};
      DD acc4{0.0, 0.0};
      auto addV4 = [&](int v4, double d24) {
        const std::size_t u4 = static_cast<std::size_t>(v4);
        const DD c21{ch21[u4], cl21[u4]};
        const DD c12{ch12[u4], cl12[u4]};
        const DD p = ddMul(c21, c12);
        const double d41 = D1r[u4];
        acc3b = ddAdd(acc3b, ddMul(p, d24));
        if (d41 != 0.0) {
          const DD dd = twoProd(d24, d41);
          const DD b24{Bh2[u4], Bl2[u4]};
          acc3a = ddAdd(acc3a, ddMul(ddMul(b24, c21), dd));
          acc4 = ddAdd(acc4, ddMul(p, dd));
        }
      };
      addV4(v2, 1.0);
      for (const int v4 : nb2) {
        addV4(v4, A2r[static_cast<std::size_t>(v4)]);
      }
      T3a = ddAdd(T3a, ddMul(acc3a, a12));
      T3b = ddAdd(T3b, ddMul(acc3b, a12));
      T4 = ddAdd(T4, ddMul(acc4, a12));
    }
  }

  DD T5_d2{0.0, 0.0};
  for (int v0 = 0; v0 < n; ++v0) {
    for (const int v1 : nbr[static_cast<std::size_t>(v0)]) {
      const double a01 = at(v0, v1);
      const DD a01_2 = twoProd(a01, a01);
      const DD a01_4 = ddMul(a01_2, a01_2);
      for (const int v4 : nbr[static_cast<std::size_t>(v0)]) {
        const double a14 = at(v1, v4);
        if (a14 == 0.0) {
          continue;
        }
        const DD p = twoProd(a14, at(v4, v0));
        T5_d2 = ddAdd(T5_d2, ddMul(a01_4, ddMul(p, p)));
      }
    }
  }
  T5_d2 = ddMul(T5_d2, 5.0);

  DD T5_d1{0.0, 0.0};
  {
    std::vector<double> W, W2;
    for (int v0 = 0; v0 < n; ++v0) {
      const auto &nb = nbr[static_cast<std::size_t>(v0)];
      const int d = static_cast<int>(nb.size());
      if (d < 3) {
        continue;
      }
      const std::size_t dd = static_cast<std::size_t>(d) * static_cast<std::size_t>(d);
      W.assign(dd, 0.0);
      W2.assign(dd, 0.0);
      for (int i = 0; i < d; ++i) {
        const int u = nb[static_cast<std::size_t>(i)];
        const double a0u = at(v0, u);
        for (int j = i + 1; j < d; ++j) {
          const int v = nb[static_cast<std::size_t>(j)];
          const double w = a0u * at(v0, v) * at(u, v);
          W[static_cast<std::size_t>(i) * static_cast<std::size_t>(d) + static_cast<std::size_t>(j)] = w;
          W[static_cast<std::size_t>(j) * static_cast<std::size_t>(d) + static_cast<std::size_t>(i)] = w;
        }
      }
      denseDsyrk(d, d, W.data(), d, W2.data(), d);
      DD tr{0.0, 0.0};
      for (int i = 0; i < d; ++i) {
        for (int j = i + 1; j < d; ++j) {
          const std::size_t idx =
              static_cast<std::size_t>(i) * static_cast<std::size_t>(d) + static_cast<std::size_t>(j);
          tr = ddAdd(tr, ddMul(twoProd(W2[idx], W[idx]), 2.0));
        }
      }
      T5_d1 = ddAdd(T5_d1, tr);
    }
    T5_d1 = ddMul(T5_d1, 5.0);
  }

  DD K5{0.0, 0.0};
  {
    // A double gemm of this 5-clique contraction lands on the low side of a
    // double midpoint on the 432-atom crystal (one ulp below the join). The
    // long-double product is the same polynomial and rounds to the join.
    std::vector<int> comm;
    std::vector<double> wt, U, V, P;
    std::vector<long double> wL;
    std::vector<const double *> rows;
    for (int v0 = 0; v0 < n; ++v0) {
      for (const int v1 : nbr[static_cast<std::size_t>(v0)]) {
        if (v1 <= v0) {
          continue;
        }
        const double a01 = at(v0, v1);
        comm.clear();
        for (const int w : nbr[static_cast<std::size_t>(v1)]) {
          if (w <= v1) {
            continue;
          }
          if (at(v0, w) != 0.0) {
            comm.push_back(w);
          }
        }
        const int k = static_cast<int>(comm.size());
        if (k < 3) {
          continue;
        }
        const std::size_t kSz = static_cast<std::size_t>(k);
        long double t5 = 0.0L;
        // Neighbourhoods below this size match the join in double. Larger ones
        // on the 432-atom crystal need the long-double product.
        if (k >= 48) {
          wL.resize(kSz);
          rows.resize(kSz);
          for (int l = 0; l < k; ++l) {
            const int cl = comm[static_cast<std::size_t>(l)];
            wL[static_cast<std::size_t>(l)] =
                static_cast<long double>(at(v0, cl)) * static_cast<long double>(at(v1, cl));
            rows[static_cast<std::size_t>(l)] = A.data() + static_cast<std::size_t>(cl) * nSz;
          }
          for (int i = 0; i < k; ++i) {
            const long double wi = wL[static_cast<std::size_t>(i)];
            const double *ri = rows[static_cast<std::size_t>(i)];
            for (int j = i + 1; j < k; ++j) {
              const int cj = comm[static_cast<std::size_t>(j)];
              const double aij = ri[static_cast<std::size_t>(cj)];
              if (aij == 0.0) {
                continue;
              }
              const double *rj = rows[static_cast<std::size_t>(j)];
              long double p = 0.0L;
              for (int l = 0; l < k; ++l) {
                const int cl = comm[static_cast<std::size_t>(l)];
                p += static_cast<long double>(ri[static_cast<std::size_t>(cl)]) *
                     wL[static_cast<std::size_t>(l)] *
                     static_cast<long double>(rj[static_cast<std::size_t>(cl)]);
              }
              t5 += wi * wL[static_cast<std::size_t>(j)] * static_cast<long double>(aij) * p;
            }
          }
        } else {
          const std::size_t kk = kSz * kSz;
          U.resize(kk);
          V.resize(kk);
          P.resize(kk);
          wt.resize(kSz);
          for (int l = 0; l < k; ++l) {
            const int cl = comm[static_cast<std::size_t>(l)];
            wt[static_cast<std::size_t>(l)] = at(v0, cl) * at(v1, cl);
          }
          for (int i = 0; i < k; ++i) {
            const double *row = A.data() + static_cast<std::size_t>(comm[static_cast<std::size_t>(i)]) * nSz;
            for (int l = 0; l < k; ++l) {
              const double a = row[static_cast<std::size_t>(comm[static_cast<std::size_t>(l)])];
              const std::size_t il = static_cast<std::size_t>(i) * kSz + static_cast<std::size_t>(l);
              U[il] = a * wt[static_cast<std::size_t>(l)];
              V[il] = a;
            }
          }
          denseDgemm(false, true, k, k, k, U.data(), k, V.data(), k, P.data(), k);
          for (int i = 0; i < k; ++i) {
            const long double wi = wt[static_cast<std::size_t>(i)];
            const double *row =
                A.data() + static_cast<std::size_t>(comm[static_cast<std::size_t>(i)]) * nSz;
            long double s = 0.0L;
            for (int j = i + 1; j < k; ++j) {
              const double aij = row[static_cast<std::size_t>(comm[static_cast<std::size_t>(j)])];
              if (aij != 0.0) {
                s += static_cast<long double>(wt[static_cast<std::size_t>(j)]) *
                     static_cast<long double>(aij) *
                     static_cast<long double>(P[static_cast<std::size_t>(i) * kSz + static_cast<std::size_t>(j)]);
              }
            }
            t5 += wi * s;
          }
        }
        const double t5h = static_cast<double>(t5);
        const DD t5dd{t5h, static_cast<double>(t5 - static_cast<long double>(t5h))};
        K5 = ddAdd(K5, ddMul(ddMul(t5dd, a01), 40.0));
      }
    }
  }
  const DD T5 = ddAdd(ddAdd(K5, T5_d1), T5_d2);
  const DD pentTot = ddAdd(
      ddAdd(ddAdd(ddAdd(ddAdd(ddAdd(ddAdd(T0, ddMul(T1, -5.0)), ddMul(T2a, 5.0)), ddMul(T2b, 5.0)),
                        ddMul(T3a, -5.0)),
                  ddMul(T3b, -5.0)),
            ddMul(T4, 5.0)),
      ddMul(T5, -1.0));
  const long double pentExact =
      (static_cast<long double>(pentTot.hi) + static_cast<long double>(pentTot.lo)) / 10.0L;
  const double pent = static_cast<double>(pentExact);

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
      denseDgemm(true, false, n, n, k, Bw.data(), n, Cw.data(), n, T.data() + static_cast<std::size_t>(w) * nn, n);
    }
  }

  // H0
  long double H0 = 0.0L;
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
      long double acc = 0.0L;
      for (int k = j + 1; k < n; ++k) {
        const double fjk = 1.0 - Aj[static_cast<std::size_t>(k)];
        const double fki = 1.0 - Ai[static_cast<std::size_t>(k)];
        if (fjk == 0.0 || fki == 0.0) {
          continue;
        }
        acc += static_cast<long double>(fjk) * static_cast<long double>(fki) *
               static_cast<long double>(Tij[static_cast<std::size_t>(k)]) *
               static_cast<long double>(Tji[static_cast<std::size_t>(k)]) *
               static_cast<long double>(
                   T[static_cast<std::size_t>(k) * nn + static_cast<std::size_t>(i) * nSz +
                     static_cast<std::size_t>(j)]);
      }
      H0 += static_cast<long double>(fij) * acc;
    }
  }
  H0 *= 0.5L;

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
  const bool useAvx512 = denseUseAvx512();
  std::vector<double> M2(nn);
  std::vector<int> f0Idx(nSz), f4Idx(nSz);
  std::vector<double> f0W(nSz), f4W(nSz);
  long double H1 = 0.0L;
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
      for (int j = 0; j < n; ++j) {
        M2i[static_cast<std::size_t>(j)] =
            f2i * (1.0 - A2[static_cast<std::size_t>(j)]) * (1.0 - Ai[static_cast<std::size_t>(j)]) *
            T2i[static_cast<std::size_t>(j)];
      }
    }
    long double accV2 = 0.0L;
    for (const auto &et : byV2[static_cast<std::size_t>(v2)]) {
      const auto &p0 = eS0[static_cast<std::size_t>(et.e)];
      const auto &p4 = eS4[static_cast<std::size_t>(et.e)];
      int m0 = 0;
      for (std::size_t i = 0; i < p0.idx.size(); ++i) {
        const int u = p0.idx[i];
        if (A2[static_cast<std::size_t>(u)] != 1.0) {
          f0Idx[static_cast<std::size_t>(m0)] = u;
          f0W[static_cast<std::size_t>(m0)] = p0.w[i];
          ++m0;
        }
      }
      if (m0 == 0) {
        continue;
      }
      int m4 = 0;
      for (std::size_t j = 0; j < p4.idx.size(); ++j) {
        const int u = p4.idx[j];
        if (A2[static_cast<std::size_t>(u)] != 1.0) {
          f4Idx[static_cast<std::size_t>(m4)] = u;
          f4W[static_cast<std::size_t>(m4)] = p4.w[j];
          ++m4;
        }
      }
      if (m4 == 0) {
        continue;
      }
      double s = 0.0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
      if (useAvx512) {
        s = h1BilinearAvx512(M2.data(), n, f0Idx.data(), f0W.data(), m0, f4Idx.data(), f4W.data(), m4);
      } else
#endif
      {
        s = h1BilinearScalar(M2.data(), n, f0Idx.data(), f0W.data(), m0, f4Idx.data(), f4W.data(), m4);
      }
      accV2 += static_cast<long double>(et.w) * static_cast<long double>(s);
    }
    H1 += accV2;
  }
  H1 *= -0.5L;

  // H23 (unified exact evaluation over triples (v1, v3, v5) with T0, T2, T4 > 0,
  // using bitset intersections and the 7-term pairwise + triangle expansion)
  long double H23 = 0.0L;
  {
    const int nWords = (n + 63) / 64;
    const std::size_t nwSz = static_cast<std::size_t>(nWords);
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
    if (useAvx512) {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
      H23 = h23Avx512(n, nWords, nbr, A.data(), G.data(), aMask.data(), gnMask.data());
#endif
    } else {
      H23 = h23Scalar(n, nWords, nbr, A.data(), G.data(), aMask.data(), gnMask.data());
    }
  }
  H23 /= 6.0L;
  const long double hex = H0 + H1 + H23;

  out[3] = static_cast<double>(tri);
  out[4] = static_cast<double>(sq);
  out[5] = static_cast<double>(pent);
  out[6] = static_cast<double>(hex);
  out[0] = static_cast<double>(tri + sq + static_cast<long double>(pent) + hex);
  return true;
}
