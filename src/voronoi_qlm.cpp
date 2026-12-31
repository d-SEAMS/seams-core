//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <voronoi_qlm.hpp>

#include <cpu_features.hpp>
#include <generic.hpp>
#include <neighbours.hpp>
#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif
#include <region_errors.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

// A buffer that lives with the thread, moved onto the stack for the call so
// the site loop addresses it like any other local.
template <typename T>
struct TlsSlot {
  T &slot;
  T buf;
  explicit TlsSlot(T &slot) : slot(slot), buf(std::move(slot)) {}
  ~TlsSlot() { slot = std::move(buf); }
  T &get() { return buf; }
  TlsSlot(const TlsSlot &) = delete;
  TlsSlot &operator=(const TlsSlot &) = delete;
};

// Adjacent faces can compute a shared intersection from opposite directions.
constexpr double kIntersectionMergeUlps = 64.0;
// Scale the plane comparison by the offset and the maximum projection.
constexpr double kPlaneComparisonUlps = 32.0;
// Reject vanishing exported facets at the scale of the total surface area.
constexpr double kFaceAreaUlps = 32.0;
// Steinhardt weights omit facets negligible relative to the surface area.
constexpr double kMinWeightAreaFraction = 1e-9;
// Leave a margin inside the one-image radius for the fractional wrap.
constexpr double kOneImageSafetyFraction = 1.0 - 1e-12;
// Reserve room for signed differences and sums of lattice indices.
constexpr double kMaxImageIndex = std::numeric_limits<int>::max() / 4.0;
constexpr int kMinParallelSites = 128;
// Growth amortizes the cost of rebuilding the candidate lists.
constexpr double kRadiusGrowthFactor = 1.5;

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#if defined(__clang__)
#define SEAMS_AVX2_NOFMA [[gnu::target("avx2")]]
#define SEAMS_AVX512_NOFMA [[gnu::target("avx512f,avx512dq")]]
#pragma clang fp contract(off)
#else
#define SEAMS_AVX2_NOFMA \
  [[gnu::target("avx2"), gnu::optimize("fp-contract=off")]]
#define SEAMS_AVX512_NOFMA \
  [[gnu::target("avx512f,avx512dq"), gnu::optimize("fp-contract=off")]]
#endif

// Four distances at a time.
// The baseline build has no AVX2, so this function carries its own target.
// The products stay separate so each squared distance rounds as the
// scalar form does. The caller keeps a scalar tail.
SEAMS_AVX2_NOFMA int orthoShell4(
    const double *xs, const double *ys, const double *zs, const int *ids,
    int span,
    double siteX, double siteY, double siteZ, double xShift, double yShift,
    double zShift, double inner2, double outer2, int *hitId, double *hitX,
    double *hitY, double *hitZ, double *hitD2, int hitCap) {
  const __m256d sx = _mm256_set1_pd(siteX - xShift);
  const __m256d sy = _mm256_set1_pd(siteY - yShift);
  const __m256d sz = _mm256_set1_pd(siteZ - zShift);
  const __m256d lo = _mm256_set1_pd(inner2);
  const __m256d hi = _mm256_set1_pd(outer2);
  int kept = 0;
  int i = 0;
  for (; i + 4 <= span; i += 4) {
    const __m256d vx = _mm256_sub_pd(sx, _mm256_loadu_pd(xs + i));
    const __m256d vy = _mm256_sub_pd(sy, _mm256_loadu_pd(ys + i));
    const __m256d vz = _mm256_sub_pd(sz, _mm256_loadu_pd(zs + i));
    const __m256d d2 = _mm256_add_pd(
        _mm256_add_pd(_mm256_mul_pd(vx, vx), _mm256_mul_pd(vy, vy)),
        _mm256_mul_pd(vz, vz));
    const __m256d inside = _mm256_and_pd(_mm256_cmp_pd(d2, lo, _CMP_GT_OQ),
                                         _mm256_cmp_pd(d2, hi, _CMP_LE_OQ));
    int mask = _mm256_movemask_pd(inside);
    if (mask == 0) {
      continue;
    }
    alignas(32) double lx[4], ly[4], lz[4], ld2[4];
    _mm256_store_pd(lx, vx);
    _mm256_store_pd(ly, vy);
    _mm256_store_pd(lz, vz);
    _mm256_store_pd(ld2, d2);
    while (mask != 0) {
      const int lane = __builtin_ctz(static_cast<unsigned>(mask));
      mask &= mask - 1;
      if (kept >= hitCap) {
        return kept;
      }
      hitId[kept] = ids[i + lane];
      hitX[kept] = lx[lane];
      hitY[kept] = ly[lane];
      hitZ[kept] = lz[lane];
      hitD2[kept] = ld2[lane];
      ++kept;
    }
  }
  return kept;
}

// Four plane sides at a time, including the padded tail.
// The products stay separate so each side rounds as the scalar form does.
// Returns the first vertex past the given band, or -1 when none is past it.
// A side inside the band stays as computed.
SEAMS_AVX2_NOFMA int edgeSides4(
    const double *xs, const double *ys, const double *zs, double *sides,
    int count, double nx, double ny, double nz, double rhs, double tolerance,
    bool &marginal) {
  const __m256d vnx = _mm256_set1_pd(nx);
  const __m256d vny = _mm256_set1_pd(ny);
  const __m256d vnz = _mm256_set1_pd(nz);
  const __m256d vrhs = _mm256_set1_pd(rhs);
  const __m256d hi = _mm256_set1_pd(tolerance);
  const __m256d lo = _mm256_set1_pd(-tolerance);
  int seedOut = -1;
  const int padded = (count + 3) & ~3;
  for (int i = 0; i < padded; i += 4) {
    const __m256d px = _mm256_mul_pd(vnx, _mm256_load_pd(xs + i));
    const __m256d py = _mm256_mul_pd(vny, _mm256_load_pd(ys + i));
    const __m256d pz = _mm256_mul_pd(vnz, _mm256_load_pd(zs + i));
    __m256d s = _mm256_sub_pd(_mm256_add_pd(_mm256_add_pd(px, py), pz), vrhs);
    const int live = count - i >= 4 ? 15 : ((1 << (count - i)) - 1);
    const int out =
        _mm256_movemask_pd(_mm256_cmp_pd(s, hi, _CMP_GT_OQ)) & live;
    const __m256d mid = _mm256_and_pd(_mm256_cmp_pd(s, lo, _CMP_GE_OQ),
                                      _mm256_cmp_pd(s, hi, _CMP_LE_OQ));
    const int midMask = _mm256_movemask_pd(mid) & live;
    if (midMask != 0) {
      marginal = true;
    }
    _mm256_store_pd(sides + i, s);
    if (out != 0 && seedOut < 0) {
      seedOut = i + __builtin_ctz(static_cast<unsigned>(out));
    }
  }
  return seedOut;
}

// Classify stored sides again with the exact plane tolerance.
[[gnu::target("avx2")]] int edgeSidesAgain4(double *sides, int count,
                                            double tolerance, bool &marginal) {
  const __m256d hi = _mm256_set1_pd(tolerance);
  const __m256d lo = _mm256_set1_pd(-tolerance);
  const __m256d zero = _mm256_setzero_pd();
  int seedOut = -1;
  marginal = false;
  const int padded = (count + 3) & ~3;
  for (int i = 0; i < padded; i += 4) {
    __m256d s = _mm256_load_pd(sides + i);
    const int live = count - i >= 4 ? 15 : ((1 << (count - i)) - 1);
    const int out =
        _mm256_movemask_pd(_mm256_cmp_pd(s, hi, _CMP_GT_OQ)) & live;
    const __m256d mid = _mm256_and_pd(_mm256_cmp_pd(s, lo, _CMP_GE_OQ),
                                      _mm256_cmp_pd(s, hi, _CMP_LE_OQ));
    const int midMask = _mm256_movemask_pd(mid) & live;
    if (midMask != 0) {
      marginal = true;
      s = _mm256_blendv_pd(s, zero, mid);
    }
    _mm256_store_pd(sides + i, s);
    if (out != 0 && seedOut < 0) {
      seedOut = i + __builtin_ctz(static_cast<unsigned>(out));
    }
  }
  return seedOut;
}

// Hull bounds and enclosing radius squared over padded vertex lanes.
SEAMS_AVX2_NOFMA void edgeHull4(
    const double *xs, const double *ys, const double *zs, int count,
    double &lo0, double &lo1, double &lo2, double &hi0, double &hi1,
    double &hi2, double &nrad) {
  __m256d minX = _mm256_load_pd(xs);
  __m256d maxX = minX;
  __m256d minY = _mm256_load_pd(ys);
  __m256d maxY = minY;
  __m256d minZ = _mm256_load_pd(zs);
  __m256d maxZ = minZ;
  __m256d maxR = _mm256_add_pd(
      _mm256_add_pd(_mm256_mul_pd(minX, minX), _mm256_mul_pd(minY, minY)),
      _mm256_mul_pd(minZ, minZ));
  const int padded = (count + 3) & ~3;
  for (int i = 4; i < padded; i += 4) {
    const __m256d px = _mm256_load_pd(xs + i);
    const __m256d py = _mm256_load_pd(ys + i);
    const __m256d pz = _mm256_load_pd(zs + i);
    minX = _mm256_min_pd(minX, px);
    maxX = _mm256_max_pd(maxX, px);
    minY = _mm256_min_pd(minY, py);
    maxY = _mm256_max_pd(maxY, py);
    minZ = _mm256_min_pd(minZ, pz);
    maxZ = _mm256_max_pd(maxZ, pz);
    const __m256d r2 = _mm256_add_pd(
        _mm256_add_pd(_mm256_mul_pd(px, px), _mm256_mul_pd(py, py)),
        _mm256_mul_pd(pz, pz));
    maxR = _mm256_max_pd(maxR, r2);
  }
  alignas(32) double buf[4];
  _mm256_store_pd(buf, minX);
  lo0 = std::min(std::min(buf[0], buf[1]), std::min(buf[2], buf[3]));
  _mm256_store_pd(buf, maxX);
  hi0 = std::max(std::max(buf[0], buf[1]), std::max(buf[2], buf[3]));
  _mm256_store_pd(buf, minY);
  lo1 = std::min(std::min(buf[0], buf[1]), std::min(buf[2], buf[3]));
  _mm256_store_pd(buf, maxY);
  hi1 = std::max(std::max(buf[0], buf[1]), std::max(buf[2], buf[3]));
  _mm256_store_pd(buf, minZ);
  lo2 = std::min(std::min(buf[0], buf[1]), std::min(buf[2], buf[3]));
  _mm256_store_pd(buf, maxZ);
  hi2 = std::max(std::max(buf[0], buf[1]), std::max(buf[2], buf[3]));
  _mm256_store_pd(buf, maxR);
  nrad = std::max(std::max(buf[0], buf[1]), std::max(buf[2], buf[3]));
}


// List the slots a cut removed, four lanes at a time.
[[gnu::target("avx2")]] int edgeDead4(const double *sides, const std::uint8_t *deg,
                                      int count, int *dead) {
  const __m256d zero = _mm256_setzero_pd();
  int nDead = 0;
  int i = 0;
  for (; i + 4 <= count; i += 4) {
    const __m256d s = _mm256_loadu_pd(sides + i);
    unsigned bits = static_cast<unsigned>(
        _mm256_movemask_pd(_mm256_cmp_pd(s, zero, _CMP_GT_OQ)));
    bits |= static_cast<unsigned>(deg[i] < 3);
    bits |= static_cast<unsigned>(deg[i + 1] < 3) << 1;
    bits |= static_cast<unsigned>(deg[i + 2] < 3) << 2;
    bits |= static_cast<unsigned>(deg[i + 3] < 3) << 3;
    while (bits != 0) {
      const int lane = __builtin_ctz(bits);
      dead[nDead++] = i + lane;
      bits &= bits - 1;
    }
  }
  for (; i < count; ++i) {
    if (deg[i] < 3 || sides[i] > 0.0) {
      dead[nDead++] = i;
    }
  }
  return nDead;
}

// Four shell distances at a time, then the kept-cell hull.
// The squared distance is summed as the scalar caller sums it.
// A plane the kept cell already misses is left out of the hits.
SEAMS_AVX2_NOFMA int orthoShellHull4(
    const double *xs, const double *ys, const double *zs, const int *ids,
    int span,
    double siteX, double siteY, double siteZ, double xShift, double yShift,
    double zShift, double inner2, double outer2,
    const double *lower, const double *upper, double ulp,
    int *hitId, double *hitX, double *hitY, double *hitZ, double *hitD2,
    int hitCap) {
  const __m256d sx = _mm256_set1_pd(siteX - xShift);
  const __m256d sy = _mm256_set1_pd(siteY - yShift);
  const __m256d sz = _mm256_set1_pd(siteZ - zShift);
  const __m256d lo = _mm256_set1_pd(inner2);
  const __m256d hi = _mm256_set1_pd(outer2);
  const __m256d zero = _mm256_setzero_pd();
  const __m256d half = _mm256_set1_pd(0.5);
  const __m256d absMask =
      _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fffffffffffffffLL));
  const __m256d lx0 = _mm256_set1_pd(lower[0]);
  const __m256d ly0 = _mm256_set1_pd(lower[1]);
  const __m256d lz0 = _mm256_set1_pd(lower[2]);
  const __m256d ux0 = _mm256_set1_pd(upper[0]);
  const __m256d uy0 = _mm256_set1_pd(upper[1]);
  const __m256d uz0 = _mm256_set1_pd(upper[2]);
  const __m256d eps = _mm256_set1_pd(ulp);
  int kept = 0;
  int i = 0;
  for (; i + 4 <= span; i += 4) {
    const __m256d vx = _mm256_sub_pd(sx, _mm256_loadu_pd(xs + i));
    const __m256d vy = _mm256_sub_pd(sy, _mm256_loadu_pd(ys + i));
    const __m256d vz = _mm256_sub_pd(sz, _mm256_loadu_pd(zs + i));
    const __m256d d2 = _mm256_add_pd(
        _mm256_add_pd(_mm256_mul_pd(vx, vx), _mm256_mul_pd(vy, vy)),
        _mm256_mul_pd(vz, vz));
    const __m256d inside = _mm256_and_pd(_mm256_cmp_pd(d2, lo, _CMP_GT_OQ),
                                         _mm256_cmp_pd(d2, hi, _CMP_LE_OQ));
    int mask = _mm256_movemask_pd(inside);
    if (mask == 0) {
      continue;
    }
    const __m256d squared = d2;
    const __m256d supx =
        _mm256_blendv_pd(lx0, ux0, _mm256_cmp_pd(vx, zero, _CMP_GE_OQ));
    const __m256d supy =
        _mm256_blendv_pd(ly0, uy0, _mm256_cmp_pd(vy, zero, _CMP_GE_OQ));
    const __m256d supz =
        _mm256_blendv_pd(lz0, uz0, _mm256_cmp_pd(vz, zero, _CMP_GE_OQ));
    const __m256d rhs = _mm256_mul_pd(half, squared);
    const __m256d px = _mm256_mul_pd(vx, supx);
    const __m256d py = _mm256_mul_pd(vy, supy);
    const __m256d pz = _mm256_mul_pd(vz, supz);
    const __m256d scale = _mm256_add_pd(
        _mm256_add_pd(_mm256_add_pd(rhs, _mm256_and_pd(px, absMask)),
                      _mm256_and_pd(py, absMask)),
        _mm256_and_pd(pz, absMask));
    const __m256d support = _mm256_add_pd(_mm256_add_pd(px, py), pz);
    const __m256d limit = _mm256_sub_pd(rhs, _mm256_mul_pd(eps, scale));
    const __m256d miss = _mm256_cmp_pd(support, limit, _CMP_LT_OQ);
    mask &= ~_mm256_movemask_pd(miss) & 0xf;
    if (mask == 0) {
      continue;
    }
    alignas(32) double lx[4], ly[4], lz[4], ld[4];
    _mm256_store_pd(lx, vx);
    _mm256_store_pd(ly, vy);
    _mm256_store_pd(lz, vz);
    _mm256_store_pd(ld, d2);
    for (int lane = 0; lane < 4; ++lane) {
      if ((mask & (1 << lane)) == 0) {
        continue;
      }
      if (kept >= hitCap) {
        return kept;
      }
      hitId[kept] = ids[i + lane];
      hitX[kept] = lx[lane];
      hitY[kept] = ly[lane];
      hitZ[kept] = lz[lane];
      hitD2[kept] = ld[lane];
      ++kept;
    }
  }
  return kept;
}

// Eight distances at a time.
// The products stay separate so each squared distance rounds as the
// scalar form does.
SEAMS_AVX512_NOFMA int orthoShell8(
    const double *xs, const double *ys, const double *zs, const int *ids,
    int span,
    double siteX, double siteY, double siteZ, double xShift, double yShift,
    double zShift, double inner2, double outer2, int *hitId, double *hitX,
    double *hitY, double *hitZ, double *hitD2, int hitCap) {
  const __m512d sx = _mm512_set1_pd(siteX - xShift);
  const __m512d sy = _mm512_set1_pd(siteY - yShift);
  const __m512d sz = _mm512_set1_pd(siteZ - zShift);
  const __m512d lo = _mm512_set1_pd(inner2);
  const __m512d hi = _mm512_set1_pd(outer2);
  int kept = 0;
  for (int i = 0; i + 8 <= span; i += 8) {
    const __m512d vx = _mm512_sub_pd(sx, _mm512_loadu_pd(xs + i));
    const __m512d vy = _mm512_sub_pd(sy, _mm512_loadu_pd(ys + i));
    const __m512d vz = _mm512_sub_pd(sz, _mm512_loadu_pd(zs + i));
    const __m512d d2 = _mm512_add_pd(
        _mm512_add_pd(_mm512_mul_pd(vx, vx), _mm512_mul_pd(vy, vy)),
        _mm512_mul_pd(vz, vz));
    unsigned mask = static_cast<unsigned>(
        _mm512_cmp_pd_mask(d2, lo, _CMP_GT_OQ) &
        _mm512_cmp_pd_mask(d2, hi, _CMP_LE_OQ));
    if (mask == 0) {
      continue;
    }
    alignas(64) double lx[8], ly[8], lz[8], ld2[8];
    _mm512_store_pd(lx, vx);
    _mm512_store_pd(ly, vy);
    _mm512_store_pd(lz, vz);
    _mm512_store_pd(ld2, d2);
    while (mask != 0) {
      const int lane = __builtin_ctz(mask);
      mask &= mask - 1;
      if (kept >= hitCap) {
        return kept;
      }
      hitId[kept] = ids[i + lane];
      hitX[kept] = lx[lane];
      hitY[kept] = ly[lane];
      hitZ[kept] = lz[lane];
      hitD2[kept] = ld2[lane];
      ++kept;
    }
  }
  return kept;
}

// Eight plane sides at a time, including the padded tail.
// The products stay separate so each side rounds as the scalar form does.
// Returns the first vertex past the given band, or -1 when none is past it.
// A side inside the band stays as computed.
SEAMS_AVX512_NOFMA int edgeSides8(
    const double *xs, const double *ys, const double *zs, double *sides,
    int count, double nx, double ny, double nz, double rhs, double tolerance,
    bool &marginal) {
  const __m512d vnx = _mm512_set1_pd(nx);
  const __m512d vny = _mm512_set1_pd(ny);
  const __m512d vnz = _mm512_set1_pd(nz);
  const __m512d vrhs = _mm512_set1_pd(rhs);
  const __m512d hi = _mm512_set1_pd(tolerance);
  const __m512d lo = _mm512_set1_pd(-tolerance);
  int seedOut = -1;
  const int padded = (count + 7) & ~7;
  for (int i = 0; i < padded; i += 8) {
    const __m512d px = _mm512_mul_pd(vnx, _mm512_loadu_pd(xs + i));
    const __m512d py = _mm512_mul_pd(vny, _mm512_loadu_pd(ys + i));
    const __m512d pz = _mm512_mul_pd(vnz, _mm512_loadu_pd(zs + i));
    const __m512d s =
        _mm512_sub_pd(_mm512_add_pd(_mm512_add_pd(px, py), pz), vrhs);
    const unsigned live =
        count - i >= 8 ? 0xffu : ((1u << (count - i)) - 1u);
    const unsigned out =
        static_cast<unsigned>(_mm512_cmp_pd_mask(s, hi, _CMP_GT_OQ)) & live;
    const unsigned mid =
        static_cast<unsigned>(_mm512_cmp_pd_mask(s, lo, _CMP_GE_OQ) &
                              _mm512_cmp_pd_mask(s, hi, _CMP_LE_OQ)) &
        live;
    if (mid != 0) {
      marginal = true;
    }
    _mm512_storeu_pd(sides + i, s);
    if (out != 0 && seedOut < 0) {
      seedOut = i + __builtin_ctz(out);
    }
  }
  return seedOut;
}

// Classify stored sides again with the exact plane tolerance, eight at a time.
SEAMS_AVX512_NOFMA int edgeSidesAgain8(double *sides, int count,
                                       double tolerance, bool &marginal) {
  const __m512d hi = _mm512_set1_pd(tolerance);
  const __m512d lo = _mm512_set1_pd(-tolerance);
  const __m512d zero = _mm512_setzero_pd();
  int seedOut = -1;
  marginal = false;
  const int padded = (count + 7) & ~7;
  for (int i = 0; i < padded; i += 8) {
    __m512d s = _mm512_loadu_pd(sides + i);
    const unsigned live =
        count - i >= 8 ? 0xffu : ((1u << (count - i)) - 1u);
    const unsigned out =
        static_cast<unsigned>(_mm512_cmp_pd_mask(s, hi, _CMP_GT_OQ)) & live;
    const unsigned mid =
        static_cast<unsigned>(_mm512_cmp_pd_mask(s, lo, _CMP_GE_OQ) &
                              _mm512_cmp_pd_mask(s, hi, _CMP_LE_OQ)) &
        live;
    if (mid != 0) {
      marginal = true;
      s = _mm512_mask_mov_pd(s, static_cast<__mmask8>(mid), zero);
    }
    _mm512_storeu_pd(sides + i, s);
    if (out != 0 && seedOut < 0) {
      seedOut = i + __builtin_ctz(out);
    }
  }
  return seedOut;
}

// Hull bounds and enclosing radius squared over padded vertex lanes.
SEAMS_AVX512_NOFMA void edgeHull8(
    const double *xs, const double *ys, const double *zs, int count,
    double &lo0, double &lo1, double &lo2, double &hi0, double &hi1,
    double &hi2, double &nrad) {
  __m512d minX = _mm512_loadu_pd(xs);
  __m512d maxX = minX;
  __m512d minY = _mm512_loadu_pd(ys);
  __m512d maxY = minY;
  __m512d minZ = _mm512_loadu_pd(zs);
  __m512d maxZ = minZ;
  __m512d maxR = _mm512_add_pd(
      _mm512_add_pd(_mm512_mul_pd(minX, minX), _mm512_mul_pd(minY, minY)),
      _mm512_mul_pd(minZ, minZ));
  const int padded = (count + 7) & ~7;
  for (int i = 8; i < padded; i += 8) {
    const __m512d px = _mm512_loadu_pd(xs + i);
    const __m512d py = _mm512_loadu_pd(ys + i);
    const __m512d pz = _mm512_loadu_pd(zs + i);
    minX = _mm512_min_pd(minX, px);
    maxX = _mm512_max_pd(maxX, px);
    minY = _mm512_min_pd(minY, py);
    maxY = _mm512_max_pd(maxY, py);
    minZ = _mm512_min_pd(minZ, pz);
    maxZ = _mm512_max_pd(maxZ, pz);
    const __m512d r2 = _mm512_add_pd(
        _mm512_add_pd(_mm512_mul_pd(px, px), _mm512_mul_pd(py, py)),
        _mm512_mul_pd(pz, pz));
    maxR = _mm512_max_pd(maxR, r2);
  }
  lo0 = _mm512_reduce_min_pd(minX);
  hi0 = _mm512_reduce_max_pd(maxX);
  lo1 = _mm512_reduce_min_pd(minY);
  hi1 = _mm512_reduce_max_pd(maxY);
  lo2 = _mm512_reduce_min_pd(minZ);
  hi2 = _mm512_reduce_max_pd(maxZ);
  nrad = _mm512_reduce_max_pd(maxR);
}

// List the slots a cut removed, eight lanes at a time.
SEAMS_AVX512_NOFMA int edgeDead8(const double *sides, const std::uint8_t *deg,
                                 int count, int *dead) {
  const __m512d zero = _mm512_setzero_pd();
  const __m128i three = _mm_set1_epi8(3);
  int nDead = 0;
  int i = 0;
  for (; i + 8 <= count; i += 8) {
    const __m512d s = _mm512_loadu_pd(sides + i);
    const __m128i d8 =
        _mm_loadl_epi64(reinterpret_cast<const __m128i *>(deg + i));
    const unsigned degBits =
        static_cast<unsigned>(_mm_movemask_epi8(_mm_cmplt_epi8(d8, three))) &
        0xffu;
    unsigned bits =
        static_cast<unsigned>(_mm512_cmp_pd_mask(s, zero, _CMP_GT_OQ)) |
        degBits;
    while (bits != 0) {
      const int lane = __builtin_ctz(bits);
      dead[nDead++] = i + lane;
      bits &= bits - 1;
    }
  }
  for (; i < count; ++i) {
    if (deg[i] < 3 || sides[i] > 0.0) {
      dead[nDead++] = i;
    }
  }
  return nDead;
}

// Eight shell distances at a time, then the kept-cell hull.
// The squared distance is summed as the scalar caller sums it.
// A plane the kept cell already misses is left out of the hits.
SEAMS_AVX512_NOFMA int orthoShellHull8(
    const double *xs, const double *ys, const double *zs, const int *ids,
    int span,
    double siteX, double siteY, double siteZ, double xShift, double yShift,
    double zShift, double inner2, double outer2,
    const double *lower, const double *upper, double ulp,
    int *hitId, double *hitX, double *hitY, double *hitZ, double *hitD2,
    int hitCap) {
  const __m512d sx = _mm512_set1_pd(siteX - xShift);
  const __m512d sy = _mm512_set1_pd(siteY - yShift);
  const __m512d sz = _mm512_set1_pd(siteZ - zShift);
  const __m512d lo = _mm512_set1_pd(inner2);
  const __m512d hi = _mm512_set1_pd(outer2);
  const __m512d zero = _mm512_setzero_pd();
  const __m512d half = _mm512_set1_pd(0.5);
  const __m512d absMask =
      _mm512_castsi512_pd(_mm512_set1_epi64(0x7fffffffffffffffLL));
  const __m512d lx0 = _mm512_set1_pd(lower[0]);
  const __m512d ly0 = _mm512_set1_pd(lower[1]);
  const __m512d lz0 = _mm512_set1_pd(lower[2]);
  const __m512d ux0 = _mm512_set1_pd(upper[0]);
  const __m512d uy0 = _mm512_set1_pd(upper[1]);
  const __m512d uz0 = _mm512_set1_pd(upper[2]);
  const __m512d eps = _mm512_set1_pd(ulp);
  int kept = 0;
  for (int i = 0; i + 8 <= span; i += 8) {
    const __m512d vx = _mm512_sub_pd(sx, _mm512_loadu_pd(xs + i));
    const __m512d vy = _mm512_sub_pd(sy, _mm512_loadu_pd(ys + i));
    const __m512d vz = _mm512_sub_pd(sz, _mm512_loadu_pd(zs + i));
    const __m512d d2 = _mm512_add_pd(
        _mm512_add_pd(_mm512_mul_pd(vx, vx), _mm512_mul_pd(vy, vy)),
        _mm512_mul_pd(vz, vz));
    unsigned mask = static_cast<unsigned>(
        _mm512_cmp_pd_mask(d2, lo, _CMP_GT_OQ) &
        _mm512_cmp_pd_mask(d2, hi, _CMP_LE_OQ));
    if (mask == 0) {
      continue;
    }
    const __m512d supx =
        _mm512_mask_blend_pd(_mm512_cmp_pd_mask(vx, zero, _CMP_GE_OQ), lx0, ux0);
    const __m512d supy =
        _mm512_mask_blend_pd(_mm512_cmp_pd_mask(vy, zero, _CMP_GE_OQ), ly0, uy0);
    const __m512d supz =
        _mm512_mask_blend_pd(_mm512_cmp_pd_mask(vz, zero, _CMP_GE_OQ), lz0, uz0);
    const __m512d rhs = _mm512_mul_pd(half, d2);
    const __m512d px = _mm512_mul_pd(vx, supx);
    const __m512d py = _mm512_mul_pd(vy, supy);
    const __m512d pz = _mm512_mul_pd(vz, supz);
    const __m512d scale = _mm512_add_pd(
        _mm512_add_pd(_mm512_add_pd(rhs, _mm512_and_pd(px, absMask)),
                      _mm512_and_pd(py, absMask)),
        _mm512_and_pd(pz, absMask));
    const __m512d support = _mm512_add_pd(_mm512_add_pd(px, py), pz);
    const __m512d limit = _mm512_sub_pd(rhs, _mm512_mul_pd(eps, scale));
    mask &= ~static_cast<unsigned>(
        _mm512_cmp_pd_mask(support, limit, _CMP_LT_OQ)) & 0xffu;
    if (mask == 0) {
      continue;
    }
    alignas(64) double lx[8], ly[8], lz[8], ld[8];
    _mm512_store_pd(lx, vx);
    _mm512_store_pd(ly, vy);
    _mm512_store_pd(lz, vz);
    _mm512_store_pd(ld, d2);
    for (int lane = 0; lane < 8; ++lane) {
      if ((mask & (1u << lane)) == 0) {
        continue;
      }
      if (kept >= hitCap) {
        return kept;
      }
      hitId[kept] = ids[i + lane];
      hitX[kept] = lx[lane];
      hitY[kept] = ly[lane];
      hitZ[kept] = lz[lane];
      hitD2[kept] = ld[lane];
      ++kept;
    }
  }
  return kept;
}
#if defined(__clang__)
#pragma clang fp contract(on)
#endif
#undef SEAMS_AVX2_NOFMA
#undef SEAMS_AVX512_NOFMA

#endif


struct MeasuredFace {
  int label = 0;
  double area = 0.0;
  double vol6 = 0.0;
  int vBegin = 0;
  int vCount = 0;
};

using Vec3 = std::array<double, 3>;
Vec3 subtract(const Vec3 &a, const Vec3 &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Vec3 cross(const Vec3 &a, const Vec3 &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

double dot(const Vec3 &a, const Vec3 &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

struct SearchBounds {
  Vec3 lower{};
  Vec3 upper{};

  void extend(const Vec3 &point) {
    for (std::size_t axis = 0; axis < point.size(); ++axis) {
      lower[axis] = std::min(lower[axis], point[axis]);
      upper[axis] = std::max(upper[axis], point[axis]);
    }
  }

  bool misses(const Vec3 &normal, double squaredDistance) const {
    const Vec3 support{normal[0] >= 0.0 ? upper[0] : lower[0],
                       normal[1] >= 0.0 ? upper[1] : lower[1],
                       normal[2] >= 0.0 ? upper[2] : lower[2]};
    const double rhs = 0.5 * squaredDistance;
    const double scale = rhs + std::abs(normal[0] * support[0]) +
                         std::abs(normal[1] * support[1]) + std::abs(normal[2] * support[2]);
    return dot(normal, support) < rhs -
        kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() * scale;
  }

  // Bound 2 * dot(d, v) - dot(d, d) above across bin displacements and hull.
  // A negative upper bound rules out every plane in the bin.
  bool binMisses(double dLo0, double dHi0, double dLo1, double dHi1,
                 double dLo2, double dHi2, double radiusSq) const {
    auto maxOne = [](double vLo, double vHi, double a, double b) {
      const double d0 = std::clamp(vLo, a, b);
      const double d1 = std::clamp(vHi, a, b);
      return std::max(d0 * (2.0 * vLo - d0), d1 * (2.0 * vHi - d1));
    };
    const double sum = maxOne(lower[0], upper[0], dLo0, dHi0) +
                       maxOne(lower[1], upper[1], dLo1, dHi1) +
                       maxOne(lower[2], upper[2], dLo2, dHi2);
    const double far2 = std::max(dLo0 * dLo0, dHi0 * dHi0) +
                        std::max(dLo1 * dLo1, dHi1 * dHi1) +
                        std::max(dLo2 * dLo2, dHi2 * dHi2);
    return sum < -1e-9 * (far2 + radiusSq);
  }

  // Upper bound of 2 * d * v - d * d on one axis.
  double axisBound(int axis, double dLo, double dHi) const {
    const double vLo = lower[static_cast<std::size_t>(axis)];
    const double vHi = upper[static_cast<std::size_t>(axis)];
    const double d0 = std::clamp(vLo, dLo, dHi);
    const double d1 = std::clamp(vHi, dLo, dHi);
    return std::max(d0 * (2.0 * vLo - d0), d1 * (2.0 * vHi - d1));
  }

  // Upper bound of 2 * d * v - d * d when d is free on one axis.
  double freeBound(int axis) const {
    const double vLo = lower[static_cast<std::size_t>(axis)];
    const double vHi = upper[static_cast<std::size_t>(axis)];
    const double m = std::max(std::abs(vLo), std::abs(vHi));
    return m * m;
  }

  // True when every displacement of this z slice misses the kept hull.
  bool sliceMisses(int axis, double dLo, double dHi, double outer2) const {
    double sum = axisBound(axis, dLo, dHi);
    for (int other = 0; other < 3; ++other) {
      if (other != axis) {
        sum += freeBound(other);
      }
    }
    const double far2 = std::max(dLo * dLo, dHi * dHi) + outer2;
    return sum < -1e-9 * (far2 + 1.0);
  }

  // True when every displacement of this y row misses the kept hull.
  bool rowMisses(double yLo, double yHi, double zLo, double zHi,
                 double outer2) const {
    const double sum =
        freeBound(0) + axisBound(1, yLo, yHi) + axisBound(2, zLo, zHi);
    const double far2 = std::max(yLo * yLo, yHi * yHi) +
                        std::max(zLo * zLo, zHi * zHi) + outer2;
    return sum < -1e-9 * (far2 + 1.0);
  }
};

struct ClipPlane {
  Vec3 displacement;
  int neighbour;
  std::array<int, 3> shift;
};

struct RetryHint {
  std::vector<ClipPlane> active;
  double nextCutoff = 0.0;
  double priorCutoffSq = 0.0;
  double searchedSq = 0.0;
  bool widen = false;
  SearchBounds bounds;
};

// Exactness certificate for an orthorhombic box where one or more axes
// occupy a thin slice closed by periodic images along those axes.
struct VacuumCert {
  int mask = 0;
  double radius = 0.0;
  double edge[3]{};
  double lo[3]{};
  double hi[3]{};
  double spanV2 = 0.0;
  double rF = 0.0;

  static double maxQuadOnInterval(double v, double a, double b) {
    const double d = std::clamp(v, a, b);
    return d * (2.0 * v - d);
  }

  [[nodiscard]] bool holdsForVertex(const Vec3 &vertex) const {
    const double v2 = dot(vertex, vertex);
    const double tol = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                           (radius * radius + v2 + 1.0) +
                       1e-12 * (radius * radius + 1.0);
    double vF2 = 0.0;
    double sV = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
      const double va = vertex[static_cast<std::size_t>(axis)];
      if ((mask & (1 << axis)) != 0) {
        if (std::abs(va) > 0.5 * edge[axis] * (1.0 + 1e-11) + 1e-11) {
          return false;
        }
        sV += std::max(lo[axis] * va, hi[axis] * va);
      } else {
        vF2 += va * va;
      }
    }
    if (mask == 7 && radius * radius > spanV2) {
      return true;
    }
    const double vF = std::sqrt(vF2);
    if (!(radius > vF) || 2.0 * radius * vF + 2.0 * sV - radius * radius >= -tol) {
      return false;
    }
    const double mF = (mask == 7) ? 0.0 : (rF >= vF ? (2.0 * rF * vF - rF * rF) : vF2);
    const int lo0 = (mask & 1) != 0 ? -1 : 0;
    const int hi0 = (mask & 1) != 0 ? 1 : 0;
    const int lo1 = (mask & 2) != 0 ? -1 : 0;
    const int hi1 = (mask & 2) != 0 ? 1 : 0;
    const int lo2 = (mask & 4) != 0 ? -1 : 0;
    const int hi2 = (mask & 4) != 0 ? 1 : 0;
    for (int s0 = lo0; s0 <= hi0; ++s0) {
      for (int s1 = lo1; s1 <= hi1; ++s1) {
        for (int s2 = lo2; s2 <= hi2; ++s2) {
          if (s0 == 0 && s1 == 0 && s2 == 0) {
            continue;
          }
          const int s[3] = {s0, s1, s2};
          double sumV = 0.0;
          for (int axis = 0; axis < 3; ++axis) {
            if ((mask & (1 << axis)) != 0) {
              const double shift = static_cast<double>(s[axis]) * edge[axis];
              sumV += maxQuadOnInterval(vertex[static_cast<std::size_t>(axis)],
                                        lo[axis] - shift, hi[axis] - shift);
            }
          }
          if (mF + sumV >= -tol) {
            return false;
          }
        }
      }
    }
    return true;
  }
};

template <typename Vertices, typename GetPoint>
double measureFace(const Vertices &face, GetPoint point, std::vector<Vec3> *output) {
  const auto &origin = point(face.front());
  Vec3 areaVector{};
  for (std::size_t k = 2; k < face.size(); ++k) {
    const auto triangle =
        cross(subtract(point(face[k - 1]), origin), subtract(point(face[k]), origin));
    for (std::size_t axis = 0; axis < 3; ++axis) {
      areaVector[axis] += triangle[axis];
    }
  }
  if (output != nullptr) {
    output->clear();
    output->reserve(face.size());
    // Displacements point toward the generating site. Invert the
    // offsets and reverse the winding to export an outward-facing polygon.
    for (auto it = face.rbegin(); it != face.rend(); ++it) {
      const auto &p = point(*it);
      output->push_back({-p[0], -p[1], -p[2]});
    }
  }
  return 0.5 * std::sqrt(dot(areaVector, areaVector));
}

class CoordinateCellClipper {
public:
  void reset(double hx, double hy, double hz) {
    active = 6;
    boxHalf = {hx, hy, hz};
    radiusSq = hx * hx + hy * hy + hz * hz;
    if (faces.size() < active) {
      faces.resize(active);
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
      const auto u = (axis + 1) % 3;
      const auto v = (axis + 2) % 3;
      for (int sign : {-1, 1}) {
        const auto slot = 2 * axis + (sign > 0 ? 1 : 0);
        auto &face = faces[slot];
        face.generator = noGenerator;
        face.radiusSq = radiusSq;
        face.vertices.resize(4);
        for (std::size_t vertex = 0; vertex < 4; ++vertex) {
          auto &position = face.vertices[vertex];
          position[axis] = sign * boxHalf[axis];
          position[u] = (vertex == 0 || vertex == 3) ? -boxHalf[u] : boxHalf[u];
          position[v] = (vertex < 2 ? -sign : sign) * boxHalf[v];
        }
      }
    }
    const double span = std::max(hx, std::max(hy, hz));
    const double mergeTolerance =
        kIntersectionMergeUlps * std::numeric_limits<double>::epsilon() * span;
    mergeToleranceSq = mergeTolerance * mergeTolerance;
  }

  void clip(const std::vector<Vec3> &displacements, std::size_t first = 0) {
    const std::size_t count = displacements.size() - first;
    order.resize(count);
    squaredDistances.resize(count);
    for (std::size_t k = 0; k < count; ++k) {
      order[k] = k;
      squaredDistances[k] =
          dot(displacements[first + k], displacements[first + k]);
    }
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return std::tie(squaredDistances[a], a) < std::tie(squaredDistances[b], b);
    });
    for (const auto idx : order) {
      const double distanceSq = squaredDistances[idx];
      // All remaining bisectors lie outside the cell's enclosing sphere.
      if (distanceSq > 4.0 * radiusSq) {
        break;
      }
      if (distanceSq > 0.0) {
        cut(displacements[first + idx], 0.5 * distanceSq, first + idx);
      }
    }
  }

  double measure(std::vector<double> &areas, std::vector<std::vector<Vec3>> *vertices) const {
    std::fill(areas.begin(), areas.end(), 0.0);
    double totalArea = 0.0;
    for (std::size_t f = 0; f < active; ++f) {
      const auto &face = faces[f];
      if (face.generator == noGenerator || face.vertices.size() < 3) {
        continue;
      }
      auto *output = vertices == nullptr ? nullptr : &(*vertices)[face.generator];
      const double area = measureFace(
          face.vertices, [](const Vec3 &p) -> const Vec3 & { return p; }, output);
      areas[face.generator] = area;
      totalArea += area;
    }
    return totalArea;
  }

  [[nodiscard]] double radiusSquared() const { return radiusSq; }

  [[nodiscard]] bool hasBoxFace() const {
    for (std::size_t f = 0; f < active; ++f) {
      if (faces[f].generator == noGenerator && faces[f].vertices.size() >= 3) {
        return true;
      }
    }
    return false;
  }

  [[nodiscard]] bool certifiedBy(const VacuumCert &cert) const {
    if (hasBoxFace()) {
      return false;
    }
    bool any = false;
    for (std::size_t f = 0; f < active; ++f) {
      for (const auto &vertex : faces[f].vertices) {
        any = true;
        if (!cert.holdsForVertex(vertex)) {
          return false;
        }
      }
    }
    return any;
  }

  template <typename Visit>
  void generators(Visit visitor) const {
    for (std::size_t i = 0; i < active; ++i) {
      if (faces[i].generator != noGenerator) {
        visitor(faces[i].generator);
      }
    }
  }

  SearchBounds bounds() const {
    SearchBounds result;
    for (std::size_t f = 0; f < active; ++f) {
      for (const auto &vertex : faces[f].vertices) {
        result.extend(vertex);
      }
    }
    return result;
  }

private:
  static constexpr std::size_t noGenerator = std::numeric_limits<std::size_t>::max();
  struct Face {
    std::size_t generator = noGenerator;
    double radiusSq = 0.0;
    std::vector<Vec3> vertices;
  };
  struct Corner {
    Vec3 xyz;
    std::array<double, 2> plane{};
  };

  void addCapVertex(const Vec3 &point) {
    for (const auto &other : cap) {
      const auto delta = subtract(point, other.xyz);
      if (dot(delta, delta) <= mergeToleranceSq) {
        return;
      }
    }
    cap.push_back({point});
  }

  void cut(const Vec3 &normal, double rhs, std::size_t generator) {
    cap.clear();
    bool changed = false;
    const double tolerance = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                             (rhs + std::sqrt(2.0 * rhs * radiusSq));
    for (std::size_t f = 0; f < active;) {
      auto &face = faces[f];
      auto &vertices = face.vertices;
      sides.clear();
      bool outside = false;
      for (const auto &point : vertices) {
        const double side = dot(normal, point) - rhs;
        sides.push_back(std::abs(side) <= tolerance ? 0.0 : side);
        outside |= side > tolerance;
      }
      if (!outside) {
        ++f;
        continue;
      }
      changed = true;
      clipped.clear();
      for (std::size_t k = 0; k < vertices.size(); ++k) {
        const auto next = (k + 1) % vertices.size();
        const double a = sides[k];
        const double b = sides[next];
        const auto &p = vertices[k];
        if (a <= 0.0) {
          clipped.push_back(p);
          if (a == 0.0) {
            addCapVertex(p);
          }
        }
        if ((a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)) {
          const double t = a / (a - b);
          const auto &q = vertices[next];
          const Vec3 intersection = {p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]),
                                     p[2] + t * (q[2] - p[2])};
          clipped.push_back(intersection);
          addCapVertex(intersection);
        }
      }
      if (clipped.size() >= 3) {
        vertices.swap(clipped);
        face.radiusSq = vertexRadiusSquared(vertices);
        ++f;
      } else {
        --active;
        std::swap(faces[f], faces[active]);
      }
    }
    if (!changed) {
      return;
    }
    if (cap.size() >= 3) {
      Vec3 centre{};
      const double inverseCount = 1.0 / static_cast<double>(cap.size());
      for (const auto &corner : cap) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
          centre[axis] += corner.xyz[axis];
        }
      }
      for (auto &value : centre) {
        value *= inverseCount;
      }
      const auto u = subtract(cap.front().xyz, centre);
      const auto v = cross(normal, u);
      for (auto &corner : cap) {
        const auto delta = subtract(corner.xyz, centre);
        corner.plane = {dot(u, delta), dot(v, delta)};
      }
      std::sort(cap.begin(), cap.end(), [](const auto &a, const auto &b) {
        const auto upper = [](const auto &p) { return p[1] > 0 || (p[1] == 0 && p[0] >= 0); };
        if (upper(a.plane) != upper(b.plane)) {
          return upper(a.plane);
        }
        const long double turn = static_cast<long double>(a.plane[0]) * b.plane[1] -
                                 static_cast<long double>(a.plane[1]) * b.plane[0];
        return turn != 0 ? turn > 0 : a.plane < b.plane;
      });
      if (active == faces.size()) {
        faces.emplace_back();
      }
      auto &face = faces[active++];
      face.generator = generator;
      face.vertices.clear();
      face.radiusSq = 0.0;
      for (const auto &corner : cap) {
        face.vertices.push_back(corner.xyz);
        face.radiusSq = std::max(face.radiusSq, dot(corner.xyz, corner.xyz));
      }
    }
    radiusSq = 0.0;
    for (std::size_t f = 0; f < active; ++f) {
      radiusSq = std::max(radiusSq, faces[f].radiusSq);
    }
  }

  static double vertexRadiusSquared(const std::vector<Vec3> &vertices) {
    double maximum = 0.0;
    for (const auto &vertex : vertices) {
      maximum = std::max(maximum, dot(vertex, vertex));
    }
    return maximum;
  }

  double radiusSq = 0.0;
  double mergeToleranceSq = 0.0;
  std::array<double, 3> boxHalf{};
  std::size_t active = 0;
  std::vector<Face> faces;
  std::vector<Vec3> clipped;
  std::vector<double> sides;
  std::vector<Corner> cap;
  std::vector<std::size_t> order;
  std::vector<double> squaredDistances;
};

// A convex cell stored as a vertex star. A strict plane cuts only the outside
// cap. A plane through one vertex with a single outside edge keeps that vertex
// and gives it one more edge. A plane through several vertices is sealed on
// those vertices. Any other marginal plane leaves the table unchanged.
class EdgeCell {
public:
  EdgeCell() {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    const seams::cpu::Features &cpu = seams::cpu::features();
    const bool allowed = seams::cpu::simdKernelsAllowed();
    useAvx2 = cpu.avx2 && allowed;
    useAvx512 = cpu.avx512f && cpu.avx512dq && allowed;
#else
    useAvx2 = false;
    useAvx512 = false;
#endif
  }

  void reset(double hx, double hy, double hz) {
    initCube(hx, hy, hz, false);
  }

  // Seed directly from the six periodic self-image planes in the first six slots.
  void resetPeriodic(double hx, double hy, double hz) {
    initCube(hx, hy, hz, true);
  }

  void initCube(double hx, double hy, double hz, bool periodic) {
    failed = false;
    elongated = false;
    boxClosed = false;
    nv = 8;
    radiusSq = hx * hx + hy * hy + hz * hz;
    hull.lower = {-hx, -hy, -hz};
    hull.upper = {hx, hy, hz};
    static constexpr std::uint8_t kCubeTo[8][3] = {
        {1, 4, 2}, {3, 5, 0}, {0, 6, 3}, {2, 7, 1},
        {6, 0, 5}, {4, 1, 7}, {7, 2, 4}, {5, 3, 6},
    };
    static constexpr std::uint8_t kCubeBack[8][3] = {
        {2, 1, 0}, {2, 1, 0}, {2, 1, 0}, {2, 1, 0},
        {2, 1, 0}, {2, 1, 0}, {2, 1, 0}, {2, 1, 0},
    };
    static constexpr int kCubeFace[8][3] = {
        {4, 2, 0}, {4, 1, 2}, {4, 0, 3}, {4, 3, 1},
        {5, 0, 2}, {5, 2, 1}, {5, 3, 0}, {5, 1, 3},
    };
    for (int i = 0; i < 8; ++i) {
      auto &vertex = v[i];
      x[i] = (i & 1) != 0 ? hx : -hx;
      y[i] = (i & 2) != 0 ? hy : -hy;
      z[i] = (i & 4) != 0 ? hz : -hz;
      deg[i] = 3;
      for (int slot = 0; slot < 3; ++slot) {
        vertex.to[slot] = kCubeTo[i][slot];
        vertex.bk[slot] = kCubeBack[i][slot];
        vertex.face[slot] = periodic ? kCubeFace[i][slot] : kBoxFace;
        seen[i][slot] = 0;
      }
    }
  }

  [[nodiscard]] bool hasBoxFace() const {
    // A closed seeding box stays closed.
    // Later cuts only name neighbour generators.
    if (boxClosed) {
      return false;
    }
    for (int i = 0; i < nv; ++i) {
      const int d = deg[i];
      if (d < 3) {
        continue;
      }
      for (int slot = 0; slot < d; ++slot) {
        if (v[i].face[slot] == kBoxFace) {
          return true;
        }
      }
    }
    boxClosed = true;
    return false;
  }

  [[nodiscard]] bool certifiedBy(const VacuumCert &cert) const {
    if (hasBoxFace()) {
      return false;
    }
    bool any = false;
    for (int i = 0; i < nv; ++i) {
      if (deg[i] < 3) {
        continue;
      }
      any = true;
      if (!cert.holdsForVertex({x[i], y[i], z[i]})) {
        return false;
      }
    }
    return any;
  }

  // 0 when every strict plane was applied. 1 when a marginal plane left the
  // mesh unchanged at resumePlane(); the polygon clipper continues from there.
  // -1 when the mesh is unusable and the polygon clipper must rebuild.
  int clip(const std::vector<Vec3> &displacements, std::size_t first) {
    resumeAt = -1;
    norder = 0;
    if (failed || nv <= 0) {
      return -1;
    }
    padTail();
    const std::size_t count = displacements.size() - first;
    if (count == 0) {
      return 0;
    }
    if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      return -1;
    }
    if (order.size() < count) {
      order.resize(count);
    }
    norder = static_cast<int>(count);
    for (std::size_t i = 0; i < count; ++i) {
      const std::size_t generator = first + i;
      order[i] = {dot(displacements[generator], displacements[generator]),
                  static_cast<int>(generator)};
    }
    // A long shell is grouped into distance bands.
    // Bands are ordered, and a band outside the vertex sphere is not applied.
    // Inside a band the order is arbitrary.
    // A marginal plane sorts the planes still waiting.
    // The polygon mesh can then resume on a distance prefix.
    constexpr int kBands = 64;
    constexpr int kSmallBatch = 24;
    int bandOf[kBands + 1] = {};
    double bandMin[kBands];
    bool banded = false;
    bool partialBatch = false;
    if (norder <= 1) {
      // Single plane needs no ordering.
    } else if (norder <= 16) {
      for (int i = 1; i < norder; ++i) {
        const auto key = order[static_cast<std::size_t>(i)];
        int j = i - 1;
        while (j >= 0 && order[static_cast<std::size_t>(j)] > key) {
          order[static_cast<std::size_t>(j + 1)] =
              order[static_cast<std::size_t>(j)];
          --j;
        }
        order[static_cast<std::size_t>(j + 1)] = key;
      }
    } else if (norder <= kSmallBatch) {
      std::sort(order.begin(),
                order.begin() + static_cast<std::ptrdiff_t>(norder));
    } else if (norder < kBands) {
      // The nearest 24 planes are a complete distance prefix.
      // Sorting that prefix and the in-ball tail matches a full sort.
      std::nth_element(order.begin(),
                       order.begin() + static_cast<std::ptrdiff_t>(kSmallBatch),
                       order.begin() + static_cast<std::ptrdiff_t>(norder));
      std::sort(order.begin(),
                order.begin() + static_cast<std::ptrdiff_t>(kSmallBatch));
      partialBatch = true;
    } else {
      double lo = std::numeric_limits<double>::infinity();
      double hi = 0.0;
      for (int i = 0; i < norder; ++i) {
        const double distance = order[static_cast<std::size_t>(i)].first;
        if (distance > hi) {
          hi = distance;
        }
        if (distance > 0.0 && distance < lo) {
          lo = distance;
        }
      }
      if (!(hi > lo)) {
        std::sort(order.begin(),
                  order.begin() + static_cast<std::ptrdiff_t>(norder));
      } else {
        int tally[kBands] = {};
        for (int band = 0; band < kBands; ++band) {
          bandMin[band] = std::numeric_limits<double>::infinity();
        }
        const double scale = static_cast<double>(kBands - 1) / (hi - lo);
        const auto bandOfDistance = [&](double distance) {
          int band = static_cast<int>((distance - lo) * scale);
          if (band < 0) {
            band = 0;
          }
          if (band >= kBands) {
            band = kBands - 1;
          }
          return band;
        };
        for (int i = 0; i < norder; ++i) {
          const double distance = order[static_cast<std::size_t>(i)].first;
          if (distance <= 0.0) {
            continue;
          }
          const int band = bandOfDistance(distance);
          ++tally[band];
          if (distance < bandMin[band]) {
            bandMin[band] = distance;
          }
        }
        int cursor[kBands];
        int sum = 0;
        for (int band = 0; band < kBands; ++band) {
          cursor[band] = sum;
          bandOf[band] = sum;
          sum += tally[band];
        }
        bandOf[kBands] = sum;
        orderScratch.resize(static_cast<std::size_t>(sum));
        for (int i = 0; i < norder; ++i) {
          const double distance = order[static_cast<std::size_t>(i)].first;
          if (distance <= 0.0) {
            continue;
          }
          const int band = bandOfDistance(distance);
          orderScratch[static_cast<std::size_t>(cursor[band]++)] =
              order[static_cast<std::size_t>(i)];
        }
        order.swap(orderScratch);
        norder = sum;
        banded = true;
      }
    }
    int status = 0;
    if (banded) {
      for (int band = 0; band < kBands; ++band) {
        if (bandOf[band] == bandOf[band + 1]) {
          continue;
        }
        if (bandMin[band] > 4.0 * radiusSq) {
          break;
        }
        status = applyPlanesScalar(displacements, bandOf[band],
                                   bandOf[band + 1], false);
        if (status != 0) {
          break;
        }
      }
    } else if (partialBatch) {
      status = applyPlanesScalar(displacements, 0, kSmallBatch, true);
      if (status == 1) {
        std::sort(order.begin() + static_cast<std::ptrdiff_t>(kSmallBatch),
                  order.begin() + static_cast<std::ptrdiff_t>(norder));
      } else if (status == 0) {
        const double limitSq = 4.0 * radiusSq;
        auto *ord = order.data();
        if (ord[kSmallBatch - 1].first <= limitSq &&
            ord[kSmallBatch].first <= limitSq) {
          int tail = kSmallBatch;
          for (int i = kSmallBatch; i < norder; ++i) {
            if (ord[i].first <= limitSq) {
              if (i != tail) {
                std::swap(ord[i], ord[tail]);
              }
              ++tail;
            }
          }
          std::sort(order.begin() + static_cast<std::ptrdiff_t>(kSmallBatch),
                    order.begin() + static_cast<std::ptrdiff_t>(tail));
          status = applyPlanesScalar(displacements, kSmallBatch, tail, true);
          if (status == 1 && tail < norder) {
            std::sort(order.begin() + static_cast<std::ptrdiff_t>(tail),
                      order.begin() + static_cast<std::ptrdiff_t>(norder));
          }
        }
      }
    } else {
      status = applyPlanesScalar(displacements, 0, norder, true);
    }
    // Each cut refreshes the hull, so the trailing vertex scan is idle.
    return status;
  }

  [[nodiscard]] int resumePlane() const { return resumeAt; }
  [[nodiscard]] int planeCount() const { return norder; }
  [[nodiscard]] const std::vector<std::pair<double, int>> &planeOrder() const { return order; }

  [[nodiscard]] double radiusSquared() const { return radiusSq; }
  [[nodiscard]] bool flat() const { return elongated; }
  [[nodiscard]] const SearchBounds &bounds() const { return hull; }

  // Rings use compact vertex ids. The walk along the edges turns inwards and
  // the faces of the polygons outwards, so a ring is the walk in reverse. A
  // negative generator is a remaining box face.
  bool exportMesh(std::vector<Vec3> &outPoints, std::vector<std::vector<int>> &rings,
                  std::vector<int> &generators) const {
    outPoints.clear();
    rings.clear();
    generators.clear();
    std::vector<int> map(static_cast<std::size_t>(std::max(nv, 0)), -1);
    outPoints.reserve(static_cast<std::size_t>(std::max(nv, 0)));
    for (int i = 0; i < nv; ++i) {
      if (deg[i] < 3) {
        continue;
      }
      map[static_cast<std::size_t>(i)] = static_cast<int>(outPoints.size());
      outPoints.push_back({x[i], y[i], z[i]});
    }
    if (outPoints.size() < 4) {
      return false;
    }
    if (++seenGen == 0) {
      std::memset(seen, 0, sizeof(seen));
      seenGen = 1;
    }
    const std::uint16_t gen = seenGen;
    for (int start = 0; start < nv; ++start) {
      const int sdeg = deg[start];
      if (sdeg < 3) {
        continue;
      }
      for (int slot = 0; slot < sdeg; ++slot) {
        if (v[start].to[slot] >= nv || seen[start][slot] == gen) {
          continue;
        }
        int vertex = start;
        int edge = slot;
        int count = 0;
        const int limit = nv + 2 < kMaxV ? nv + 2 : kMaxV;
        bool broken = false;
        do {
          if (count >= limit || deg[vertex] < 3 || seen[vertex][edge] == gen) {
            broken = true;
            break;
          }
          seen[vertex][edge] = gen;
          poly[count++] = static_cast<std::uint8_t>(vertex);
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          if (next >= nv || back >= deg[next]) {
            broken = true;
            break;
          }
          edge = cycle(back, deg[next]);
          vertex = next;
        } while (vertex != start);
        if (broken || count < 3) {
          return false;
        }
        rings.emplace_back();
        auto &ring = rings.back();
        ring.reserve(static_cast<std::size_t>(count));
        for (int k = count - 1; k >= 0; --k) {
          const int id = map[static_cast<std::size_t>(poly[k])];
          if (id < 0) {
            return false;
          }
          ring.push_back(id);
        }
        generators.push_back(v[start].face[slot]);
      }
    }
    return rings.size() >= 4 && rings.size() == generators.size();
  }

  double measureFaces(std::vector<MeasuredFace> &outFaces,
                      std::vector<Vec3> &outVerts, bool emitVertices) const {
    outFaces.clear();
    if (emitVertices) {
      outVerts.clear();
    }
    double total = 0.0;
    if (++seenGen == 0) {
      std::memset(seen, 0, sizeof(seen));
      seenGen = 1;
    }
    const std::uint16_t gen = seenGen;
    for (int start = 0; start < nv; ++start) {
      const int sdeg = deg[start];
      if (sdeg < 3) {
        continue;
      }
      for (int slot = 0; slot < sdeg; ++slot) {
        if (v[start].to[slot] >= nv || seen[start][slot] == gen) {
          continue;
        }
        const int label = v[start].face[slot];
        int vertex = start;
        int edge = slot;
        int count = 0;
        const int limit = nv + 2 < kMaxV ? nv + 2 : kMaxV;
        do {
          if (count >= limit || deg[vertex] < 3 || seen[vertex][edge] == gen) {
            count = -1;
            break;
          }
          seen[vertex][edge] = gen;
          poly[count++] = static_cast<std::uint8_t>(vertex);
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          if (next >= nv || back >= deg[next]) {
            count = -1;
            break;
          }
          edge = cycle(back, deg[next]);
          vertex = next;
        } while (vertex != start);
        if (count < 3 || label < 0) {
          continue;
        }
        const int origin = poly[0];
        const double ox = x[origin];
        const double oy = y[origin];
        const double oz = z[origin];
        double ax = 0.0;
        double ay = 0.0;
        double az = 0.0;
        for (int k = 2; k < count; ++k) {
          const int b = poly[k - 1];
          const int c = poly[k];
          const double abx = x[b] - ox;
          const double aby = y[b] - oy;
          const double abz = z[b] - oz;
          const double acx = x[c] - ox;
          const double acy = y[c] - oy;
          const double acz = z[c] - oz;
          ax += aby * acz - abz * acy;
          ay += abz * acx - abx * acz;
          az += abx * acy - aby * acx;
        }
        const double faceArea = 0.5 * std::sqrt(ax * ax + ay * ay + az * az);
        const double vol6 = std::abs(ax * ox + ay * oy + az * oz);
        total += faceArea;
        int vBegin = 0;
        if (emitVertices) {
          vBegin = static_cast<int>(outVerts.size());
          outVerts.resize(static_cast<std::size_t>(vBegin + count));
          Vec3 *dst = outVerts.data() + vBegin;
          // The offsets are the mirror image of the corners. The walk turns
          // inwards here, so its order turns outwards there.
          for (int k = 0; k < count; ++k) {
            const int pt = poly[k];
            *dst++ = {-x[pt], -y[pt], -z[pt]};
          }
        }
        outFaces.push_back({label, faceArea, vol6, vBegin, emitVertices ? count : 0});
      }
    }
    return total;
  }

  double measure(std::vector<double> &areas, std::vector<std::vector<Vec3>> *vertices) const {
    std::fill(areas.begin(), areas.end(), 0.0);
    double total = 0.0;
    if (++seenGen == 0) {
      std::memset(seen, 0, sizeof(seen));
      seenGen = 1;
    }
    const std::uint16_t gen = seenGen;
    for (int start = 0; start < nv; ++start) {
      const int sdeg = deg[start];
      if (sdeg < 3) {
        continue;
      }
      for (int slot = 0; slot < sdeg; ++slot) {
        if (v[start].to[slot] >= nv || seen[start][slot] == gen) {
          continue;
        }
        const int label = v[start].face[slot];
        int vertex = start;
        int edge = slot;
        int count = 0;
        const int limit = nv + 2 < kMaxV ? nv + 2 : kMaxV;
        do {
          if (count >= limit || deg[vertex] < 3 || seen[vertex][edge] == gen) {
            count = -1;
            break;
          }
          seen[vertex][edge] = gen;
          poly[count++] = static_cast<std::uint8_t>(vertex);
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          if (next >= nv || back >= deg[next]) {
            count = -1;
            break;
          }
          edge = cycle(back, deg[next]);
          vertex = next;
        } while (vertex != start);
        if (count < 3 || label < 0 ||
            static_cast<std::size_t>(label) >= areas.size()) {
          continue;
        }
        const int origin = poly[0];
        Vec3 area{};
        for (int k = 2; k < count; ++k) {
          const int b = poly[k - 1];
          const int c = poly[k];
          const Vec3 ab{x[b] - x[origin], y[b] - y[origin], z[b] - z[origin]};
          const Vec3 ac{x[c] - x[origin], y[c] - y[origin], z[c] - z[origin]};
          const Vec3 triangle = cross(ab, ac);
          area[0] += triangle[0];
          area[1] += triangle[1];
          area[2] += triangle[2];
        }
        const double faceArea = 0.5 * std::sqrt(dot(area, area));
        areas[static_cast<std::size_t>(label)] = faceArea;
        total += faceArea;
        if (vertices != nullptr) {
          auto &output = (*vertices)[static_cast<std::size_t>(label)];
          output.clear();
          output.reserve(static_cast<std::size_t>(count));
          for (int k = 0; k < count; ++k) {
            const int point = poly[k];
            output.push_back({-x[point], -y[point], -z[point]});
          }
        }
      }
    }
    return total;
  }

  template <typename Visit>
  void generators(Visit visitor) const {
    if (++seenGen == 0) {
      std::memset(seen, 0, sizeof(seen));
      seenGen = 1;
    }
    const std::uint16_t gen = seenGen;
    for (int start = 0; start < nv; ++start) {
      const int sdeg = deg[start];
      if (sdeg < 3) {
        continue;
      }
      for (int slot = 0; slot < sdeg; ++slot) {
        if (v[start].to[slot] >= nv || seen[start][slot] == gen) {
          continue;
        }
        const int label = v[start].face[slot];
        int vertex = start;
        int edge = slot;
        int guard = 0;
        do {
          seen[vertex][edge] = gen;
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          if (next >= nv || back >= deg[next] || ++guard > nv + 2) {
            break;
          }
          edge = cycle(back, deg[next]);
          vertex = next;
        } while (vertex != start);
        if (label >= 0) {
          visitor(static_cast<std::size_t>(label));
        }
      }
    }
  }

private:
  static constexpr int kMaxV = 160;
  // A generic Voronoi vertex meets three faces.
  // One spare slot covers a single on-plane split.
  // A higher degree hands the cell to the polygon mesh.
  static constexpr int kMaxDeg = 4;
  static constexpr int kBoxFace = -1;
  static constexpr std::uint8_t kNoVertex = 255;
  struct Vertex {
    std::uint8_t to[kMaxDeg]{};
    std::uint8_t bk[kMaxDeg]{};
    int face[kMaxDeg]{};
  };
  static_assert(sizeof(Vertex) == 24);
  static_assert(kMaxV < kNoVertex);

  static int cycle(int slot, int degree) { return slot + 1 == degree ? 0 : slot + 1; }

  void padTail() {
    if (nv <= 0) {
      return;
    }
    const int padded = useAvx512 ? ((nv + 7) & ~7) : ((nv + 3) & ~3);
    const double x0 = x[0];
    const double y0 = y[0];
    const double z0 = z[0];
    for (int i = nv; i < padded; ++i) {
      x[i] = x0;
      y[i] = y0;
      z[i] = z0;
    }
  }

  [[nodiscard]] bool hullIsLong() const {
    const double ex = hull.upper[0] - hull.lower[0];
    const double ey = hull.upper[1] - hull.lower[1];
    const double ez = hull.upper[2] - hull.lower[2];
    const double big = std::max(ex, std::max(ey, ez));
    const double small = std::min(ex, std::min(ey, ez));
    return small > 0.0 && big > 2.5 * small;
  }

  int applyCap(int generator, int oldCount, int seedOut, bool marginal) {
    // One vertex on the plane, with a single outside edge, stays in this
    // table. A plane through several vertices is sealed on those vertices.
    // Any other marginal plane is left untouched for the polygon mesh.
    if (marginal) {
      if (onPlaneCorner(oldCount)) {
        if (!buildCap(generator, oldCount, seedOut)) {
          return -2;
        }
      } else {
        const int sealed = sealOnPlane(generator, oldCount);
        if (sealed == 0) {
          return -1;
        }
        if (sealed < 0) {
          return -2;
        }
      }
    } else if (!buildCap(generator, oldCount, seedOut)) {
      return -2;
    }
    return 1;
  }

  // A neighbour plane through a whole seeding face owns that face.
  // The seeding tag would otherwise keep the cell open.
  void claimSeedFaces(int generator, int oldCount) {
    for (int start = 0; start < oldCount; ++start) {
      if (deg[start] < 3) {
        continue;
      }
      for (int slot = 0; slot < deg[start]; ++slot) {
        if (v[start].face[slot] != kBoxFace || v[start].to[slot] >= oldCount) {
          continue;
        }
        int vertex = start;
        int edge = slot;
        bool onPlane = true;
        int count = 0;
        do {
          if (count > oldCount + 2 || deg[vertex] < 3) {
            onPlane = false;
            break;
          }
          if (side[vertex] != 0.0) {
            onPlane = false;
            break;
          }
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          if (next >= oldCount || back >= deg[next]) {
            onPlane = false;
            break;
          }
          edge = cycle(back, deg[next]);
          vertex = next;
          ++count;
        } while (vertex != start || edge != slot);
        if (!onPlane || count < 2) {
          continue;
        }
        vertex = start;
        edge = slot;
        int walked = 0;
        do {
          v[vertex].face[edge] = generator;
          const int next = v[vertex].to[edge];
          const int back = v[vertex].bk[edge];
          edge = cycle(back, deg[next]);
          vertex = next;
          ++walked;
        } while ((vertex != start || edge != slot) && walked <= oldCount + 2);
      }
    }
  }

  // Move the tail into each deleted slot and pad tail lanes for vector loads.
  // The deleted slots are listed first, so the pack visits only those slots.
  void compactTopology(int classified) {
    const auto gone = [&](int i) {
      return deg[i] < 3 || (i < classified && side[i] > 0.0);
    };
    int dead[kMaxV];
    int nDead = 0;
    const int limit = std::min(classified, nv);
    int i = 0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (useAvx512) {
      nDead = edgeDead8(side, deg, limit, dead);
      i = limit;
    } else if (useAvx2) {
      nDead = edgeDead4(side, deg, limit, dead);
      i = limit;
    }
#endif
    for (; i < limit; ++i) {
      if (gone(i)) {
        dead[nDead++] = i;
      }
    }
    for (int di = 0; di < nDead; ++di) {
      const int hole = dead[di];
      if (hole >= nv) {
        break;
      }
      while (nv > hole && gone(nv - 1)) {
        deg[nv - 1] = 0;
        --nv;
      }
      if (hole >= nv) {
        break;
      }
      const int last = nv - 1;
      const int d = deg[last];
      for (int slot = 0; slot < d; ++slot) {
        const int other = v[last].to[slot];
        const int back = v[last].bk[slot];
        if (other >= last || back >= kMaxDeg ||
            gone(other) || v[other].to[back] != last) {
          v[last].to[slot] = kNoVertex;
          continue;
        }
        v[other].to[back] = static_cast<std::uint8_t>(hole);
      }
      v[hole] = v[last];
      deg[hole] = static_cast<std::uint8_t>(d);
      x[hole] = x[last];
      y[hole] = y[last];
      z[hole] = z[last];
      side[hole] = last < classified ? side[last] : -1.0;
      deg[last] = 0;
      --nv;
    }
    if (nv > 0) {
      padTail();
    }
  }


  int applyPlanesScalar(const std::vector<Vec3> &displacements, int begin,
                        int end, bool monotonic) {
    constexpr double kTolEps =
        kPlaneComparisonUlps * std::numeric_limits<double>::epsilon();
    elongated = hullIsLong();
    for (int i = begin; i < end; ++i) {
      const double distanceSq = order[static_cast<std::size_t>(i)].first;
      if (distanceSq > 4.0 * radiusSq) {
        if (monotonic) {
          return 0;
        }
        continue;
      }
      if (distanceSq <= 0.0) {
        continue;
      }
      const int generator = order[static_cast<std::size_t>(i)].second;
      const Vec3 &normal = displacements[static_cast<std::size_t>(generator)];
      const double rhs = 0.5 * distanceSq;
      // A round hull does not reject a plane. A long hull does.
      if (elongated && hull.misses(normal, distanceSq)) {
        continue;
      }
      const int oldCount = nv;
      const double nx = normal[0];
      const double ny = normal[1];
      const double nz = normal[2];
      // The loose band is wider than the plane tolerance.
      // A side outside that band keeps the same classification.
      const double loose = 2.0 * kTolEps * (2.0 * rhs + radiusSq);
      // The support of the vertex box is a point of that box.
      // A support below the loose band puts every vertex below it.
      // The side test then leaves the mesh unchanged.
      if (!elongated) {
        const double sx = nx >= 0.0 ? hull.upper[0] : hull.lower[0];
        const double sy = ny >= 0.0 ? hull.upper[1] : hull.lower[1];
        const double sz = nz >= 0.0 ? hull.upper[2] : hull.lower[2];
        const double support = nx * sx + ny * sy + nz * sz;
        if (support - rhs < -loose) {
          continue;
        }
      }
      bool marginal = false;
      int seedOut = -1;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
      if (useAvx512) {
        seedOut = edgeSides8(x, y, z, side, oldCount, nx, ny, nz, rhs,
                             loose, marginal);
        if (marginal) {
          const double tolerance =
              kTolEps * (rhs + std::sqrt(2.0 * rhs * radiusSq));
          seedOut = edgeSidesAgain8(side, oldCount, tolerance, marginal);
        }
      } else if (useAvx2) {
        seedOut = edgeSides4(x, y, z, side, oldCount, nx, ny, nz, rhs,
                             loose, marginal);
        if (marginal) {
          const double tolerance =
              kTolEps * (rhs + std::sqrt(2.0 * rhs * radiusSq));
          seedOut = edgeSidesAgain4(side, oldCount, tolerance, marginal);
        }
      } else
#endif
      {
        for (int k = 0; k < oldCount; ++k) {
          double value = nx * x[k] + ny * y[k] + nz * z[k] - rhs;
          if (value > loose) {
            if (seedOut < 0) {
              seedOut = k;
            }
          } else if (value >= -loose) {
            marginal = true;
          }
          side[k] = value;
        }
        if (marginal) {
          const double tolerance =
              kTolEps * (rhs + std::sqrt(2.0 * rhs * radiusSq));
          marginal = false;
          seedOut = -1;
          for (int k = 0; k < oldCount; ++k) {
            double value = side[k];
            if (value > tolerance) {
              if (seedOut < 0) {
                seedOut = k;
              }
            } else if (value >= -tolerance) {
              side[k] = 0.0;
              marginal = true;
            }
          }
        }
      }
      if (seedOut < 0) {
        if (marginal && hasBoxFace()) {
          claimSeedFaces(generator, oldCount);
        }
        continue;
      }
      const int status = applyCap(generator, oldCount, seedOut, marginal);
      if (status == -1) {
        if (!monotonic) {
          std::sort(order.begin() + static_cast<std::ptrdiff_t>(i),
                    order.begin() + static_cast<std::ptrdiff_t>(norder));
        }
        resumeAt = i;
        return 1;
      }
      if (status < 0) {
        failed = true;
        return -1;
      }
      compactTopology(oldCount);
      if (nv <= 0) {
        radiusSq = 0.0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
      } else if (useAvx512) {
        double lo0, lo1, lo2, hi0, hi1, hi2, nrad;
        edgeHull8(x, y, z, nv, lo0, lo1, lo2, hi0, hi1, hi2, nrad);
        hull.lower = {lo0, lo1, lo2};
        hull.upper = {hi0, hi1, hi2};
        radiusSq = nrad;
        elongated = hullIsLong();
      } else if (useAvx2) {
        double lo0, lo1, lo2, hi0, hi1, hi2, nrad;
        edgeHull4(x, y, z, nv, lo0, lo1, lo2, hi0, hi1, hi2, nrad);
        hull.lower = {lo0, lo1, lo2};
        hull.upper = {hi0, hi1, hi2};
        radiusSq = nrad;
        elongated = hullIsLong();
#endif
      } else {
        double lo0 = x[0];
        double hi0 = lo0;
        double lo1 = y[0];
        double hi1 = lo1;
        double lo2 = z[0];
        double hi2 = lo2;
        double nrad = lo0 * lo0 + lo1 * lo1 + lo2 * lo2;
        for (int k = 1; k < nv; ++k) {
          const double px = x[k];
          const double py = y[k];
          const double pz = z[k];
          lo0 = std::min(lo0, px);
          lo1 = std::min(lo1, py);
          lo2 = std::min(lo2, pz);
          hi0 = std::max(hi0, px);
          hi1 = std::max(hi1, py);
          hi2 = std::max(hi2, pz);
          nrad = std::max(nrad, px * px + py * py + pz * pz);
        }
        hull.lower = {lo0, lo1, lo2};
        hull.upper = {hi0, hi1, hi2};
        radiusSq = nrad;
        elongated = hullIsLong();
      }
    }
    return 0;
  }

  // True when the only vertex on the plane has a single outside neighbour.
  // Raising its degree by one then keeps the cap in this table.
  bool onPlaneCorner(int oldCount) const {
    int found = -1;
    for (int i = 0; i < oldCount; ++i) {
      if (deg[i] < 3 || side[i] != 0.0) {
        continue;
      }
      if (found >= 0 || deg[i] != 3) {
        return false;
      }
      found = i;
    }
    if (found < 0) {
      return false;
    }
    int nOut = 0;
    for (int slot = 0; slot < deg[found]; ++slot) {
      const int other = v[found].to[slot];
      if (other >= oldCount || deg[other] < 3) {
        return false;
      }
      if (side[other] > 0.0) {
        ++nOut;
      } else if (side[other] >= 0.0) {
        return false;
      }
    }
    return nOut == 1;
  }

  // Insert a free slot immediately after `at` and keep neighbour back-slots.
  bool insertSlotAfter(int index, int at) {
    auto &vertex = v[index];
    const int curDeg = deg[index];
    if (at < 0 || at >= curDeg || curDeg + 1 > kMaxDeg) {
      return false;
    }
    for (int slot = curDeg; slot > at + 1; --slot) {
      vertex.to[slot] = vertex.to[slot - 1];
      vertex.bk[slot] = vertex.bk[slot - 1];
      vertex.face[slot] = vertex.face[slot - 1];
    }
    vertex.to[at + 1] = kNoVertex;
    vertex.bk[at + 1] = kNoVertex;
    vertex.face[at + 1] = -1;
    deg[index] = static_cast<std::uint8_t>(curDeg + 1);
    for (int slot = at + 2; slot < deg[index]; ++slot) {
      const int other = vertex.to[slot];
      const int rev = vertex.bk[slot];
      if (other >= kMaxV || rev >= deg[other]) {
        return false;
      }
      v[other].bk[rev] = static_cast<std::uint8_t>(slot);
    }
    return true;
  }

  // 1 when a plane through existing vertices was sealed onto them.
  // 0 when this mesh was not changed. -1 when a failed seal dirtied it.
  int sealOnPlane(int generator, int oldCount) {
    int onPlaneWithOut = 0;
    for (int i = 0; i < oldCount; ++i) {
      if (deg[i] < 3 || side[i] != 0.0) {
        continue;
      }
      int nOut = 0;
      for (int slot = 0; slot < deg[i]; ++slot) {
        const int other = v[i].to[slot];
        if (other >= oldCount || deg[other] < 3) {
          return 0;
        }
        if (side[other] > 0.0) {
          ++nOut;
        } else if (side[other] == 0.0) {
          return 0;
        }
      }
      if (nOut > 1 || (nOut == 1 && deg[i] + 1 > kMaxDeg)) {
        return 0;
      }
      if (nOut == 1) {
        ++onPlaneWithOut;
      }
    }
    if (onPlaneWithOut == 0) {
      return 0;
    }
    int inV = -1;
    int inS = -1;
    int outV = -1;
    int outS = -1;
    for (int i = 0; i < oldCount && inV < 0; ++i) {
      if (deg[i] < 3 || side[i] != 0.0) {
        continue;
      }
      for (int slot = 0; slot < deg[i]; ++slot) {
        const int other = v[i].to[slot];
        if (other < oldCount && deg[other] >= 3 && side[other] > 0.0) {
          inV = i;
          inS = slot;
          outV = other;
          outS = v[i].bk[slot];
          break;
        }
      }
    }
    if (inV < 0 || outS < 0 || outS >= deg[outV] || v[outV].to[outS] != inV) {
      return 0;
    }
    if (!insertSlotAfter(inV, inS)) {
      return 0;
    }
    const int closeSlot = inS + 1;
    v[outV].to[outS] = kNoVertex;
    int cs = inS;
    int qs = cycle(outS, deg[outV]);
    int qp = outV;
    int cp = inV;
    int sealedOnPlane = 1;
    int guard = 0;
    while ((qp != outV || qs != outS) && guard++ <= kMaxV) {
      const int next = v[qp].to[qs];
      if (next >= oldCount) {
        return -1;
      }
      const double nextSide = side[next];
      if (nextSide > 0.0) {
        const int back = v[qp].bk[qs];
        if (back >= deg[next]) {
          return -1;
        }
        qs = cycle(back, deg[next]);
        qp = next;
        continue;
      }
      if (nextSide == 0.0) {
        if (next == inV) {
          return -1;
        }
        const int back = v[qp].bk[qs];
        if (back >= deg[next] || v[next].to[back] != qp ||
            !insertSlotAfter(next, back)) {
          return -1;
        }
        v[cp].to[cs] = static_cast<std::uint8_t>(next);
        v[cp].bk[cs] = static_cast<std::uint8_t>(back + 1);
        v[next].to[back + 1] = static_cast<std::uint8_t>(cp);
        v[next].bk[back + 1] = static_cast<std::uint8_t>(cs);
        v[next].face[back + 1] = generator;
        v[qp].to[qs] = kNoVertex;
        ++sealedOnPlane;
        cp = next;
        cs = back;
        qs = cycle(qs, deg[qp]);
        continue;
      }
      if (nv >= kMaxV) {
        return -1;
      }
      const int neu = nv++;
      const int back = v[qp].bk[qs];
      if (back >= deg[next] ||
          !place(neu, next, qp, generator, v[qp].face[qs], v[next].face[back])) {
        return -1;
      }
      v[neu].to[0] = static_cast<std::uint8_t>(cp);
      v[neu].bk[0] = static_cast<std::uint8_t>(cs);
      v[neu].to[1] = static_cast<std::uint8_t>(next);
      v[neu].bk[1] = static_cast<std::uint8_t>(back);
      v[next].to[back] = static_cast<std::uint8_t>(neu);
      v[next].bk[back] = 1;
      v[cp].to[cs] = static_cast<std::uint8_t>(neu);
      v[cp].bk[cs] = 0;
      v[qp].to[qs] = kNoVertex;
      qs = cycle(qs, deg[qp]);
      cp = neu;
      cs = 2;
    }
    if (qp != outV || qs != outS || sealedOnPlane != onPlaneWithOut) {
      return -1;
    }
    v[cp].to[cs] = static_cast<std::uint8_t>(inV);
    v[cp].bk[cs] = static_cast<std::uint8_t>(closeSlot);
    v[inV].to[closeSlot] = static_cast<std::uint8_t>(cp);
    v[inV].bk[closeSlot] = static_cast<std::uint8_t>(cs);
    v[inV].face[closeSlot] = generator;
    // A convex cut meets the mesh in one cycle.
    // Reaching this return means that cycle collected every outside edge.
    return 1;
  }

  bool buildCap(int generator, int oldCount, int seedOutside) {
    int inV = -1;
    int inS = -1;
    int outV = -1;
    int outS = -1;
    // One outside vertex is enough to find the cut.
    // Its inside neighbour is an edge of the cap.
    if (seedOutside >= 0 && seedOutside < oldCount &&
        deg[seedOutside] >= 3 && side[seedOutside] > 0.0) {
      const Vertex &out = v[seedOutside];
      const int outDeg = deg[seedOutside];
      for (int slot = 0; slot < outDeg; ++slot) {
        const int other = out.to[slot];
        if (other >= oldCount || deg[other] < 3 ||
            side[other] >= 0.0) {
          continue;
        }
        const int back = out.bk[slot];
        if (back >= deg[other] ||
            v[other].to[back] != seedOutside) {
          continue;
        }
        inV = other;
        inS = back;
        outV = seedOutside;
        outS = slot;
        break;
      }
    }
    for (int i = 0; i < oldCount && inV < 0; ++i) {
      const int d = deg[i];
      if (d < 3 || side[i] >= 0.0) {
        continue;
      }
      for (int slot = 0; slot < d; ++slot) {
        const int other = v[i].to[slot];
        if (other < oldCount && side[other] > 0.0) {
          inV = i;
          inS = slot;
          outV = other;
          outS = v[i].bk[slot];
          break;
        }
      }
    }
    if (inV < 0 || outS < 0 || outS >= deg[outV] || nv >= kMaxV) {
      return false;
    }
    const int first = nv++;
    if (!place(first, inV, outV, generator, v[outV].face[outS], v[inV].face[inS])) {
      return false;
    }
    v[outV].to[outS] = kNoVertex;
    v[inV].to[inS] = static_cast<std::uint8_t>(first);
    v[inV].bk[inS] = 1;
    v[first].to[1] = static_cast<std::uint8_t>(inV);
    v[first].bk[1] = static_cast<std::uint8_t>(inS);
    int cs = 2;
    int qs = cycle(outS, deg[outV]);
    int qp = outV;
    int cp = first;
    int guard = 0;
    while ((qp != outV || qs != outS) && guard++ <= kMaxV) {
      const int next = v[qp].to[qs];
      if (next >= oldCount) {
        return false;
      }
      const double nextSide = side[next];
      if (nextSide > 0.0) {
        const int back = v[qp].bk[qs];
        if (back >= deg[next]) {
          return false;
        }
        qs = cycle(back, deg[next]);
        qp = next;
        continue;
      }
      if (nextSide == 0.0) {
        const int back = v[qp].bk[qs];
        if (back >= deg[next] || v[next].to[back] != qp ||
            !insertSlotAfter(next, back)) {
          return false;
        }
        v[cp].to[cs] = static_cast<std::uint8_t>(next);
        v[cp].bk[cs] = static_cast<std::uint8_t>(back + 1);
        v[next].to[back + 1] = static_cast<std::uint8_t>(cp);
        v[next].bk[back + 1] = static_cast<std::uint8_t>(cs);
        v[next].face[back + 1] = generator;
        v[qp].to[qs] = kNoVertex;
        cp = next;
        cs = back;
        qs = cycle(qs, deg[qp]);
        continue;
      }
      if (nv >= kMaxV) {
        return false;
      }
      const int neu = nv++;
      const int back = v[qp].bk[qs];
      if (back >= deg[next] ||
          !place(neu, next, qp, generator, v[qp].face[qs], v[next].face[back])) {
        return false;
      }
      v[neu].to[0] = static_cast<std::uint8_t>(cp);
      v[neu].bk[0] = static_cast<std::uint8_t>(cs);
      v[neu].to[1] = static_cast<std::uint8_t>(next);
      v[neu].bk[1] = static_cast<std::uint8_t>(back);
      v[next].to[back] = static_cast<std::uint8_t>(neu);
      v[next].bk[back] = 1;
      v[cp].to[cs] = static_cast<std::uint8_t>(neu);
      v[cp].bk[cs] = 0;
      v[qp].to[qs] = kNoVertex;
      qs = cycle(qs, deg[qp]);
      cp = neu;
      cs = 2;
    }
    if (qp != outV || qs != outS) {
      return false;
    }
    v[cp].to[cs] = static_cast<std::uint8_t>(first);
    v[cp].bk[cs] = 0;
    v[first].to[0] = static_cast<std::uint8_t>(cp);
    v[first].bk[0] = static_cast<std::uint8_t>(cs);
    // A convex cut meets the mesh in one cycle.
    // Reaching this return means that cycle collected every outside edge.
    return true;
  }

  bool place(int index, int inside, int outside, int generator, int faceOut, int faceIn) {
    const double inSide = side[inside];
    const double outSide = side[outside];
    const double span = inSide - outSide;
    if (span == 0.0) {
      return false;
    }
    const double fraction = inSide / span;
    auto &vertex = v[index];
    x[index] = x[inside] + fraction * (x[outside] - x[inside]);
    y[index] = y[inside] + fraction * (y[outside] - y[inside]);
    z[index] = z[inside] + fraction * (z[outside] - z[inside]);
    deg[index] = 3;
    vertex.face[0] = generator;
    vertex.face[1] = faceOut;
    vertex.face[2] = faceIn;
    vertex.to[0] = vertex.to[1] = vertex.to[2] = kNoVertex;
    vertex.bk[0] = vertex.bk[1] = vertex.bk[2] = kNoVertex;
    return true;
  }

  Vertex v[kMaxV];
  alignas(64) double x[kMaxV + 8]{};
  alignas(64) double y[kMaxV + 8]{};
  alignas(64) double z[kMaxV + 8]{};
  alignas(64) double side[kMaxV + 8]{};
  std::uint8_t deg[kMaxV]{};
  mutable std::uint16_t seen[kMaxV][kMaxDeg]{};
  mutable std::uint8_t poly[kMaxV]{};
  mutable std::uint16_t seenGen = 1;
  int nv = 0;
  double radiusSq = 0.0;
  bool useAvx2 = false;
  bool useAvx512 = false;
  bool failed = false;
  bool elongated = false;
  mutable bool boxClosed = false;
  int norder = 0;
  int resumeAt = -1;
  SearchBounds hull;
  std::vector<std::pair<double, int>> order;
  std::vector<std::pair<double, int>> orderScratch;
};

// The indexed polygon mesh shares plane tests and intersections across faces.
// The coordinate clipper handles marginal vertices and their degeneracies.
class IndexedCellClipper {
public:
  void reset(double hx, double hy, double hz) {
    half[0] = hx;
    half[1] = hy;
    half[2] = hz;
    periodicSeed = false;
    primed = true;
    useFallback = false;
    elongated = false;
    edgeLive = true;
    edge.reset(hx, hy, hz);
  }

  void resetPeriodic(double hx, double hy, double hz) {
    half[0] = hx;
    half[1] = hy;
    half[2] = hz;
    periodicSeed = true;
    primed = true;
    useFallback = false;
    elongated = false;
    edgeLive = true;
    edge.resetPeriodic(hx, hy, hz);
    // The polygon mesh loads its cube when it takes the cell.
  }

  // The coordinate clipper restarts from this cube.
  // A fallback that saw only the nearer planes can replay every plane.
  void reseed() {
    const double hx = half[0];
    const double hy = half[1];
    const double hz = half[2];
    if (periodicSeed) {
      resetPeriodic(hx, hy, hz);
    } else {
      reset(hx, hy, hz);
    }
  }

  void loadCube() {
    const double hx = half[0];
    const double hy = half[1];
    const double hz = half[2];
    radiusSq = hx * hx + hy * hy + hz * hz;
    cutsSinceHull = 0;
    hull.lower = {-hx, -hy, -hz};
    hull.upper = {hx, hy, hz};
    if (points.capacity() < 64) {
      points.reserve(64);
      sides.reserve(64);
      live.reserve(32);
      firstCrossing.reserve(64);
      crossings.reserve(32);
      capSuccessor.reserve(16);
      capNext.reserve(64);
      clipped.reserve(16);
    }
    points.resize(8);
    live.resize(points.size());
    std::iota(live.begin(), live.end(), std::size_t{0});
    active = 6;
    if (faces.size() < active) {
      faces.resize(active);
    }
    for (std::size_t corner = 0; corner < 8; ++corner) {
      points[corner][0] = corner & std::size_t{1} ? hx : -hx;
      points[corner][1] = corner & std::size_t{2} ? hy : -hy;
      points[corner][2] = corner & std::size_t{4} ? hz : -hz;
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
      const std::size_t u = std::size_t{1} << ((axis + 1) % 3);
      const std::size_t v = std::size_t{1} << ((axis + 2) % 3);
      const std::size_t high = std::size_t{1} << axis;
      faces[2 * axis].generator = periodicSeed ? (2 * axis) : noIndex;
      faces[2 * axis].vertices.assign({v, u | v, u, 0});
      faces[2 * axis + 1].generator = periodicSeed ? (2 * axis + 1) : noIndex;
      faces[2 * axis + 1].vertices.assign({high, high | u, high | u | v, high | v});
    }
  }

  bool adopt(const EdgeCell &src) {
    std::vector<Vec3> pts;
    std::vector<std::vector<int>> rings;
    std::vector<int> gens;
    if (!src.exportMesh(pts, rings, gens)) {
      return false;
    }
    points = std::move(pts);
    live.resize(points.size());
    std::iota(live.begin(), live.end(), std::size_t{0});
    if (faces.size() < rings.size()) {
      faces.resize(rings.size());
    }
    active = rings.size();
    for (std::size_t f = 0; f < active; ++f) {
      faces[f].generator = gens[f] < 0 ? noIndex : static_cast<std::size_t>(gens[f]);
      auto &dst = faces[f].vertices;
      const auto &ring = rings[f];
      dst.resize(ring.size());
      for (std::size_t k = 0; k < ring.size(); ++k) {
        dst[k] = static_cast<std::size_t>(ring[k]);
      }
    }
    radiusSq = src.radiusSquared();
    hull = src.bounds();
    useFallback = false;
    return true;
  }

  void noteCut() {
    refreshHull();
    if (elongated || ++cutsSinceHull == 8) {
      cutsSinceHull = 0;
      const double ex = hull.upper[0] - hull.lower[0];
      const double ey = hull.upper[1] - hull.lower[1];
      const double ez = hull.upper[2] - hull.lower[2];
      const double big = std::max(ex, std::max(ey, ez));
      const double small = std::min(ex, std::min(ey, ez));
      elongated = small > 0.0 && big > 2.5 * small;
    }
  }

  // False once the coordinate clipper owns the cell.
  bool applyOne(const std::vector<Vec3> &displacements, double distanceSq,
                std::size_t generator) {
    if (hull.misses(displacements[generator], distanceSq)) {
      return true;
    }
    const int status = cut(displacements[generator], 0.5 * distanceSq, generator);
    if (status < 0) {
      useFallback = true;
      const double pad = periodicSeed ? 1.01 : 1.0;
      fallback.reset(pad * half[0], pad * half[1], pad * half[2]);
      fallback.clip(displacements, 0);
      return false;
    }
    if (status > 0) {
      noteCut();
    }
    return true;
  }

  void clip(const std::vector<Vec3> &displacements, std::size_t first = 0) {
    if (useFallback) {
      const double pad = periodicSeed ? 1.01 : 1.0;
      fallback.reset(pad * half[0], pad * half[1], pad * half[2]);
      fallback.clip(displacements);
      return;
    }
    if (edgeLive) {
      const int built = edge.clip(displacements, first);
      if (built == 0) {
        radiusSq = edge.radiusSquared();
        hull = edge.bounds();
        elongated = edge.flat();
        return;
      }
      if (built > 0 && adopt(edge)) {
        edgeLive = false;
        elongated = edge.flat();
        cutsSinceHull = 0;
        const auto &seq = edge.planeOrder();
        const int end = edge.planeCount();
        for (int i = edge.resumePlane(); i < end; ++i) {
          const double distanceSq = seq[static_cast<std::size_t>(i)].first;
          if (distanceSq > 4.0 * radiusSq) {
            break;
          }
          if (distanceSq <= 0.0) {
            continue;
          }
          if (!applyOne(displacements, distanceSq,
                        static_cast<std::size_t>(seq[static_cast<std::size_t>(i)].second))) {
            return;
          }
        }
        return;
      }
      edgeLive = false;
      loadCube();
      first = periodicSeed ? 6 : 0;
    }
    order.clear();
    order.reserve(displacements.size() - first);
    for (std::size_t i = first; i < displacements.size(); ++i) {
      order.emplace_back(dot(displacements[i], displacements[i]), i);
    }
    std::sort(order.begin(), order.end());
    if (first == 0) {
      elongated = false;
      cutsSinceHull = 0;
    }
    for (const auto &[distanceSq, generator] : order) {
      if (distanceSq > 4.0 * radiusSq) {
        break;
      }
      if (distanceSq <= 0.0) {
        continue;
      }
      if (!applyOne(displacements, distanceSq, generator)) {
        return;
      }
    }
  }

  [[nodiscard]] bool canContinue() const { return primed && !useFallback; }

  // A flat cell can reject whole neighbour bins. The hull is the last
  // refresh, which contains the current vertices.
  [[nodiscard]] bool selectiveReject() const {
    return primed && !useFallback && elongated;
  }

  [[nodiscard]] double radiusSquared() const {
    if (useFallback) {
      return fallback.radiusSquared();
    }
    return edgeLive ? edge.radiusSquared() : radiusSq;
  }

  [[nodiscard]] bool hasBoxFace() const {
    if (useFallback) {
      return fallback.hasBoxFace();
    }
    if (edgeLive) {
      return edge.hasBoxFace();
    }
    for (std::size_t f = 0; f < active; ++f) {
      if (faces[f].generator == noIndex && faces[f].vertices.size() >= 3) {
        return true;
      }
    }
    return false;
  }

  [[nodiscard]] bool certifiedBy(const VacuumCert &cert) const {
    if (useFallback) {
      return fallback.certifiedBy(cert);
    }
    if (edgeLive) {
      return edge.certifiedBy(cert);
    }
    if (hasBoxFace() || live.empty()) {
      return false;
    }
    for (const std::size_t vertex : live) {
      if (!cert.holdsForVertex(points[vertex])) {
        return false;
      }
    }
    return true;
  }

  double measureFaces(const std::vector<Vec3> &disp,
                      std::vector<MeasuredFace> &outFaces,
                      std::vector<Vec3> &outVerts, bool emitVertices,
                      std::vector<double> &areasScratch,
                      std::vector<std::vector<Vec3>> &vertsScratch) const {
    if (!useFallback && edgeLive) {
      return edge.measureFaces(outFaces, outVerts, emitVertices);
    }
    areasScratch.resize(disp.size());
    if (emitVertices && vertsScratch.size() < disp.size()) {
      vertsScratch.resize(disp.size());
    }
    const double total =
        measure(areasScratch, emitVertices ? &vertsScratch : nullptr);
    outFaces.clear();
    if (emitVertices) {
      outVerts.clear();
    }
    for (std::size_t t = 0; t < areasScratch.size(); ++t) {
      const double a = areasScratch[t];
      if (!(a > 0.0)) {
        continue;
      }
      int vBegin = 0;
      int vCount = 0;
      if (emitVertices) {
        vBegin = static_cast<int>(outVerts.size());
        const auto &src = vertsScratch[t];
        vCount = static_cast<int>(src.size());
        outVerts.insert(outVerts.end(), src.begin(), src.end());
      }
      outFaces.push_back(
          {static_cast<int>(t), a, a * std::sqrt(dot(disp[t], disp[t])), vBegin,
           vCount});
    }
    return total;
  }

  double measure(std::vector<double> &areas, std::vector<std::vector<Vec3>> *vertices) const {
    if (useFallback) {
      return fallback.measure(areas, vertices);
    }
    if (edgeLive) {
      return edge.measure(areas, vertices);
    }
    std::fill(areas.begin(), areas.end(), 0.0);
    double total = 0.0;
    for (std::size_t f = 0; f < active; ++f) {
      const auto &face = faces[f];
      if (face.generator == noIndex) {
        continue;
      }
      auto *output = vertices == nullptr ? nullptr : &(*vertices)[face.generator];
      const double area = measureFace(
          face.vertices, [&](std::size_t vertex) -> const Vec3 & { return points[vertex]; }, output);
      areas[face.generator] = area;
      total += area;
    }
    return total;
  }

  template <typename Visit>
  void generators(Visit visitor) const {
    if (useFallback) {
      fallback.generators(visitor);
      return;
    }
    if (edgeLive) {
      edge.generators(visitor);
      return;
    }
    for (std::size_t i = 0; i < active; ++i) {
      if (faces[i].generator != noIndex) {
        visitor(faces[i].generator);
      }
    }
  }

  SearchBounds bounds() const {
    if (useFallback) {
      return fallback.bounds();
    }
    if (edgeLive) {
      return edge.bounds();
    }
    SearchBounds result;
    for (const std::size_t vertex : live) {
      result.extend(points[vertex]);
    }
    return result;
  }

private:
  static constexpr auto noIndex = std::numeric_limits<std::size_t>::max();
  struct Face {
    std::size_t generator = noIndex;
    std::vector<std::size_t> vertices;
  };
  struct Crossing {
    std::size_t inside;
    std::size_t vertex;
    std::size_t next;
  };

  void refreshHull() {
    if (live.empty()) {
      hull = {};
      return;
    }
    hull.lower = hull.upper = points[live.front()];
    for (std::size_t i = 1; i < live.size(); ++i) {
      hull.extend(points[live[i]]);
    }
  }

  std::size_t intersection(std::size_t inside, std::size_t outside) {
    for (auto crossing = firstCrossing[outside]; crossing != noIndex; crossing = crossings[crossing].next) {
      if (crossings[crossing].inside == inside) {
        return crossings[crossing].vertex;
      }
    }
    const auto &p = points[inside];
    const auto &q = points[outside];
    const double fraction = sides[inside] / (sides[inside] - sides[outside]);
    const auto vertex = points.size();
    points.push_back({p[0] + fraction * (q[0] - p[0]), p[1] + fraction * (q[1] - p[1]),
                      p[2] + fraction * (q[2] - p[2])});
    sides.push_back(0.0);
    live.push_back(vertex);
    capSuccessor.push_back(noIndex);
    capNext.push_back(-1);
    crossings.push_back({inside, vertex, firstCrossing[outside]});
    firstCrossing[outside] = crossings.size() - 1;
    return vertex;
  }

  // Strict cuts keep the original indexed cap. A vertex on the plane uses the
  // run walk below; either one returns -1 when the coordinate clipper must
  // take the whole cell.
  int strictFromSides(std::size_t generator) {
    crossings.clear();
    if (firstCrossing.size() < points.size()) {
      firstCrossing.resize(points.size(), noIndex);
    }
    for (const auto vertex : live) {
      if (sides[vertex] > 0.0) {
        firstCrossing[vertex] = noIndex;
      }
    }
    live.erase(std::remove_if(live.begin(), live.end(),
                              [&](std::size_t vertex) { return sides[vertex] > 0.0; }),
               live.end());
    const auto capStart = points.size();
    capSuccessor.clear();
    for (std::size_t f = 0; f < active;) {
      auto &vertices = faces[f].vertices;
      bool hits = false;
      for (const auto vertex : vertices) {
        if (sides[vertex] > 0.0) {
          hits = true;
          break;
        }
      }
      if (!hits) {
        ++f;
        continue;
      }
      clipped.clear();
      auto enter = noIndex;
      auto exit = noIndex;
      auto previous = vertices.back();
      for (const auto current : vertices) {
        const bool wasInside = sides[previous] < 0.0;
        const bool isInside = sides[current] < 0.0;
        if (isInside) {
          if (!wasInside) {
            enter = intersection(current, previous);
            clipped.push_back(enter);
          }
          clipped.push_back(current);
        } else if (wasInside) {
          exit = intersection(previous, current);
          clipped.push_back(exit);
        }
        previous = current;
      }
      if (enter != noIndex) {
        if (exit == noIndex || enter < capStart ||
            capSuccessor[enter - capStart] != noIndex) {
          return -1;
        }
        capSuccessor[enter - capStart] = exit;
      }
      if (clipped.empty()) {
        std::swap(faces[f], faces[--active]);
      } else {
        vertices.swap(clipped);
        ++f;
      }
    }
    if (capSuccessor.size() < 3) {
      return -1;
    }
    if (active == faces.size()) {
      faces.emplace_back();
    }
    auto &cap = faces[active++];
    cap.generator = generator;
    cap.vertices.clear();
    auto capVertex = capStart;
    for (std::size_t i = 0; i < capSuccessor.size(); ++i) {
      cap.vertices.push_back(capVertex);
      capVertex = capSuccessor[capVertex - capStart];
      if (capVertex == noIndex || capVertex < capStart ||
          (capVertex == capStart && i + 1 != capSuccessor.size())) {
        return -1;
      }
    }
    if (capVertex != capStart) {
      return -1;
    }
    radiusSq = 0.0;
    for (const std::size_t id : live) {
      radiusSq = std::max(radiusSq, dot(points[id], points[id]));
    }
    return 1;
  }

  // 1 if the plane cut the cell, 0 if it missed, -1 if the topology needs the
  // coordinate clipper.
  int cut(const Vec3 &normal, double rhs, std::size_t generator) {
    sides.resize(points.size());
    const double tolerance = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                             (rhs + std::sqrt(2.0 * rhs * radiusSq));
    bool outside = false;
    bool marginal = false;
    for (const auto i : live) {
      double side = dot(normal, points[i]) - rhs;
      if (std::abs(side) <= tolerance) {
        side = 0.0;
      }
      sides[i] = side;
      outside |= side > 0.0;
      marginal |= side == 0.0;
    }
    if (!outside) {
      return 0;
    }
    if (!marginal) {
      return strictFromSides(generator);
    }

    live.erase(std::remove_if(live.begin(), live.end(),
                              [&](std::size_t vertex) { return sides[vertex] > 0.0; }),
               live.end());
    crossings.clear();
    firstCrossing.assign(points.size(), noIndex);
    capNext.assign(points.size(), -1);

    for (std::size_t f = 0; f < active;) {
      auto &vertices = faces[f].vertices;
      bool hits = false;
      for (const auto vertex : vertices) {
        if (sides[vertex] > 0.0) {
          hits = true;
          break;
        }
      }
      if (!hits) {
        ++f;
        continue;
      }
      clipped.clear();
      auto previous = vertices.back();
      for (const auto current : vertices) {
        const double prev = sides[previous];
        const double here = sides[current];
        if (here <= 0.0) {
          if (prev > 0.0 && here < 0.0) {
            clipped.push_back(intersection(current, previous));
          }
          clipped.push_back(current);
        } else if (prev < 0.0) {
          clipped.push_back(intersection(previous, current));
        }
        previous = current;
      }
      if (clipped.size() < 2) {
        std::swap(faces[f], faces[--active]);
        continue;
      }
      const auto onPlane = [&](std::size_t vertex) { return sides[vertex] == 0.0; };
      const int n = static_cast<int>(clipped.size());
      int runStart = -1;
      for (int i = 0; i < n; ++i) {
        const auto prev = clipped[static_cast<std::size_t>((i + n - 1) % n)];
        if (onPlane(clipped[static_cast<std::size_t>(i)]) && !onPlane(prev)) {
          runStart = i;
          break;
        }
      }
      if (runStart < 0) {
        return -1;
      }
      run.clear();
      for (int k = 0; k < n; ++k) {
        const auto vertex = clipped[static_cast<std::size_t>((runStart + k) % n)];
        if (!onPlane(vertex)) {
          break;
        }
        run.push_back(vertex);
      }
      if (run.size() < 2) {
        return -1;
      }
      for (int k = static_cast<int>(run.size()) - 1; k > 0; --k) {
        const auto from = run[static_cast<std::size_t>(k)];
        const auto to = run[static_cast<std::size_t>(k - 1)];
        auto &link = capNext[from];
        if (link != -1 && static_cast<std::size_t>(link) != to) {
          return -1;
        }
        link = static_cast<int>(to);
      }
      if (clipped.size() < 3) {
        std::swap(faces[f], faces[--active]);
        continue;
      }
      vertices.swap(clipped);
      ++f;
    }

    int start = -1;
    int links = 0;
    for (std::size_t i = 0; i < capNext.size(); ++i) {
      if (capNext[i] >= 0) {
        ++links;
        if (start < 0) {
          start = static_cast<int>(i);
        }
      }
    }
    if (start < 0 || links < 3) {
      return -1;
    }
    capVerts.clear();
    int vertex = start;
    for (int guard = 0; guard <= links; ++guard) {
      capVerts.push_back(static_cast<std::size_t>(vertex));
      const int next = capNext[static_cast<std::size_t>(vertex)];
      if (next < 0) {
        return -1;
      }
      vertex = next;
      if (vertex == start) {
        break;
      }
    }
    if (vertex != start || static_cast<int>(capVerts.size()) != links) {
      return -1;
    }
    if (active == faces.size()) {
      faces.emplace_back();
    }
    auto &cap = faces[active++];
    cap.generator = generator;
    cap.vertices.swap(capVerts);

    radiusSq = 0.0;
    for (const std::size_t id : live) {
      radiusSq = std::max(radiusSq, dot(points[id], points[id]));
    }
    return 1;
  }

  CoordinateCellClipper fallback;
  EdgeCell edge;
  bool periodicSeed = false;
  bool edgeLive = false;
  bool useFallback = false;
  bool primed = false;
  bool elongated = false;
  int cutsSinceHull = 0;
  double half[3]{};
  double radiusSq = 0.0;
  std::size_t active = 0;
  std::vector<Face> faces;
  std::vector<Vec3> points;
  std::vector<std::size_t> live;
  std::vector<double> sides;
  std::vector<std::size_t> firstCrossing;
  std::vector<Crossing> crossings;
  std::vector<std::size_t> clipped;
  std::vector<std::size_t> capSuccessor;
  std::vector<int> capNext;
  std::vector<std::size_t> run;
  std::vector<std::size_t> capVerts;
  std::vector<std::pair<double, std::size_t>> order;
  SearchBounds hull;
};

// Periodic bins for an orthorhombic box. A retry walks only the new shell,
// in this translation unit, instead of calling back once per neighbour.
struct OrthoGrid {
  double origin[3]{};
  double length[3]{};
  double invLen[3]{};
  double binW[3]{};
  double invBinW[3]{};
  double epsPad[3]{};
  int nbin[3]{};
  bool allInBox = true;
  bool useAvx2 = false;
  bool useAvx512 = false;
  double ringMax2 = 0.0;
  std::vector<int> offsets;
  std::vector<int> ids;
  std::vector<int> homeX;
  std::vector<int> homeY;
  std::vector<int> homeZ;
  std::vector<int> atomImgX;
  std::vector<int> atomImgY;
  std::vector<int> atomImgZ;
  std::vector<int> countScratch;
  std::vector<int> cursorScratch;
  // Coordinates in bin order so a shell scan is sequential.
  std::vector<double> px;
  std::vector<double> py;
  std::vector<double> pz;

  struct alignas(16) RingStep {
    double blockMin2 = 0.0;
    std::int16_t dx = 0;
    std::int16_t dy = 0;
    std::int16_t dz = 0;
  };
  std::vector<RingStep> ring;

  static void wrapIndex(int unwrapped, int n, int &bin, int &shift) {
    if (unwrapped >= 0 && unwrapped < n) {
      shift = 0;
      bin = unwrapped;
      return;
    }
    if (unwrapped >= n && unwrapped < 2 * n) {
      shift = 1;
      bin = unwrapped - n;
      return;
    }
    if (unwrapped < 0 && unwrapped >= -n) {
      shift = -1;
      bin = unwrapped + n;
      return;
    }
    if (unwrapped >= 0) {
      shift = unwrapped / n;
      bin = unwrapped - shift * n;
      return;
    }
    shift = -((-unwrapped + n - 1) / n);
    bin = unwrapped - shift * n;
  }

  void build(const double *xyz, int nAtoms, double ox, double oy, double oz,
             double lx, double ly, double lz, double edge,
             double ringRadius = 0.0) {
    origin[0] = ox;
    origin[1] = oy;
    origin[2] = oz;
    length[0] = lx;
    length[1] = ly;
    length[2] = lz;
    const double len[3] = {lx, ly, lz};
    double safeEdge = std::max(edge, 1e-6 * std::max({lx, ly, lz}));
    const double maxCells = static_cast<double>(std::max(4 * nAtoms, 4096));
    for (int axis = 0; axis < 3; ++axis) {
      invLen[axis] = 1.0 / len[axis];
      epsPad[axis] = 1e-11 * len[axis];
      nbin[axis] = std::max(1, static_cast<int>(std::floor(len[axis] / safeEdge)));
    }
    const double rawCells = static_cast<double>(nbin[0]) *
                            static_cast<double>(nbin[1]) *
                            static_cast<double>(nbin[2]);
    if (rawCells > maxCells) {
      safeEdge *= std::cbrt(rawCells / maxCells) * 1.01;
      for (int axis = 0; axis < 3; ++axis) {
        nbin[axis] = std::max(1, static_cast<int>(std::floor(len[axis] / safeEdge)));
      }
      while (static_cast<double>(nbin[0]) * static_cast<double>(nbin[1]) *
                 static_cast<double>(nbin[2]) >
             maxCells) {
        int big = 0;
        if (nbin[1] > nbin[big]) {
          big = 1;
        }
        if (nbin[2] > nbin[big]) {
          big = 2;
        }
        if (nbin[big] <= 1) {
          break;
        }
        nbin[big] = std::max(1, nbin[big] / 2);
      }
    }
    for (int axis = 0; axis < 3; ++axis) {
      binW[axis] = len[axis] / static_cast<double>(nbin[axis]);
      invBinW[axis] = 1.0 / binW[axis];
    }
    const int nCells = nbin[0] * nbin[1] * nbin[2];
    countScratch.assign(static_cast<std::size_t>(nCells), 0);
    homeX.resize(static_cast<std::size_t>(nAtoms));
    homeY.resize(static_cast<std::size_t>(nAtoms));
    homeZ.resize(static_cast<std::size_t>(nAtoms));
    allInBox = true;
    const double scale0 = invLen[0] * static_cast<double>(nbin[0]);
    const double scale1 = invLen[1] * static_cast<double>(nbin[1]);
    const double scale2 = invLen[2] * static_cast<double>(nbin[2]);
    auto clampSlot = [](int slot, int limit) {
      return slot < 0 ? 0 : (slot >= limit ? limit - 1 : slot);
    };
    for (int atom = 0; atom < nAtoms; ++atom) {
      const double cx = xyz[3 * atom];
      const double cy = xyz[3 * atom + 1];
      const double cz = xyz[3 * atom + 2];
      const double fx = (cx - ox) * invLen[0];
      const double fy = (cy - oy) * invLen[1];
      const double fz = (cz - oz) * invLen[2];
      int bx = 0;
      int by = 0;
      int bz = 0;
      if (fx >= 0.0 && fx < 1.0 && fy >= 0.0 && fy < 1.0 && fz >= 0.0 &&
          fz < 1.0) {
        bx = clampSlot(static_cast<int>(fx * static_cast<double>(nbin[0])),
                       nbin[0]);
        by = clampSlot(static_cast<int>(fy * static_cast<double>(nbin[1])),
                       nbin[1]);
        bz = clampSlot(static_cast<int>(fz * static_cast<double>(nbin[2])),
                       nbin[2]);
      } else {
        if (allInBox) {
          allInBox = false;
          atomImgX.assign(static_cast<std::size_t>(nAtoms), 0);
          atomImgY.assign(static_cast<std::size_t>(nAtoms), 0);
          atomImgZ.assign(static_cast<std::size_t>(nAtoms), 0);
        }
        const int ix = static_cast<int>(std::floor(fx));
        const int iy = static_cast<int>(std::floor(fy));
        const int iz = static_cast<int>(std::floor(fz));
        atomImgX[static_cast<std::size_t>(atom)] = ix;
        atomImgY[static_cast<std::size_t>(atom)] = iy;
        atomImgZ[static_cast<std::size_t>(atom)] = iz;
        const double wx = cx - static_cast<double>(ix) * lx;
        const double wy = cy - static_cast<double>(iy) * ly;
        const double wz = cz - static_cast<double>(iz) * lz;
        bx = clampSlot(static_cast<int>(std::floor((wx - ox) * scale0)),
                       nbin[0]);
        by = clampSlot(static_cast<int>(std::floor((wy - oy) * scale1)),
                       nbin[1]);
        bz = clampSlot(static_cast<int>(std::floor((wz - oz) * scale2)),
                       nbin[2]);
      }
      homeX[static_cast<std::size_t>(atom)] = bx;
      homeY[static_cast<std::size_t>(atom)] = by;
      homeZ[static_cast<std::size_t>(atom)] = bz;
      const int cell = (bz * nbin[1] + by) * nbin[0] + bx;
      ++countScratch[static_cast<std::size_t>(cell)];
    }
    offsets.resize(static_cast<std::size_t>(nCells) + 1);
    offsets[0] = 0;
    for (int cell = 0; cell < nCells; ++cell) {
      offsets[static_cast<std::size_t>(cell) + 1] =
          offsets[static_cast<std::size_t>(cell)] +
          countScratch[static_cast<std::size_t>(cell)];
    }
    ids.resize(static_cast<std::size_t>(nAtoms));
    px.resize(static_cast<std::size_t>(nAtoms));
    py.resize(static_cast<std::size_t>(nAtoms));
    pz.resize(static_cast<std::size_t>(nAtoms));
    cursorScratch.assign(offsets.begin(), offsets.end());
    for (int atom = 0; atom < nAtoms; ++atom) {
      const auto ua = static_cast<std::size_t>(atom);
      const int cell = (homeZ[ua] * nbin[1] + homeY[ua]) * nbin[0] + homeX[ua];
      const int slot = cursorScratch[static_cast<std::size_t>(cell)]++;
      const auto us = static_cast<std::size_t>(slot);
      ids[us] = atom;
      if (allInBox) {
        px[us] = xyz[3 * atom];
        py[us] = xyz[3 * atom + 1];
        pz[us] = xyz[3 * atom + 2];
      } else {
        px[us] = xyz[3 * atom] - static_cast<double>(atomImgX[ua]) * lx;
        py[us] = xyz[3 * atom + 1] - static_cast<double>(atomImgY[ua]) * ly;
        pz[us] = xyz[3 * atom + 2] - static_cast<double>(atomImgZ[ua]) * lz;
      }
    }
    ring.clear();
    ringMax2 = 0.0;
    if (ringRadius > 0.0) {
      double rTarget = ringRadius;
      int reach[3];
      for (;;) {
        for (int axis = 0; axis < 3; ++axis) {
          reach[axis] =
              static_cast<int>(std::ceil(rTarget / binW[axis])) + 1;
        }
        const double totalSteps =
            (2.0 * reach[0] + 1.0) * (2.0 * reach[1] + 1.0) *
            (2.0 * reach[2] + 1.0);
        if (totalSteps <= 16384.0 || rTarget <= 0.0) {
          break;
        }
        rTarget *= 0.85;
      }
      ringMax2 = rTarget * rTarget;
      for (int dz = -reach[2]; dz <= reach[2]; ++dz) {
        const double bz =
            dz == 0
                ? 0.0
                : std::max(0.0,
                           static_cast<double>(std::abs(dz) - 1) * binW[2] -
                               epsPad[2]);
        const double bz2 = bz * bz;
        if (bz2 > ringMax2) {
          continue;
        }
        for (int dy = -reach[1]; dy <= reach[1]; ++dy) {
          const double by =
              dy == 0
                  ? 0.0
                  : std::max(0.0,
                             static_cast<double>(std::abs(dy) - 1) * binW[1] -
                                 epsPad[1]);
          const double byz2 = by * by + bz2;
          if (byz2 > ringMax2) {
            continue;
          }
          for (int dx = -reach[0]; dx <= reach[0]; ++dx) {
            const double bx =
                dx == 0
                    ? 0.0
                    : std::max(0.0,
                               static_cast<double>(std::abs(dx) - 1) * binW[0] -
                                   epsPad[0]);
            const double bmin2 = bx * bx + byz2;
            if (bmin2 > ringMax2) {
              continue;
            }
            ring.push_back({bmin2, static_cast<std::int16_t>(dx),
                            static_cast<std::int16_t>(dy),
                            static_cast<std::int16_t>(dz)});
          }
        }
      }
      const double bw0 = binW[0];
      const double bw1 = binW[1];
      const double bw2 = binW[2];
      // Order steps by exact lower bound first, then by bin-center distance.
      // Face-adjacent bins then shrink the cell before edge or corner bins run.
      std::sort(ring.begin(), ring.end(),
                [bw0, bw1, bw2](const RingStep &a, const RingStep &b) {
                  if (a.blockMin2 != b.blockMin2) {
                    return a.blockMin2 < b.blockMin2;
                  }
                  const double ax = static_cast<double>(a.dx) * bw0;
                  const double ay = static_cast<double>(a.dy) * bw1;
                  const double az = static_cast<double>(a.dz) * bw2;
                  const double bx = static_cast<double>(b.dx) * bw0;
                  const double by = static_cast<double>(b.dy) * bw1;
                  const double bz = static_cast<double>(b.dz) * bw2;
                  return ax * ax + ay * ay + az * az <
                         bx * bx + by * by + bz * bz;
                });
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    const seams::cpu::Features &cpu = seams::cpu::features();
    const bool allowed = seams::cpu::simdKernelsAllowed();
    useAvx2 = cpu.avx2 && allowed;
    useAvx512 = cpu.avx512f && cpu.avx512dq && allowed;
#else
    useAvx2 = false;
    useAvx512 = false;
#endif
  }

  // One periodic image of a bin.
  // Store the squared distance to the closest point of that bin in near2.
  // Bins can be clipped from the inside outward.
  struct BinRef {
    double near2 = 0.0;
    int first = 0;
    int last = 0;
    int bx = 0;
    int by = 0;
    int bz = 0;
    int sx = 0;
    int sy = 0;
    int sz = 0;
  };

  // True when every displacement of this bin image misses the kept hull.
  bool binMissesKept(const BinRef &bin, double siteX, double siteY,
                     double siteZ, const SearchBounds &kept) const {
    const int b[3] = {bin.bx, bin.by, bin.bz};
    const int sh[3] = {bin.sx, bin.sy, bin.sz};
    const double at[3] = {siteX, siteY, siteZ};
    double dLo[3];
    double dHi[3];
    for (int axis = 0; axis < 3; ++axis) {
      const double lo = origin[axis] + static_cast<double>(b[axis]) * binW[axis] +
                        static_cast<double>(sh[axis]) * length[axis] - epsPad[axis];
      const double hi = lo + binW[axis] + 2.0 * epsPad[axis];
      dLo[axis] = at[axis] - hi;
      dHi[axis] = at[axis] - lo;
    }
    return kept.binMisses(dLo[0], dHi[0], dLo[1], dHi[1], dLo[2], dHi[2], 0.0);
  }

  void wrappedSite(int site, const double *xyz, double &siteX, double &siteY,
                   double &siteZ, int &imgX, int &imgY, int &imgZ) const {
    if (allInBox) {
      siteX = xyz[3 * site];
      siteY = xyz[3 * site + 1];
      siteZ = xyz[3 * site + 2];
      imgX = 0;
      imgY = 0;
      imgZ = 0;
    } else {
      const auto us = static_cast<std::size_t>(site);
      imgX = atomImgX[us];
      imgY = atomImgY[us];
      imgZ = atomImgZ[us];
      siteX = xyz[3 * site] - static_cast<double>(imgX) * length[0];
      siteY = xyz[3 * site + 1] - static_cast<double>(imgY) * length[1];
      siteZ = xyz[3 * site + 2] - static_cast<double>(imgZ) * length[2];
    }
  }

  // The slice tests make this walk too large for the bulk clip.
  // That clip is slower with the walk inlined.
  // The walk is a separate call.
  template <typename Fn>
  [[gnu::noinline]]
  void forEachBin(int site, const double *xyz, double inner2, double outer2,
                  Fn &&fn, const SearchBounds *keptHull = nullptr) const {
    if (!(outer2 > 0.0) || !std::isfinite(outer2)) {
      return;
    }
    double siteX = 0.0;
    double siteY = 0.0;
    double siteZ = 0.0;
    int imgX = 0;
    int imgY = 0;
    int imgZ = 0;
    wrappedSite(site, xyz, siteX, siteY, siteZ, imgX, imgY, imgZ);
    const auto us = static_cast<std::size_t>(site);
    const int home[3] = {homeX[us], homeY[us], homeZ[us]};
    const double outer = std::sqrt(outer2);
    int reach[3];
    for (int axis = 0; axis < 3; ++axis) {
      reach[axis] = static_cast<int>(std::ceil(outer / binW[axis])) + 1;
    }
    // Each axis wraps and measures its bins once for this site.
    // The triple loop then adds the same terms in the same order.
    struct AxisBin {
      int bin = 0;
      int shift = 0;
      double lo = 0.0;
      double hi = 0.0;
      double near2 = 0.0;
      double far2 = 0.0;
    };
    thread_local std::vector<AxisBin> axisBins[3];
    const double siteCoord[3] = {siteX, siteY, siteZ};
    for (int axis = 0; axis < 3; ++axis) {
      auto &lanes = axisBins[axis];
      lanes.resize(static_cast<std::size_t>(2 * reach[axis] + 1));
      for (int d = -reach[axis]; d <= reach[axis]; ++d) {
        AxisBin &lane = lanes[static_cast<std::size_t>(d + reach[axis])];
        wrapIndex(home[axis] + d, nbin[axis], lane.bin, lane.shift);
        lane.lo = origin[axis] + static_cast<double>(lane.bin) * binW[axis] +
                  static_cast<double>(lane.shift) * length[axis] - epsPad[axis];
        lane.hi = lane.lo + binW[axis] + 2.0 * epsPad[axis];
        const double at = siteCoord[axis];
        const double nearGap =
            at < lane.lo ? lane.lo - at : (at > lane.hi ? at - lane.hi : 0.0);
        const double farGap = std::abs(at - lane.lo) > std::abs(at - lane.hi)
                                  ? at - lane.lo
                                  : at - lane.hi;
        lane.near2 = nearGap * nearGap;
        lane.far2 = farGap * farGap;
      }
    }
    // A bin past the search ball is not visited.
    // One extra index on each side keeps a bin the ball only grazes.
    const auto axisSpan = [&](int axis, double siteAt, double slack,
                              int &begin, int &end) {
      const double width = binW[axis];
      const double u = (siteAt - origin[axis]) / width;
      const double rad = std::sqrt(std::max(0.0, slack)) / width;
      const int low = static_cast<int>(std::floor(u - 1.0 - rad)) - 1;
      const int high = static_cast<int>(std::ceil(u + rad)) + 1;
      begin = std::max(-reach[axis], low - home[axis]);
      end = std::min(reach[axis], high - home[axis]);
    };
    const AxisBin *xLanes = axisBins[0].data() + reach[0];
    const AxisBin *yLanes = axisBins[1].data() + reach[1];
    const AxisBin *zLanes = axisBins[2].data() + reach[2];
    int zBegin = 0;
    int zEnd = 0;
    axisSpan(2, siteZ, outer2, zBegin, zEnd);
    for (int dz = zBegin; dz <= zEnd; ++dz) {
      const AxisBin &lz = zLanes[dz];
      const int bz = lz.bin;
      const int sz = lz.shift;
      const double z0 = lz.lo;
      const double z1 = lz.hi;
      if (lz.near2 > outer2) {
        continue;
      }
      if (keptHull != nullptr &&
          keptHull->sliceMisses(2, siteZ - z1, siteZ - z0, outer2)) {
        continue;
      }
      int yBegin = 0;
      int yEnd = 0;
      axisSpan(1, siteY, outer2 - lz.near2, yBegin, yEnd);
      for (int dy = yBegin; dy <= yEnd; ++dy) {
        const AxisBin &ly = yLanes[dy];
        const int by = ly.bin;
        const int sy = ly.shift;
        const double y0 = ly.lo;
        const double y1 = ly.hi;
        const double yzNear = ly.near2 + lz.near2;
        if (yzNear > outer2) {
          continue;
        }
        if (keptHull != nullptr &&
            keptHull->rowMisses(siteY - y1, siteY - y0, siteZ - z1, siteZ - z0,
                                outer2)) {
          continue;
        }
        int xBegin = 0;
        int xEnd = 0;
        axisSpan(0, siteX, outer2 - yzNear, xBegin, xEnd);
        for (int dx = xBegin; dx <= xEnd; ++dx) {
          const AxisBin &lx = xLanes[dx];
          const int bx = lx.bin;
          const int sx = lx.shift;
          const int cell = (bz * nbin[1] + by) * nbin[0] + bx;
          const int first = offsets[static_cast<std::size_t>(cell)];
          const int last = offsets[static_cast<std::size_t>(cell) + 1];
          if (first == last) {
            continue;
          }
          const double x0 = lx.lo;
          const double x1 = lx.hi;
          const double near2 = lx.near2 + yzNear;
          if (near2 > outer2) {
            continue;
          }
          if (lx.far2 + ly.far2 + lz.far2 <= inner2) {
            continue;
          }
          if (keptHull != nullptr &&
              keptHull->binMisses(siteX - x1, siteX - x0, siteY - y1,
                                  siteY - y0, siteZ - z1, siteZ - z0, 0.0)) {
            continue;
          }
          fn(BinRef{near2, first, last, bx, by, bz, sx, sy, sz});
        }
      }
    }
  }

  template <typename Visit>
  void emit(const BinRef &bin, double siteX, double siteY, double siteZ,
            int imgX, int imgY, int imgZ, double inner2, double outer2,
            Visit &&accept, const SearchBounds *keptHull = nullptr) const {
#if !(defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)))
    (void)keptHull;
#endif
    const double xShift = static_cast<double>(bin.sx) * length[0];
    const double yShift = static_cast<double>(bin.sy) * length[1];
    const double zShift = static_cast<double>(bin.sz) * length[2];
    const double *xs = px.data() + bin.first;
    const double *ys = py.data() + bin.first;
    const double *zs = pz.data() + bin.first;
    const int *id = ids.data() + bin.first;
    const int span = bin.last - bin.first;
    int slot = 0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (span >= 4 && (useAvx512 || useAvx2)) {
      // A bin covers a few dozen sites.
      // One buffer collects the hits.
      int hitId[64];
      double hitX[64], hitY[64], hitZ[64], hitD2[64];
      const double ulp =
          kPlaneComparisonUlps * std::numeric_limits<double>::epsilon();
      const auto emitHits = [&](int kept) {
        if (allInBox) {
          for (int k = 0; k < kept; ++k) {
            accept(hitId[k], hitX[k], hitY[k], hitZ[k], hitD2[k], bin.sx,
                   bin.sy, bin.sz);
          }
        } else {
          for (int k = 0; k < kept; ++k) {
            const int nb = hitId[k];
            const auto un = static_cast<std::size_t>(nb);
            accept(nb, hitX[k], hitY[k], hitZ[k], hitD2[k],
                   imgX - atomImgX[un] + bin.sx, imgY - atomImgY[un] + bin.sy,
                   imgZ - atomImgZ[un] + bin.sz);
          }
        }
      };
      if (useAvx512) {
        while (slot + 8 <= span) {
          const int chunk = std::min(64, span - slot);
          const int aligned = chunk - (chunk % 8);
          const int kept =
              keptHull != nullptr
                  ? orthoShellHull8(xs + slot, ys + slot, zs + slot, id + slot,
                                    aligned, siteX, siteY, siteZ, xShift,
                                    yShift, zShift, inner2, outer2,
                                    keptHull->lower.data(),
                                    keptHull->upper.data(), ulp, hitId, hitX,
                                    hitY, hitZ, hitD2, 64)
                  : orthoShell8(xs + slot, ys + slot, zs + slot, id + slot,
                                aligned, siteX, siteY, siteZ, xShift, yShift,
                                zShift, inner2, outer2, hitId, hitX, hitY,
                                hitZ, hitD2, 64);
          emitHits(kept);
          slot += aligned;
        }
      }
      while (useAvx2 && slot + 4 <= span) {
        const int chunk = std::min(64, span - slot);
        const int aligned = chunk - (chunk % 4);
        const int kept =
            keptHull != nullptr
                ? orthoShellHull4(xs + slot, ys + slot, zs + slot, id + slot,
                                  aligned, siteX, siteY, siteZ, xShift, yShift,
                                  zShift, inner2, outer2,
                                  keptHull->lower.data(),
                                  keptHull->upper.data(), ulp, hitId, hitX,
                                  hitY, hitZ, hitD2, 64)
                : orthoShell4(xs + slot, ys + slot, zs + slot, id + slot,
                              aligned, siteX, siteY, siteZ, xShift, yShift,
                              zShift, inner2, outer2, hitId, hitX, hitY, hitZ,
                              hitD2, 64);
        emitHits(kept);
        slot += aligned;
      }
    }
#endif
    for (; slot < span; ++slot) {
      const double vx = siteX - xs[slot] - xShift;
      const double vy = siteY - ys[slot] - yShift;
      const double vz = siteZ - zs[slot] - zShift;
      const double squared = vx * vx + vy * vy + vz * vz;
      if (squared <= inner2 || squared > outer2) {
        continue;
      }
      if (keptHull != nullptr && keptHull->misses(Vec3{vx, vy, vz}, squared)) {
        continue;
      }
      if (allInBox) {
        accept(id[slot], vx, vy, vz, squared, bin.sx, bin.sy, bin.sz);
      } else {
        const int nb = id[slot];
        const auto un = static_cast<std::size_t>(nb);
        accept(nb, vx, vy, vz, squared, imgX - atomImgX[un] + bin.sx,
               imgY - atomImgY[un] + bin.sy, imgZ - atomImgZ[un] + bin.sz);
      }
    }
  }

  template <typename Visit>
  void visit(int site, const double *xyz, double inner2, double outer2,
             Visit &&accept, const SearchBounds *keptHull = nullptr) const {
    double siteX = 0.0;
    double siteY = 0.0;
    double siteZ = 0.0;
    int imgX = 0;
    int imgY = 0;
    int imgZ = 0;
    wrappedSite(site, xyz, siteX, siteY, siteZ, imgX, imgY, imgZ);
    forEachBin(
        site, xyz, inner2, outer2,
        [&](const BinRef &bin) {
          emit(bin, siteX, siteY, siteZ, imgX, imgY, imgZ, inner2, outer2,
               accept, keptHull);
        },
        keptHull);
  }

  // Gather a local seed ball first so the opening clip runs in distance order.
  // Then walk only pre-sorted bins that overlap the hull until the cell closes.
  template <typename LimitFn, typename BoundsFn, typename AcceptFn,
            typename AfterBinFn>
  bool walkRing(int site, const double *xyz, double seedRadiusSq,
                LimitFn &&getLimit, BoundsFn &&getBounds, AcceptFn &&accept,
                AfterBinFn &&afterBin) const {
    double siteX = 0.0;
    double siteY = 0.0;
    double siteZ = 0.0;
    int imgX = 0;
    int imgY = 0;
    int imgZ = 0;
    wrappedSite(site, xyz, siteX, siteY, siteZ, imgX, imgY, imgZ);
    const auto us = static_cast<std::size_t>(site);
    const int hx = homeX[us];
    const int hy = homeY[us];
    const int hz = homeZ[us];
    const double seed2 = std::min(seedRadiusSq, ringMax2);
    const SearchBounds emptyHull{};
    const double minSafeW =
        std::min(binW[0] - epsPad[0],
                 std::min(binW[1] - epsPad[1], binW[2] - epsPad[2]));
    if (minSafeW > 0.0 && seed2 < minSafeW * minSafeW) {
      int bx3[3], sx3[3], by3[3], sy3[3], bz3[3], sz3[3];
      double dx2_3[3], dy2_3[3], dz2_3[3];
      for (int k = 0; k < 3; ++k) {
        const int d = k - 1;
        wrapIndex(hx + d, nbin[0], bx3[k], sx3[k]);
        const double x0 = origin[0] + static_cast<double>(bx3[k]) * binW[0] +
                          static_cast<double>(sx3[k]) * length[0] - epsPad[0];
        const double x1 = x0 + binW[0] + 2.0 * epsPad[0];
        const double dn =
            siteX < x0 ? x0 - siteX : (siteX > x1 ? siteX - x1 : 0.0);
        dx2_3[k] = dn * dn;

        wrapIndex(hy + d, nbin[1], by3[k], sy3[k]);
        const double y0 = origin[1] + static_cast<double>(by3[k]) * binW[1] +
                          static_cast<double>(sy3[k]) * length[1] - epsPad[1];
        const double y1 = y0 + binW[1] + 2.0 * epsPad[1];
        const double yn =
            siteY < y0 ? y0 - siteY : (siteY > y1 ? siteY - y1 : 0.0);
        dy2_3[k] = yn * yn;

        wrapIndex(hz + d, nbin[2], bz3[k], sz3[k]);
        const double z0 = origin[2] + static_cast<double>(bz3[k]) * binW[2] +
                          static_cast<double>(sz3[k]) * length[2] - epsPad[2];
        const double z1 = z0 + binW[2] + 2.0 * epsPad[2];
        const double zn =
            siteZ < z0 ? z0 - siteZ : (siteZ > z1 ? siteZ - z1 : 0.0);
        dz2_3[k] = zn * zn;
      }
      for (int kz = 0; kz < 3; ++kz) {
        if (dz2_3[kz] > seed2) {
          continue;
        }
        const int bz = bz3[kz];
        const int sz = sz3[kz];
        const int zRow = bz * nbin[1];
        for (int ky = 0; ky < 3; ++ky) {
          const double dyz2 = dz2_3[kz] + dy2_3[ky];
          if (dyz2 > seed2) {
            continue;
          }
          const int by = by3[ky];
          const int sy = sy3[ky];
          const int yzRow = (zRow + by) * nbin[0];
          for (int kx = 0; kx < 3; ++kx) {
            const double near2 = dyz2 + dx2_3[kx];
            if (near2 > seed2) {
              continue;
            }
            const int bx = bx3[kx];
            const int cell = yzRow + bx;
            const int first = offsets[static_cast<std::size_t>(cell)];
            const int last = offsets[static_cast<std::size_t>(cell) + 1];
            if (first == last) {
              continue;
            }
            emit(BinRef{near2, first, last, bx, by, bz, sx3[kx], sy, sz}, siteX,
                 siteY, siteZ, imgX, imgY, imgZ, -1.0, seed2,
                 [&](int nb, double vx, double vy, double vz, double d2,
                     int rsx, int rsy, int rsz) {
                   accept(nb, vx, vy, vz, d2, rsx, rsy, rsz, emptyHull, false);
                 });
          }
        }
      }
    } else {
      for (const RingStep &step : ring) {
        if (step.blockMin2 > seed2) {
          break;
        }
        int bx = 0;
        int by = 0;
        int bz = 0;
        int sx = 0;
        int sy = 0;
        int sz = 0;
        wrapIndex(hx + step.dx, nbin[0], bx, sx);
        wrapIndex(hy + step.dy, nbin[1], by, sy);
        wrapIndex(hz + step.dz, nbin[2], bz, sz);
        const int cell = (bz * nbin[1] + by) * nbin[0] + bx;
        const int first = offsets[static_cast<std::size_t>(cell)];
        const int last = offsets[static_cast<std::size_t>(cell) + 1];
        if (first == last) {
          continue;
        }
        const double x0 = origin[0] + static_cast<double>(bx) * binW[0] +
                          static_cast<double>(sx) * length[0] - epsPad[0];
        const double x1 = x0 + binW[0] + 2.0 * epsPad[0];
        const double dxNear =
            siteX < x0 ? x0 - siteX : (siteX > x1 ? siteX - x1 : 0.0);
        const double dx2 = dxNear * dxNear;
        if (dx2 > seed2) {
          continue;
        }
        const double y0 = origin[1] + static_cast<double>(by) * binW[1] +
                          static_cast<double>(sy) * length[1] - epsPad[1];
        const double y1 = y0 + binW[1] + 2.0 * epsPad[1];
        const double dyNear =
            siteY < y0 ? y0 - siteY : (siteY > y1 ? siteY - y1 : 0.0);
        const double dxy2 = dx2 + dyNear * dyNear;
        if (dxy2 > seed2) {
          continue;
        }
        const double z0 = origin[2] + static_cast<double>(bz) * binW[2] +
                          static_cast<double>(sz) * length[2] - epsPad[2];
        const double z1 = z0 + binW[2] + 2.0 * epsPad[2];
        const double dzNear =
            siteZ < z0 ? z0 - siteZ : (siteZ > z1 ? siteZ - z1 : 0.0);
        const double near2 = dxy2 + dzNear * dzNear;
        if (near2 > seed2) {
          continue;
        }
        emit(BinRef{near2, first, last, bx, by, bz, sx, sy, sz}, siteX, siteY,
             siteZ, imgX, imgY, imgZ, -1.0, seed2,
             [&](int nb, double vx, double vy, double vz, double d2, int rsx,
                 int rsy, int rsz) {
               accept(nb, vx, vy, vz, d2, rsx, rsy, rsz, emptyHull, false);
             });
      }
    }
    afterBin();
    double limit = getLimit();
    if (limit <= seed2) {
      return true;
    }
    SearchBounds hull = getBounds();
    int minDx = 0;
    int maxDx = 0;
    int minDy = 0;
    int maxDy = 0;
    int minDz = 0;
    int maxDz = 0;
    constexpr int kAxisMax = 33;
    int baseDx = 0, baseDy = 0, baseDz = 0;
    int lenDx = 0, lenDy = 0, lenDz = 0;
    int axBin[kAxisMax], axSh[kAxisMax];
    int ayBin[kAxisMax], aySh[kAxisMax];
    int azBin[kAxisMax], azSh[kAxisMax];
    double axDLo[kAxisMax], axDHi[kAxisMax], axNear2[kAxisMax], axFar2[kAxisMax], axHull[kAxisMax];
    double ayDLo[kAxisMax], ayDHi[kAxisMax], ayNear2[kAxisMax], ayFar2[kAxisMax], ayHull[kAxisMax];
    double azDLo[kAxisMax], azDHi[kAxisMax], azNear2[kAxisMax], azFar2[kAxisMax], azHull[kAxisMax];
    bool useAxisTable = false;
    auto maxOne1d = [](double vLo, double vHi, double a, double b) {
      const double d0 = std::clamp(vLo, a, b);
      const double d1 = std::clamp(vHi, a, b);
      return std::max(d0 * (2.0 * vLo - d0), d1 * (2.0 * vHi - d1));
    };
    const auto fillAxisGeom = [&](int axis, int homeIdx, double sitePos,
                                  int minD, int maxD, int *bOut, int *sOut,
                                  double *dLoOut, double *dHiOut,
                                  double *near2Out, double *far2Out,
                                  double *hullOut) {
      const double vLo = hull.lower[static_cast<std::size_t>(axis)];
      const double vHi = hull.upper[static_cast<std::size_t>(axis)];
      for (int d = minD; d <= maxD; ++d) {
        const int idx = d - minD;
        int b = 0;
        int s = 0;
        wrapIndex(homeIdx + d, nbin[axis], b, s);
        bOut[idx] = b;
        sOut[idx] = s;
        const double p0 = origin[axis] + static_cast<double>(b) * binW[axis] +
                          static_cast<double>(s) * length[axis] - epsPad[axis];
        const double p1 = p0 + binW[axis] + 2.0 * epsPad[axis];
        const double dn =
            sitePos < p0 ? p0 - sitePos : (sitePos > p1 ? sitePos - p1 : 0.0);
        near2Out[idx] = dn * dn;
        const double d0 = sitePos - p1;
        const double d1 = sitePos - p0;
        dLoOut[idx] = d0;
        dHiOut[idx] = d1;
        far2Out[idx] = std::max(d0 * d0, d1 * d1);
        hullOut[idx] = maxOne1d(vLo, vHi, d0, d1);
      }
    };
    const auto refreshHullTerms = [&]() {
      if (!useAxisTable) {
        return;
      }
      for (int k = 0; k < lenDx; ++k) {
        axHull[k] = maxOne1d(hull.lower[0], hull.upper[0], axDLo[k], axDHi[k]);
      }
      for (int k = 0; k < lenDy; ++k) {
        ayHull[k] = maxOne1d(hull.lower[1], hull.upper[1], ayDLo[k], ayDHi[k]);
      }
      for (int k = 0; k < lenDz; ++k) {
        azHull[k] = maxOne1d(hull.lower[2], hull.upper[2], azDLo[k], azDHi[k]);
      }
    };
    const auto refreshBoxReach = [&]() {
      // Every cutting plane d satisfies |d - v| <= R for some vertex v in hull.
      const double rSafe = std::sqrt(0.25 * limit) * (1.0 + 1e-6);
      const double qMin0 = siteX - hull.upper[0] - rSafe - epsPad[0];
      const double qMax0 = siteX - hull.lower[0] + rSafe + epsPad[0];
      minDx = static_cast<int>(std::floor((qMin0 - origin[0]) * invBinW[0])) - hx - 1;
      maxDx = static_cast<int>(std::ceil((qMax0 - origin[0]) * invBinW[0])) - hx + 1;
      const double qMin1 = siteY - hull.upper[1] - rSafe - epsPad[1];
      const double qMax1 = siteY - hull.lower[1] + rSafe + epsPad[1];
      minDy = static_cast<int>(std::floor((qMin1 - origin[1]) * invBinW[1])) - hy - 1;
      maxDy = static_cast<int>(std::ceil((qMax1 - origin[1]) * invBinW[1])) - hy + 1;
      const double qMin2 = siteZ - hull.upper[2] - rSafe - epsPad[2];
      const double qMax2 = siteZ - hull.lower[2] + rSafe + epsPad[2];
      minDz = static_cast<int>(std::floor((qMin2 - origin[2]) * invBinW[2])) - hz - 1;
      maxDz = static_cast<int>(std::ceil((qMax2 - origin[2]) * invBinW[2])) - hz + 1;
    };
    refreshBoxReach();
    if (maxDx - minDx < kAxisMax && maxDy - minDy < kAxisMax &&
        maxDz - minDz < kAxisMax) {
      baseDx = minDx;
      baseDy = minDy;
      baseDz = minDz;
      lenDx = maxDx - minDx + 1;
      lenDy = maxDy - minDy + 1;
      lenDz = maxDz - minDz + 1;
      fillAxisGeom(0, hx, siteX, minDx, maxDx, axBin, axSh, axDLo, axDHi,
                   axNear2, axFar2, axHull);
      fillAxisGeom(1, hy, siteY, minDy, maxDy, ayBin, aySh, ayDLo, ayDHi,
                   ayNear2, ayFar2, ayHull);
      fillAxisGeom(2, hz, siteZ, minDz, maxDz, azBin, azSh, azDLo, azDHi,
                   azNear2, azFar2, azHull);
      useAxisTable = true;
    }
    for (const RingStep &step : ring) {
      if (step.blockMin2 > limit) {
        return true;
      }
      if (step.dx < minDx || step.dx > maxDx ||
          step.dy < minDy || step.dy > maxDy ||
          step.dz < minDz || step.dz > maxDz) {
        continue;
      }
      int bx = 0;
      int by = 0;
      int bz = 0;
      int sx = 0;
      int sy = 0;
      int sz = 0;
      double near2 = 0.0;
      int first = 0;
      int last = 0;
      if (useAxisTable) {
        const int ix = step.dx - baseDx;
        const int iy = step.dy - baseDy;
        const int iz = step.dz - baseDz;
        near2 = axNear2[ix] + ayNear2[iy] + azNear2[iz];
        if (near2 > limit) {
          continue;
        }
        const double far2 = axFar2[ix] + ayFar2[iy] + azFar2[iz];
        if (far2 <= seed2) {
          continue;
        }
        if (axHull[ix] + ayHull[iy] + azHull[iz] <
            -1e-9 * (far2 + 0.25 * limit)) {
          continue;
        }
        bx = axBin[ix];
        by = ayBin[iy];
        bz = azBin[iz];
        const int cell = (bz * nbin[1] + by) * nbin[0] + bx;
        first = offsets[static_cast<std::size_t>(cell)];
        last = offsets[static_cast<std::size_t>(cell) + 1];
        if (first == last) {
          continue;
        }
        sx = axSh[ix];
        sy = aySh[iy];
        sz = azSh[iz];
      } else {
        wrapIndex(hx + step.dx, nbin[0], bx, sx);
        wrapIndex(hy + step.dy, nbin[1], by, sy);
        wrapIndex(hz + step.dz, nbin[2], bz, sz);
        const int cell = (bz * nbin[1] + by) * nbin[0] + bx;
        first = offsets[static_cast<std::size_t>(cell)];
        last = offsets[static_cast<std::size_t>(cell) + 1];
        if (first == last) {
          continue;
        }
        const double x0 = origin[0] + static_cast<double>(bx) * binW[0] +
                          static_cast<double>(sx) * length[0] - epsPad[0];
        const double x1 = x0 + binW[0] + 2.0 * epsPad[0];
        const double dxNear =
            siteX < x0 ? x0 - siteX : (siteX > x1 ? siteX - x1 : 0.0);
        const double dx2 = dxNear * dxNear;
        if (dx2 > limit) {
          continue;
        }
        const double y0 = origin[1] + static_cast<double>(by) * binW[1] +
                          static_cast<double>(sy) * length[1] - epsPad[1];
        const double y1 = y0 + binW[1] + 2.0 * epsPad[1];
        const double dyNear =
            siteY < y0 ? y0 - siteY : (siteY > y1 ? siteY - y1 : 0.0);
        const double dxy2 = dx2 + dyNear * dyNear;
        if (dxy2 > limit) {
          continue;
        }
        const double z0 = origin[2] + static_cast<double>(bz) * binW[2] +
                          static_cast<double>(sz) * length[2] - epsPad[2];
        const double z1 = z0 + binW[2] + 2.0 * epsPad[2];
        const double dzNear =
            siteZ < z0 ? z0 - siteZ : (siteZ > z1 ? siteZ - z1 : 0.0);
        near2 = dxy2 + dzNear * dzNear;
        if (near2 > limit) {
          continue;
        }
        if (step.blockMin2 <= seed2) {
          const double dxFar = std::abs(siteX - x0) > std::abs(siteX - x1)
                                   ? siteX - x0
                                   : siteX - x1;
          const double dyFar = std::abs(siteY - y0) > std::abs(siteY - y1)
                                   ? siteY - y0
                                   : siteY - y1;
          const double dzFar = std::abs(siteZ - z0) > std::abs(siteZ - z1)
                                   ? siteZ - z0
                                   : siteZ - z1;
          if (dxFar * dxFar + dyFar * dyFar + dzFar * dzFar <= seed2) {
            continue;
          }
        }
        if (hull.binMisses(siteX - x1, siteX - x0, siteY - y1, siteY - y0,
                           siteZ - z1, siteZ - z0, 0.25 * limit)) {
          continue;
        }
      }
      emit(BinRef{near2, first, last, bx, by, bz, sx, sy, sz}, siteX, siteY,
           siteZ, imgX, imgY, imgZ, seed2, limit,
           [&](int nb, double vx, double vy, double vz, double d2, int rsx,
               int rsy, int rsz) {
             accept(nb, vx, vy, vz, d2, rsx, rsy, rsz, hull, true);
           });
      if (afterBin()) {
        const double newLimit = getLimit();
        const SearchBounds newHull = getBounds();
        if (newLimit < limit || newHull.lower != hull.lower ||
            newHull.upper != hull.upper) {
          limit = newLimit;
          hull = newHull;
          const int prevMinDx = minDx;
          const int prevMaxDx = maxDx;
          const int prevMinDy = minDy;
          const int prevMaxDy = maxDy;
          const int prevMinDz = minDz;
          const int prevMaxDz = maxDz;
          refreshBoxReach();
          minDx = std::max(minDx, prevMinDx);
          maxDx = std::min(maxDx, prevMaxDx);
          minDy = std::max(minDy, prevMinDy);
          maxDy = std::min(maxDy, prevMaxDy);
          minDz = std::max(minDz, prevMinDz);
          maxDz = std::min(maxDz, prevMaxDz);
          refreshHullTerms();
        }
      }
    }
    return false;
  }
};

// Faces of every site a worker certifies, in the order that worker
// finished them.
// One block per worker replaces a heap block per site.
struct MeshPool {
  std::vector<double> faceAreas;
  std::vector<int> neighbours;
  std::vector<int> shifts;
  std::vector<int> counts;
  std::vector<double> xyz;

  void reset() {
    faceAreas.clear();
    neighbours.clear();
    shifts.clear();
    counts.clear();
    xyz.clear();
  }
};

// One site's certified faces, as a span of its worker's pool.
struct SiteMesh {
  double volume = 0.0;
  double surface = 0.0;
  int pool = 0;
  int faceBegin = 0;
  int faceCount = 0;
  int vertBegin = 0;
  int vertCount = 0;

  void reset() {
    volume = 0.0;
    surface = 0.0;
    pool = 0;
    faceBegin = 0;
    faceCount = 0;
    vertBegin = 0;
    vertCount = 0;
  }
};

// One subtraction is the orthorhombic image. Both points lie in the box.
void wrapBox(double &d, double half, double length) {
  if (d >= half) {
    d -= length;
  } else if (d < -half) {
    d += length;
  }
}

void keepBoxPlane(double dx, double dy, double dz, int neighbour, bool resume,
                  double searchedSq, bool asMesh, std::vector<Vec3> &disp,
                  std::vector<int> &who) {
  if (resume && dx * dx + dy * dy + dz * dz <= searchedSq) {
    return;
  }
  if (dx == 0.0 && dy == 0.0 && dz == 0.0) {
    if (asMesh) {
      throw std::invalid_argument("Voronoi sites coincide under periodic boundaries");
    }
    return;
  }
  disp.push_back({dx, dy, dz});
  who.push_back(neighbour);
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
// Eight images at a time. Each axis stays one subtraction, as in wrapBox.
[[gnu::target("avx512f,avx512dq")]] int wrapBox8(const double *xyz, const int *cols,
                                                 int count, double xi, double yi, double zi,
                                                 double lx, double ly, double lz, double *dx,
                                                 double *dy, double *dz) {
  const __m512d vxi = _mm512_set1_pd(xi);
  const __m512d vyi = _mm512_set1_pd(yi);
  const __m512d vzi = _mm512_set1_pd(zi);
  const __m512d vlx = _mm512_set1_pd(lx);
  const __m512d vly = _mm512_set1_pd(ly);
  const __m512d vlz = _mm512_set1_pd(lz);
  const __m512d hx = _mm512_set1_pd(0.5 * lx);
  const __m512d hy = _mm512_set1_pd(0.5 * ly);
  const __m512d hz = _mm512_set1_pd(0.5 * lz);
  const __m512d nhx = _mm512_sub_pd(_mm512_setzero_pd(), hx);
  const __m512d nhy = _mm512_sub_pd(_mm512_setzero_pd(), hy);
  const __m512d nhz = _mm512_sub_pd(_mm512_setzero_pd(), hz);
  const __m512i three = _mm512_set1_epi64(3);
  const __m512i one = _mm512_set1_epi64(1);
  const __m512i two = _mm512_set1_epi64(2);
  int done = 0;
  for (; done + 8 <= count; done += 8) {
    const __m256i id32 =
        _mm256_loadu_si256(reinterpret_cast<const __m256i *>(cols + done));
    const __m512i id = _mm512_cvtepi32_epi64(id32);
    const __m512i base = _mm512_mullo_epi64(id, three);
    const __m512d x = _mm512_i64gather_pd(base, xyz, 8);
    const __m512d y = _mm512_i64gather_pd(_mm512_add_epi64(base, one), xyz, 8);
    const __m512d z = _mm512_i64gather_pd(_mm512_add_epi64(base, two), xyz, 8);
    __m512d vx = _mm512_sub_pd(vxi, x);
    __m512d vy = _mm512_sub_pd(vyi, y);
    __m512d vz = _mm512_sub_pd(vzi, z);
    const __mmask8 xHi = _mm512_cmp_pd_mask(vx, hx, _CMP_GE_OQ);
    const __mmask8 xLo = _mm512_cmp_pd_mask(vx, nhx, _CMP_LT_OQ);
    const __mmask8 yHi = _mm512_cmp_pd_mask(vy, hy, _CMP_GE_OQ);
    const __mmask8 yLo = _mm512_cmp_pd_mask(vy, nhy, _CMP_LT_OQ);
    const __mmask8 zHi = _mm512_cmp_pd_mask(vz, hz, _CMP_GE_OQ);
    const __mmask8 zLo = _mm512_cmp_pd_mask(vz, nhz, _CMP_LT_OQ);
    vx = _mm512_mask_sub_pd(vx, xHi, vx, vlx);
    vx = _mm512_mask_add_pd(vx, xLo, vx, vlx);
    vy = _mm512_mask_sub_pd(vy, yHi, vy, vly);
    vy = _mm512_mask_add_pd(vy, yLo, vy, vly);
    vz = _mm512_mask_sub_pd(vz, zHi, vz, vlz);
    vz = _mm512_mask_add_pd(vz, zLo, vz, vlz);
    _mm512_store_pd(dx + done, vx);
    _mm512_store_pd(dy + done, vy);
    _mm512_store_pd(dz + done, vz);
  }
  return done;
}
#endif

// One orthorhombic image of each neighbour whose coordinates lie in the box.
// The row is compiled on its own so the site loop does not spill it.
[[gnu::noinline]] void appendBoxRow(const double *xyz, const int *cols, int begin,
                                    int end, double xi, double yi, double zi, double lx,
                                    double ly, double lz, bool resume, double searchedSq,
                                    bool asMesh, std::vector<Vec3> &disp, std::vector<int> &who) {
  const double hx = 0.5 * lx;
  const double hy = 0.5 * ly;
  const double hz = 0.5 * lz;
  const int count = end - begin;
  int done = 0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
  const seams::cpu::Features &cpu = seams::cpu::features();
  if (count >= 8 && cpu.avx512f && cpu.avx512dq && seams::cpu::simdKernelsAllowed()) {
    // A neighbour row fits in this buffer. A longer row is wrapped in pieces.
    constexpr int kChunk = 64;
    alignas(64) double dxs[kChunk];
    alignas(64) double dys[kChunk];
    alignas(64) double dzs[kChunk];
    while (done + 8 <= count) {
      const int chunk = std::min(kChunk, count - done);
      const int wrapped =
          wrapBox8(xyz, cols + begin + done, chunk - (chunk % 8), xi, yi, zi, lx, ly, lz, dxs,
                   dys, dzs);
      for (int lane = 0; lane < wrapped; ++lane) {
        keepBoxPlane(dxs[lane], dys[lane], dzs[lane], cols[begin + done + lane], resume,
                     searchedSq, asMesh, disp, who);
      }
      done += wrapped;
    }
  }
#endif
  for (int p = begin + done; p < end; ++p) {
    const int neighbour = cols[p];
    const double *other = xyz + 3 * static_cast<std::size_t>(neighbour);
    double dx = xi - other[0];
    double dy = yi - other[1];
    double dz = zi - other[2];
    wrapBox(dx, hx, lx);
    wrapBox(dy, hy, ly);
    wrapBox(dz, hz, lz);
    keepBoxPlane(dx, dy, dz, neighbour, resume, searchedSq, asMesh, disp, who);
  }
}

//! Keeps one retry row when it lies inside the search shell.
template <typename Append>
struct ConsiderRow {
  double lowerSq;
  double rowSearchSq;
  const RetryHint &hint;
  const Append &append;

  void operator()(const linkcell::Row &row) const {
    const double squared = row.dist2;
    if (!(squared > lowerSq && squared <= rowSearchSq)) {
      return;
    }
    // Row::vector points from this site to the neighbour image.
    // Negating it gives the bisector direction.
    const int neighbour = static_cast<int>(row.j);
    const Vec3 delta{-row.vector[0], -row.vector[1], -row.vector[2]};
    if (hint.active.empty() || !hint.bounds.misses(delta, squared)) {
      append(neighbour, delta, row.shift);
    }
  }
};

std::vector<chill::VoronoiWeights> voronoiFacets(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, std::vector<chill::VoronoiCell> *geometry,
    chill::VoronoiPacked *packed = nullptr) {
  std::vector<chill::VoronoiWeights> result(static_cast<std::size_t>(yCloud.nop));
  // Capacity survives the call. clear() keeps each worker's buffers.
  thread_local std::vector<SiteMesh> siteMeshes;
  thread_local std::vector<MeshPool> meshPools;
  if (packed != nullptr) {
    if (siteMeshes.size() != result.size()) {
      siteMeshes.assign(result.size(), SiteMesh{});
    } else {
      for (auto &mesh : siteMeshes) {
        mesh.reset();
      }
    }
#ifdef SEAMS_HAS_OPENMP
    const int workers = std::max(1, omp_get_max_threads());
#else
    const int workers = 1;
#endif
    if (meshPools.size() != static_cast<std::size_t>(workers)) {
      meshPools.assign(static_cast<std::size_t>(workers), MeshPool{});
    }
    const std::size_t guess =
        result.size() * 16 / static_cast<std::size_t>(workers) + 16;
    for (auto &pool : meshPools) {
      pool.reset();
      pool.faceAreas.reserve(guess);
      pool.neighbours.reserve(guess);
      pool.shifts.reserve(guess * 3);
      pool.counts.reserve(guess);
      pool.xyz.reserve(guess * 12);
    }
  }
  SiteMesh *meshes = packed == nullptr ? nullptr : siteMeshes.data();
  // Bind the pools here so each worker uses this call's blocks.
  std::vector<MeshPool> &pools = meshPools;
  const bool asMesh = geometry != nullptr || meshes != nullptr;
  const auto frameBox = gen::makeFracBox(yCloud);
  if (result.empty() || !frameBox.ok ||
      !std::isfinite(candidateCutoff) || candidateCutoff <= 0.0) {
    return result;
  }
  const auto box = nneigh::lammpsBoxToLinkcell(yCloud);
  // The coordinate buffer outlives the frame. clear() keeps its capacity.
  // The slot is moved to the stack so the site loop does not reload it.
  thread_local std::vector<double> xyzStore;
  TlsSlot<std::vector<double>> xyzSlot(xyzStore);
  auto &xyz = xyzSlot.get();
  xyz.clear();
  if (xyz.capacity() < 3 * result.size()) {
    xyz.reserve(3 * result.size());
  }
  for (const auto &site : yCloud.pts) {
    xyz.insert(xyz.end(), {site.x, site.y, site.z});
  }
  double maxCoordinate = std::max({std::abs(frameBox.ox), std::abs(frameBox.oy), std::abs(frameBox.oz)});
  double cloudMin[3] = {xyz[0], xyz[1], xyz[2]};
  double cloudMax[3] = {xyz[0], xyz[1], xyz[2]};
  for (std::size_t i = 0; i < xyz.size(); ++i) {
    maxCoordinate = std::max(maxCoordinate, std::abs(xyz[i]));
    const int axis = static_cast<int>(i % 3);
    cloudMin[axis] = std::min(cloudMin[axis], xyz[i]);
    cloudMax[axis] = std::max(cloudMax[axis], xyz[i]);
  }
  // On an orthorhombic box, an axis whose particles occupy a thin slice of
  // the periodic box is closed by periodic images along that axis.
  const bool orthoBox = frameBox.xy == 0.0 && frameBox.xz == 0.0 && frameBox.yz == 0.0;
  // One subtraction wraps a pair only when both points lie in the box.
  const bool inBox =
      cloudMin[0] >= frameBox.ox && cloudMax[0] <= frameBox.ox + frameBox.lx &&
      cloudMin[1] >= frameBox.oy && cloudMax[1] <= frameBox.oy + frameBox.ly &&
      cloudMin[2] >= frameBox.oz && cloudMax[2] <= frameBox.oz + frameBox.lz;
  const double edge[3] = {frameBox.lx, frameBox.ly, frameBox.lz};
  double span[3];
  int vacuumMask = 0;
  for (int axis = 0; axis < 3; ++axis) {
    span[axis] = cloudMax[axis] - cloudMin[axis];
    if (orthoBox && edge[axis] > 0.0 && span[axis] + 2.0 < 0.5 * edge[axis]) {
      vacuumMask |= 1 << axis;
    }
  }
  const double longestEdge = std::max(edge[0], std::max(edge[1], edge[2]));
  const double shortestEdge = std::min(edge[0], std::min(edge[1], edge[2]));
  // A long box with a thin occupied axis is the case the cubic seed over-searches.
  // A cube that merely shares a coordinate keeps the ordinary ball.
  const bool longVacuum =
      vacuumMask != 0 && shortestEdge > 0.0 && longestEdge > 2.0 * shortestEdge;
  const bool wrapSafe = gen::plainWrapCertifies(frameBox, maxCoordinate) &&
                        maxCoordinate < frameBox.halfMin * kMaxImageIndex;
  thread_local linkcell::PairCsr nearestStore;
  TlsSlot<linkcell::PairCsr> nearestSlot(nearestStore);
  auto &nearest = nearestSlot.get();
  // The row grid is rebuilt only when the count or the radius changes. A
  // later frame of the same size calls update() on the stored mesh.
  thread_local std::unique_ptr<linkcell::RowGrid> retryGridStore;
  auto &retryGrid = retryGridStore;
  double retryGridRadius = 0.0;
  thread_local std::vector<std::size_t> offsetStore;
  thread_local std::vector<std::size_t> orderStore;
  TlsSlot<std::vector<std::size_t>> offsetSlot(offsetStore);
  TlsSlot<std::vector<std::size_t>> orderSlot(orderStore);
  auto &offsets = offsetSlot.get();
  auto &order = orderSlot.get();
  if (offsets.size() != result.size() + 1) {
    offsets.resize(result.size() + 1);
  }

  // A point wrapped into the centred fundamental cell lies within half
  // the sum of the basis lengths of the site's nearest periodic image.
  // A bisector farther than twice that bound cannot cut the cell.
  const double maxCutoff = std::nextafter(
      frameBox.lx + std::hypot(frameBox.xy, frameBox.ly) +
          std::hypot(frameBox.xz, frameBox.yz, frameBox.lz),
      std::numeric_limits<double>::infinity());
  const double imagePadding = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                              (maxCoordinate + maxCutoff);
  struct NeighSnap {
    std::vector<Vec3> disp;
    std::vector<int> who;
    std::vector<std::array<int, 3>> shifts;
  };
  thread_local std::vector<std::unique_ptr<IndexedCellClipper>> heldStore;
  thread_local std::vector<NeighSnap> snapStore;
  thread_local std::vector<RetryHint> hintStore;
  TlsSlot<std::vector<std::unique_ptr<IndexedCellClipper>>> heldSlot(heldStore);
  TlsSlot<std::vector<NeighSnap>> snapSlot(snapStore);
  TlsSlot<std::vector<RetryHint>> hintSlot(hintStore);
  auto &held = heldSlot.get();
  auto &snaps = snapSlot.get();
  auto &hints = hintSlot.get();
  if (held.size() != result.size()) {
    held.clear();
    snaps.clear();
    hints.clear();
    held.resize(result.size());
    snaps.resize(result.size());
    hints.resize(result.size());
  } else {
    for (auto &snap : snaps) {
      snap.disp.clear();
      snap.who.clear();
      snap.shifts.clear();
    }
    for (auto &hint : hints) {
      hint.active.clear();
      hint.nextCutoff = 0.0;
      hint.priorCutoffSq = 0.0;
      hint.searchedSq = 0.0;
      hint.widen = false;
      hint.bounds = {};
    }
  }
  // A certified cell does not depend on which ball first held its cutting
  // planes. A caller radius within one growth step of a neighbour shell is
  // still the first pass. A much wider radius waits until a cell is open.
  // The bin edge is the mean spacing. Each box length is divided by it, so
  // a long axis receives more bins than a short one.
  const double naturalSeed = 2.3 * std::cbrt(std::abs(frameBox.lx * frameBox.ly * frameBox.lz) /
                                             static_cast<double>(result.size()));
  const double binEdge = naturalSeed / 2.3;
  const bool orthoRows = orthoBox && wrapSafe && inBox;
  // The first-pass orthorhombic ring moves the filled-box cell hashes.
  // This pass keeps the neighbour list.
  const bool directOrtho = false;
  thread_local OrthoGrid orthoGridStore;
  TlsSlot<OrthoGrid> orthoGridSlot(orthoGridStore);
  auto &orthoGrid = orthoGridSlot.get();
  if (orthoRows) {
    const double ringRadius =
        directOrtho
            ? std::min(maxCutoff,
                       std::max(5.0 * binEdge,
                                std::min(1.25 * shortestEdge, 12.0 * binEdge)))
            : 0.0;
    const double gridEdge = std::max(binEdge, 8.0);
    if (vacuumMask != 0) {
      orthoGrid.build(xyz.data(), static_cast<int>(result.size()), frameBox.ox,
                      frameBox.oy, frameBox.oz, frameBox.lx, frameBox.ly,
                      frameBox.lz, gridEdge, ringRadius);
    }
  }
  double cutoff = naturalSeed;
  if (candidateCutoff > cutoff && candidateCutoff <= cutoff * kRadiusGrowthFactor) {
    cutoff = candidateCutoff;
  }
  if (directOrtho && orthoGrid.ringMax2 > 0.0) {
    cutoff = std::max(cutoff, std::sqrt(orthoGrid.ringMax2));
  }
  cutoff = std::min(cutoff, maxCutoff);
  bool retry = false;
  for (;;) {
    const double searchRadius = std::nextafter(cutoff, std::numeric_limits<double>::infinity());
    if (!std::isfinite(searchRadius * searchRadius)) {
      break;
    }
    // Inside this ball two images of one site cannot both qualify.
    const double rowRadius = searchRadius + imagePadding;
    const bool useDirectRing = directOrtho && !retry;
    const bool canQueryRows = wrapSafe && retry && searchRadius < frameBox.halfMin * kMaxImageIndex;
    const bool useOrthoRows = orthoRows && (retry || directOrtho);
    if (!useOrthoRows && canQueryRows && retryGridRadius < rowRadius) {
      linkcell::RowQuery query;
      // Each box length is divided by one edge, so a long axis gets more
      // bins. The edge is the larger of the mean spacing and half this
      // pass: a density edge on a wide search walks cells the cutoff
      // does not need.
      query.cell_hint = std::max(binEdge, 0.5 * cutoff);
      query.closed = true;
      // The pass queries out to its own radius.
      // A covering-radius grid builds a stencil the pass does not walk.
      // A thin box can exceed the image limit at that covering radius.
      query.cutoff = rowRadius;
      try {
        if (retryGrid && retryGrid->size() == result.size()) {
          retryGrid->update(xyz.data(), result.size(), box, query);
        } else {
          retryGrid = std::make_unique<linkcell::RowGrid>(xyz.data(), result.size(), box, query);
        }
        retryGridRadius = rowRadius;
      } catch (const linkcell::Error &error) {
        if (error.status() != LC_STATUS_TOO_MANY_IMAGES &&
            error.status() != LC_STATUS_OUT_OF_MEMORY &&
            error.status() != LC_STATUS_TOO_MANY_CELLS &&
            error.status() != LC_STATUS_OVERFLOW) {
          throw;
        }
      }
    }
    const bool queryRows = useOrthoRows || (canQueryRows && retryGridRadius >= rowRadius);
    const bool singleImage = !queryRows && wrapSafe &&
                             searchRadius < frameBox.halfMin * kOneImageSafetyFraction;
    std::vector<linkcell::ShiftedPair> pairs;
    // A long vacuum box is binned at the mean spacing. A filled box keeps
    // LinkCell's cutoff edge, which already divides each length.
    const double pairHint = longVacuum ? binEdge : 0.0;
    if (singleImage) {
      linkcell::pairs_within_csr(xyz.data(), result.size(), box, searchRadius, nearest, false,
                                 {true, true, true}, nullptr, pairHint);
    } else if (!queryRows) {
      pairs = linkcell::pairs_within(xyz.data(), result.size(), box, searchRadius, nullptr, pairHint);
      std::fill(offsets.begin(), offsets.end(), 0);
      for (const auto &pair : pairs) {
        ++offsets[static_cast<std::size_t>(pair.i) + 1];
      }
      std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
      auto cursor = offsets;
      order.resize(pairs.size());
      for (std::size_t p = 0; p < pairs.size(); ++p) {
        order[cursor[static_cast<std::size_t>(pairs[p].i)]++] = p;
      }
    }
    int pending = 0;
    seams::RegionErrors errors;
    // One thread does not fork a team. The serial loop keeps that call.
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (yCloud.nop >= kMinParallelSites && omp_get_max_threads() > 1) reduction(+ : pending)
#endif
    {
      // Capacity stays with the worker. The live vectors are ordinary locals
      // for the site loop, and a short reserve keeps that loop from growing.
      struct Scratch {
        std::vector<Vec3> disp;
        std::vector<std::size_t> retained;
        std::vector<int> who;
        std::vector<std::array<int, 3>> shifts;
        std::vector<std::vector<Vec3>> vertices;
        std::vector<double> areas;
        std::vector<MeasuredFace> measuredFaces;
        std::vector<Vec3> measuredVerts;
        std::vector<Vec3> farDisp;
        std::vector<int> farWho;
        std::vector<std::array<int, 3>> farShift;
        std::vector<OrthoGrid::BinRef> bins;
        std::vector<std::uint32_t> vacStamp;
        std::vector<int> vacHead;
        std::vector<int> vacNext;
        std::uint32_t vacGen = 0;
        IndexedCellClipper localClip;
      };
      thread_local Scratch scratchStore;
      TlsSlot<Scratch> scratchSlot(scratchStore);
      auto &disp = scratchSlot.get().disp;
      auto &retained = scratchSlot.get().retained;
      auto &who = scratchSlot.get().who;
      auto &shifts = scratchSlot.get().shifts;
      auto &vertices = scratchSlot.get().vertices;
      auto &areas = scratchSlot.get().areas;
      auto &measuredFaces = scratchSlot.get().measuredFaces;
      auto &measuredVerts = scratchSlot.get().measuredVerts;
      auto &localClip = scratchSlot.get().localClip;
      if (disp.capacity() < 64) {
        disp.reserve(64);
        who.reserve(64);
        shifts.reserve(64);
        areas.reserve(64);
      }
      if (measuredFaces.capacity() < 32) {
        measuredFaces.reserve(32);
        measuredVerts.reserve(160);
      }
      if (retained.capacity() < 64) {
        retained.reserve(64);
      }
      const double invLx = 1.0 / frameBox.lx;
      const double invLy = 1.0 / frameBox.ly;
      const double invLz = 1.0 / frameBox.lz;
      const double halfLx = 0.5 * frameBox.lx;
      const double halfLy = 0.5 * frameBox.ly;
      const double halfLz = 0.5 * frameBox.lz;
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(guided)
#endif
      for (int i = 0; i < yCloud.nop; ++i) {
        errors.run([&] {
          const auto site = static_cast<std::size_t>(i);
          auto &cell = result[site];
          if (cell.certified) {
            return;
          }
          auto &hint = hints[site];
          auto &snap = snaps[site];
          const bool owned = static_cast<bool>(held[site]);
          auto &clipper = owned ? *held[site] : localClip;
          const double rowCutoff =
              useDirectRing
                  ? std::sqrt(orthoGrid.ringMax2)
                  : (queryRows && cutoff < maxCutoff && hint.nextCutoff > 0.0
                         ? hint.nextCutoff
                         : cutoff);
          const double rowCutoffSq =
              useDirectRing ? orthoGrid.ringMax2 : rowCutoff * rowCutoff;
          const double rowSearch =
              useDirectRing
                  ? rowCutoff
                  : std::nextafter(rowCutoff,
                                   std::numeric_limits<double>::infinity());
          const double rowSearchSq =
              useDirectRing ? orthoGrid.ringMax2 : rowSearch * rowSearch;
          const bool cont = owned && clipper.canContinue() && hint.searchedSq > 0.0 &&
                            !snap.disp.empty();
          std::size_t firstNew = cont ? snap.disp.size() : 0;
          // A filled orthorhombic shell is clipped bin by bin.
          // Once the next bin is outside the vertex sphere, later planes miss.
          bool stageShell = false;
          bool closedByShell = false;
          double shellLowerSq = 0.0;
          if (cont) {
            disp.swap(snap.disp);
            who.swap(snap.who);
            shifts.swap(snap.shifts);
            // The swap leaves the previous site's buffer in the snap. Drop it
            // so a cell that is not kept cannot resume on that buffer.
            snap.disp.clear();
            snap.who.clear();
            snap.shifts.clear();
            if (disp.capacity() < 64) {
              disp.reserve(64);
              who.reserve(64);
              shifts.reserve(64);
            }
          } else {
            disp.clear();
            who.clear();
            shifts.clear();
            if (directOrtho) {
              disp.push_back({-frameBox.lx, 0.0, 0.0});
              who.push_back(i);
              shifts.push_back({1, 0, 0});
              disp.push_back({frameBox.lx, 0.0, 0.0});
              who.push_back(i);
              shifts.push_back({-1, 0, 0});
              disp.push_back({0.0, -frameBox.ly, 0.0});
              who.push_back(i);
              shifts.push_back({0, 1, 0});
              disp.push_back({0.0, frameBox.ly, 0.0});
              who.push_back(i);
              shifts.push_back({0, -1, 0});
              disp.push_back({0.0, 0.0, -frameBox.lz});
              who.push_back(i);
              shifts.push_back({0, 0, 1});
              disp.push_back({0.0, 0.0, frameBox.lz});
              who.push_back(i);
              shifts.push_back({0, 0, -1});
              firstNew = 6;
            }
          }
          const auto append = [&](int neighbour, const Vec3 &delta, const std::array<int, 3> &shift) {
            if (delta == Vec3{}) {
              if (asMesh) {
                throw std::invalid_argument("Voronoi sites coincide under periodic boundaries");
              }
              return;
            }
            disp.push_back(delta);
            who.push_back(neighbour);
            if (!singleImage) {
              shifts.push_back(shift);
            }
          };
          const auto shiftedDelta = [&](int neighbour, const std::array<int, 3> &shift) {
            Vec3 dr{};
            const auto other = static_cast<std::size_t>(neighbour);
            for (std::size_t axis = 0; axis < dr.size(); ++axis) {
              dr[axis] = xyz[3 * site + axis] - xyz[3 * other + axis] -
                         shift[0] * box.a[axis] - shift[1] * box.b[axis] -
                         shift[2] * box.c[axis];
            }
            return dr;
          };
          const auto latticeShift = [&](std::size_t t) -> std::array<int, 3> {
            if (!singleImage) {
              return shifts[t];
            }
            const auto j = 3 * static_cast<std::size_t>(who[t]);
            const auto i0 = 3 * site;
            const auto &d = disp[t];
            if (!frameBox.triclinic) {
              const int sx = static_cast<int>(std::round((xyz[i0] - xyz[j] - d[0]) * invLx));
              const int sy = static_cast<int>(std::round((xyz[i0 + 1] - xyz[j + 1] - d[1]) * invLy));
              const int sz = static_cast<int>(std::round((xyz[i0 + 2] - xyz[j + 2] - d[2]) * invLz));
              return {sx, sy, sz};
            }
            const double z = std::round((xyz[i0 + 2] - xyz[j + 2] - d[2]) * invLz);
            const double y = std::round((xyz[i0 + 1] - xyz[j + 1] - d[1] - z * frameBox.yz) *
                                        invLy);
            const double x = std::round((xyz[i0] - xyz[j] - d[0] - z * frameBox.xz -
                                        y * frameBox.xy) * invLx);
            return {static_cast<int>(x), static_cast<int>(y), static_cast<int>(z)};
          };
          double clipLowerBuf[3];
          double clipUpperBuf[3];
          const double *clipLower = nullptr;
          const double *clipUpper = nullptr;
          if (cont) {
            const SearchBounds &hull = clipper.bounds();
            for (int axis = 0; axis < 3; ++axis) {
              const double hullSpan = std::max(
                  1.0, std::abs(hull.upper[static_cast<std::size_t>(axis)]) +
                           std::abs(hull.lower[static_cast<std::size_t>(axis)]));
              const double pad = 0.05 + 1e-6 * hullSpan;
              clipLowerBuf[axis] = hull.lower[static_cast<std::size_t>(axis)] - pad;
              clipUpperBuf[axis] = hull.upper[static_cast<std::size_t>(axis)] + pad;
            }
            clipLower = clipLowerBuf;
            clipUpper = clipUpperBuf;
          }
          if (queryRows) {
            const double lowerSq =
                cont ? hint.searchedSq
                     : (directOrtho && hint.active.empty() ? -1.0
                                                           : hint.priorCutoffSq);
            if (!cont) {
              for (const auto &plane : hint.active) {
                if (directOrtho && plane.neighbour == i) {
                  continue;
                }
                const double d2 = dot(plane.displacement, plane.displacement);
                if (d2 <= lowerSq || d2 > rowSearchSq) {
                  append(plane.neighbour, plane.displacement, plane.shift);
                }
              }
            }
            const double inner = lowerSq > 0.0 ? std::sqrt(lowerSq) - imagePadding : 0.0;
            const double outer = rowSearch + imagePadding;
            const ConsiderRow<decltype(append)> consider{lowerSq, rowSearchSq,
                                                           hint, append};
            if (useOrthoRows) {
              if (useDirectRing) {
                stageShell = true;
              } else if (vacuumMask == 0 && retry) {
                const SearchBounds *keptHull =
                    hint.active.empty() ? nullptr : &hint.bounds;
                stageShell = true;
                shellLowerSq = lowerSq;
                auto &bins = scratchSlot.get().bins;
                bins.clear();
                orthoGrid.forEachBin(
                    static_cast<int>(site), xyz.data(), lowerSq, rowSearchSq,
                    [&](const OrthoGrid::BinRef &bin) { bins.push_back(bin); },
                    keptHull);
              } else {
                const SearchBounds *keptHull =
                    hint.active.empty() ? nullptr : &hint.bounds;
                orthoGrid.visit(
                    static_cast<int>(site), xyz.data(), lowerSq, rowSearchSq,
                    [&](int neighbour, double vx, double vy, double vz,
                        double squared, int sx, int sy, int sz) {
                      const Vec3 delta{vx, vy, vz};
                      if (hint.active.empty() ||
                          !hint.bounds.misses(delta, squared)) {
                        append(neighbour, delta, {sx, sy, sz});
                      }
                    },
                    keptHull);
              }
            } else if (outer + 1e-12 >= retryGridRadius) {
              // The linked-cell grid folds coordinates before measuring
              // distances. Round the interval outward before applying the
              // exact shifted-coordinate filter in the visitor.
              // The full row uses the stencil tabulated when the grid was
              // built. A narrower query rebuilds that stencil per site.
              retryGrid->for_point(site, false, clipLower, clipUpper, consider);
            } else if (inner > 0.0) {
              retryGrid->for_point_shell(site, inner * inner, outer, false, clipLower, clipUpper,
                                         consider);
            } else {
              retryGrid->for_point_within(site, outer, false, clipLower, clipUpper, consider);
            }
          } else if (singleImage) {
            const double xi = xyz[3 * site];
            const double yi = xyz[3 * site + 1];
            const double zi = xyz[3 * site + 2];
            const int rowBegin = nearest.offsets[site];
            const int rowEnd = nearest.offsets[site + 1];
            if (disp.capacity() < disp.size() + static_cast<std::size_t>(rowEnd - rowBegin)) {
              disp.reserve(disp.size() + static_cast<std::size_t>(rowEnd - rowBegin));
              who.reserve(disp.capacity());
            }
            if (!frameBox.triclinic && inBox) {
              appendBoxRow(xyz.data(), nearest.cols.data(), rowBegin, rowEnd, xi, yi, zi,
                           frameBox.lx, frameBox.ly, frameBox.lz, cont, hint.searchedSq, asMesh,
                           disp, who);
            } else {
              for (int p = rowBegin; p < rowEnd; ++p) {
                const int neighbour = nearest.cols[static_cast<std::size_t>(p)];
                const auto other = 3 * static_cast<std::size_t>(neighbour);
                const auto delta = gen::fracDelta(frameBox, xi, yi, zi, xyz[other],
                                                 xyz[other + 1], xyz[other + 2]);
                if (cont && dot(delta, delta) <= hint.searchedSq) {
                  continue;
                }
                append(neighbour, delta, {});
              }
            }
          } else {
            const auto first = order.begin() + static_cast<std::ptrdiff_t>(offsets[site]);
            const auto last = order.begin() + static_cast<std::ptrdiff_t>(offsets[site + 1]);
            std::sort(first, last, [&](std::size_t a, std::size_t b) {
              return std::tie(pairs[a].j, pairs[a].shift) < std::tie(pairs[b].j, pairs[b].shift);
            });
            for (std::size_t p = offsets[site]; p < offsets[site + 1]; ++p) {
              const auto &pair = pairs[order[p]];
              const auto delta = shiftedDelta(pair.j, pair.shift);
              if (cont && dot(delta, delta) <= hint.searchedSq) {
                continue;
              }
              append(pair.j, delta, pair.shift);
            }
          }
          const auto hasVacuumShift = [&](const std::array<int, 3> &shift) {
            for (int axis = 0; axis < 3; ++axis) {
              if ((vacuumMask & (1 << axis)) != 0 &&
                  shift[static_cast<std::size_t>(axis)] != 0) {
                return true;
              }
            }
            return false;
          };
          const double fetched = queryRows ? rowSearch : searchRadius;
          const double fetchedSq = fetched * fetched;
          const int lo0 = (vacuumMask & 1) != 0 ? -1 : 0;
          const int hi0 = (vacuumMask & 1) != 0 ? 1 : 0;
          const int lo1 = (vacuumMask & 2) != 0 ? -1 : 0;
          const int hi1 = (vacuumMask & 2) != 0 ? 1 : 0;
          const int lo2 = (vacuumMask & 4) != 0 ? -1 : 0;
          const int hi2 = (vacuumMask & 4) != 0 ? 1 : 0;
          bool vacuumReplay = false;
          double vacuumLimit = 0.0;
          double vacuumShift[3][3][3] = {};
          bool vacuumNear[3][3][3] = {};
          // Slots that can still meet the cell. Filled after the near clip.
          struct VacSlot {
            int s0;
            int s1;
            int s2;
            double shiftLen;
          };
          VacSlot vacSlot[26];
          int nVacSlot = 0;
          // local is a copy. append() can reallocate disp, and a
          // reference into that buffer would dangle.
          const auto addVacuumImages = [&](int neighbour, Vec3 local,
                                           const std::array<int, 3> &baseShift,
                                           const SearchBounds &hull, double limitSq) {
            if (vacuumMask == 0 || hasVacuumShift(baseShift) || nVacSlot == 0) {
              return;
            }
            const double primary = std::sqrt(dot(local, local));
            for (int slot = 0; slot < nVacSlot; ++slot) {
              const VacSlot imageSlot = vacSlot[slot];
              // The base image can pull this copy toward the site
              // by at most its own length.
              if (!vacuumReplay && imageSlot.shiftLen - primary > vacuumLimit) {
                continue;
              }
              // The stored plane is the base image.
              // Subtracting the vacuum vector yields its periodic copy.
              const Vec3 extra{local[0] - static_cast<double>(imageSlot.s0) * edge[0],
                               local[1] - static_cast<double>(imageSlot.s1) * edge[1],
                               local[2] - static_cast<double>(imageSlot.s2) * edge[2]};
              const double reach = dot(extra, extra);
              // The post-pass drops a plane past the closed cell.
              // Leaving that plane out of the buffer keeps the same cell.
              if (reach > fetchedSq && reach <= limitSq && !hull.misses(extra, reach)) {
                const std::array<int, 3> image{baseShift[0] + imageSlot.s0,
                                               baseShift[1] + imageSlot.s1,
                                               baseShift[2] + imageSlot.s2};
                append(neighbour, extra, image);
              }
            }
          };
          const auto resetCovering = [&]() {
            // A filled cell starts as a cube of this cutoff. A vacuum axis
            // starts beyond the periodic self-image plane, so a long empty
            // box is not a cube of the covering radius. A flat cell that
            // still shows a seeding face is rebuilt on a cube that can hold it.
            double hx = hint.widen ? maxCutoff : rowCutoff;
            double hy = hx;
            double hz = hx;
            if (vacuumMask != 0) {
              double boxed[3] = {hx, hy, hz};
              for (int axis = 0; axis < 3; ++axis) {
                if ((vacuumMask & (1 << axis)) != 0) {
                  boxed[axis] = 0.5 * (edge[axis] + span[axis]) + 1.0;
                }
              }
              hx = boxed[0];
              hy = boxed[1];
              hz = boxed[2];
            }
            clipper.reset(hx, hy, hz);
          };
          if (!cont) {
            if (directOrtho) {
              clipper.resetPeriodic(halfLx, halfLy, halfLz);
            } else {
              resetCovering();
            }
          }
          if (useDirectRing) {
            std::size_t applied = firstNew;
            const double seedRadius = 1.97 * binEdge;
            closedByShell = orthoGrid.walkRing(
                static_cast<int>(site), xyz.data(), seedRadius * seedRadius,
                [&]() { return 4.0 * clipper.radiusSquared(); },
                [&]() { return clipper.bounds(); },
                [&](int neighbour, double vx, double vy, double vz, double d2,
                    int sx, int sy, int sz, const SearchBounds &hullNow,
                    bool filterHull) {
                  if (neighbour == i) {
                    return;
                  }
                  const Vec3 delta{vx, vy, vz};
                  if (filterHull && hullNow.misses(delta, d2)) {
                    return;
                  }
                  append(neighbour, delta, {sx, sy, sz});
                },
                [&]() {
                  if (disp.size() > applied) {
                    clipper.clip(disp, applied);
                    applied = disp.size();
                    return true;
                  }
                  return false;
                });
          } else if (stageShell) {
            if (!cont && disp.size() > firstNew) {
              clipper.clip(disp, firstNew);
            }
            auto &bins = scratchSlot.get().bins;
            std::sort(bins.begin(), bins.end(),
                      [](const OrthoGrid::BinRef &a,
                         const OrthoGrid::BinRef &b) {
                        return a.near2 < b.near2;
                      });
            double siteX = 0.0;
            double siteY = 0.0;
            double siteZ = 0.0;
            int imgX = 0;
            int imgY = 0;
            int imgZ = 0;
            orthoGrid.wrappedSite(static_cast<int>(site), xyz.data(), siteX,
                                  siteY, siteZ, imgX, imgY, imgZ);
            std::size_t applied = disp.size();
            bool openBox = clipper.hasBoxFace();
            // A plane past the vertex ball cannot cut a live vertex.
            // That includes a vertex that still lies on the seeding cube.
            double limit = std::min(rowSearchSq, 4.0 * clipper.radiusSquared());
            for (const OrthoGrid::BinRef &bin : bins) {
              if (bin.near2 > limit) {
                // The closest point of this bin lies past the vertex ball.
                // Every later bin is farther.
                // The cell is closed when no seeding face remains.
                closedByShell = !openBox;
                break;
              }
              const double scanOuter = std::min(rowSearchSq, limit);
              const SearchBounds *keptHull =
                  hint.active.empty() ? nullptr : &hint.bounds;
              if (keptHull != nullptr &&
                  orthoGrid.binMissesKept(bin, siteX, siteY, siteZ, *keptHull)) {
                continue;
              }
              orthoGrid.emit(bin, siteX, siteY, siteZ, imgX, imgY, imgZ,
                             shellLowerSq, scanOuter,
                             [&](int neighbour, double vx, double vy, double vz,
                                 double squared, int sx, int sy, int sz) {
                               if (directOrtho && neighbour == i) {
                                 return;
                               }
                               const Vec3 delta{vx, vy, vz};
                               if (hint.active.empty() ||
                                   !hint.bounds.misses(delta, squared)) {
                                 append(neighbour, delta, {sx, sy, sz});
                               }
                             },
                             keptHull);
              // Clip each bin before the next bin is admitted.
              // The next bin then sees the shrunk cell.
              if (disp.size() > applied) {
                clipper.clip(disp, applied);
                applied = disp.size();
                openBox = clipper.hasBoxFace();
                limit = std::min(rowSearchSq, 4.0 * clipper.radiusSquared());
              }
            }
          }
          const auto certifiedNow = [&]() {
            if (clipper.hasBoxFace()) {
              return false;
            }
            if (clipper.radiusSquared() <= 0.25 * rowCutoffSq) {
              return true;
            }
            if (!longVacuum) {
              return false;
            }
            VacuumCert cert;
            cert.mask = vacuumMask;
            cert.radius = rowCutoff;
            cert.spanV2 = 0.0;
            for (int axis = 0; axis < 3; ++axis) {
              cert.edge[axis] = edge[axis];
              const double pos = xyz[3 * site + static_cast<std::size_t>(axis)];
              cert.lo[axis] = pos - cloudMax[axis];
              cert.hi[axis] = pos - cloudMin[axis];
              if ((vacuumMask & (1 << axis)) != 0) {
                const double bound = std::max(std::abs(cert.lo[axis]), std::abs(cert.hi[axis]));
                cert.spanV2 += bound * bound;
              }
            }
            cert.rF = std::sqrt(std::max(0.0, rowCutoffSq - cert.spanV2));
            return clipper.certifiedBy(cert);
          };
          // Every image sits past the search ball. Planes inside that ball are
          // clipped first, and only then can an image be dropped: a later
          // plane cannot meet a cell that the nearer ball already closed.
          if (vacuumMask != 0) {
            const std::size_t baseCount = disp.size();
            const bool trackShift = shifts.size() == baseCount;
            std::size_t nearEnd = firstNew;
            for (std::size_t t = firstNew; t < baseCount; ++t) {
              if (dot(disp[t], disp[t]) > fetchedSq) {
                continue;
              }
              if (nearEnd != t) {
                std::swap(disp[nearEnd], disp[t]);
                std::swap(who[nearEnd], who[t]);
                if (trackShift) {
                  std::swap(shifts[nearEnd], shifts[t]);
                }
              }
              ++nearEnd;
            }
            auto &farDisp = scratchSlot.get().farDisp;
            auto &farWho = scratchSlot.get().farWho;
            auto &farShift = scratchSlot.get().farShift;
            farDisp.assign(disp.begin() + static_cast<std::ptrdiff_t>(nearEnd), disp.end());
            farWho.assign(who.begin() + static_cast<std::ptrdiff_t>(nearEnd), who.end());
            farShift.clear();
            if (trackShift) {
              farShift.assign(shifts.begin() + static_cast<std::ptrdiff_t>(nearEnd),
                              shifts.end());
            }
            disp.resize(nearEnd);
            who.resize(nearEnd);
            if (trackShift) {
              shifts.resize(nearEnd);
            }
            clipper.clip(disp, firstNew);
            disp.insert(disp.end(), farDisp.begin(), farDisp.end());
            who.insert(who.end(), farWho.begin(), farWho.end());
            if (trackShift) {
              shifts.insert(shifts.end(), farShift.begin(), farShift.end());
            }
            vacuumReplay = !clipper.canContinue();
            vacuumLimit = 2.0 * std::sqrt(std::max(0.0, clipper.radiusSquared())) *
                          (1.0 + kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
            double maxPrimary = fetched;
            for (std::size_t t = nearEnd; t < baseCount; ++t) {
              maxPrimary = std::max(maxPrimary, std::sqrt(dot(disp[t], disp[t])));
            }
            if (!vacuumReplay) {
              for (int s0 = lo0; s0 <= hi0; ++s0) {
                for (int s1 = lo1; s1 <= hi1; ++s1) {
                  for (int s2 = lo2; s2 <= hi2; ++s2) {
                    if (s0 == 0 && s1 == 0 && s2 == 0) {
                      continue;
                    }
                    const Vec3 lattice{static_cast<double>(s0) * edge[0],
                                       static_cast<double>(s1) * edge[1],
                                       static_cast<double>(s2) * edge[2]};
                    const double length = std::sqrt(dot(lattice, lattice));
                    vacuumShift[s0 + 1][s1 + 1][s2 + 1] = length;
                    // A fetched neighbour can shorten the image by its own length.
                    vacuumNear[s0 + 1][s1 + 1][s2 + 1] = length - maxPrimary <= vacuumLimit;
                  }
                }
              }
            }
            nVacSlot = 0;
            for (int s0 = lo0; s0 <= hi0; ++s0) {
              for (int s1 = lo1; s1 <= hi1; ++s1) {
                for (int s2 = lo2; s2 <= hi2; ++s2) {
                  if (s0 == 0 && s1 == 0 && s2 == 0) {
                    continue;
                  }
                  if (!vacuumReplay && !vacuumNear[s0 + 1][s1 + 1][s2 + 1]) {
                    continue;
                  }
                  vacSlot[nVacSlot++] = {s0, s1, s2, vacuumShift[s0 + 1][s1 + 1][s2 + 1]};
                }
              }
            }
            const double limit = 4.0 * clipper.radiusSquared();
            const SearchBounds hullNow = clipper.bounds();
            if (!cont) {
              addVacuumImages(i, Vec3{}, {0, 0, 0}, hullNow, limit);
            }
            for (std::size_t t = firstNew; t < baseCount; ++t) {
              const auto base = singleImage ? std::array<int, 3>{} : latticeShift(t);
              addVacuumImages(who[t], disp[t], base, hullNow, limit);
            }
            std::size_t kept = nearEnd;
            for (std::size_t t = nearEnd; t < disp.size(); ++t) {
              const double reach = dot(disp[t], disp[t]);
              if (reach > limit || hullNow.misses(disp[t], reach)) {
                continue;
              }
              if (kept != t) {
                disp[kept] = std::move(disp[t]);
                who[kept] = who[t];
                if (trackShift) {
                  shifts[kept] = shifts[t];
                }
              }
              ++kept;
            }
            disp.resize(kept);
            who.resize(kept);
            if (trackShift) {
              shifts.resize(kept);
            }
            if (kept > nearEnd) {
              if (vacuumReplay) {
                clipper.reseed();
                clipper.clip(disp, 0);
              } else {
                clipper.clip(disp, nearEnd);
              }
            }
            // The base list holds only the images inside the search ball.
            // A vacuum copy of a site outside that ball can still cut.
            const std::size_t sweepFrom = disp.size();
            const double sweepPad =
                1.0 + kPlaneComparisonUlps * std::numeric_limits<double>::epsilon();
            const double sweepLimit = 4.0 * clipper.radiusSquared() * sweepPad;
            double activeLimit = sweepLimit;
            SearchBounds activeHull = clipper.bounds();
            bool activeOpen = clipper.hasBoxFace();
            auto &vacStamp = scratchSlot.get().vacStamp;
            auto &vacHead = scratchSlot.get().vacHead;
            auto &vacNext = scratchSlot.get().vacNext;
            auto &vacGen = scratchSlot.get().vacGen;
            if (vacStamp.size() != result.size()) {
              vacStamp.assign(result.size(), 0);
              vacHead.assign(result.size(), -1);
            }
            if (++vacGen == 0) {
              std::fill(vacStamp.begin(), vacStamp.end(), 0);
              vacGen = 1;
            }
            vacNext.resize(disp.size());
            for (std::size_t t = 0; t < disp.size(); ++t) {
              const auto nb = static_cast<std::size_t>(who[t]);
              vacNext[t] = (vacStamp[nb] == vacGen) ? vacHead[nb] : -1;
              vacStamp[nb] = vacGen;
              vacHead[nb] = static_cast<int>(t);
            }
            const auto sweepVacuum = [&](int neighbour, const Vec3 &extra,
                                         const std::array<int, 3> &image) {
              const double reach = dot(extra, extra);
              if (!(reach > 0.0) || reach > activeLimit) {
                return;
              }
              if (!activeOpen && activeHull.misses(extra, reach)) {
                return;
              }
              const auto nb = static_cast<std::size_t>(neighbour);
              if (vacStamp[nb] == vacGen) {
                for (int t = vacHead[nb]; t >= 0;
                     t = vacNext[static_cast<std::size_t>(t)]) {
                  const auto ut = static_cast<std::size_t>(t);
                  const Vec3 gap{disp[ut][0] - extra[0], disp[ut][1] - extra[1],
                                 disp[ut][2] - extra[2]};
                  if (dot(gap, gap) <= 1e-18 * (reach + 1.0)) {
                    return;
                  }
                }
              }
              const std::size_t before = disp.size();
              append(neighbour, extra, image);
              if (disp.size() > before) {
                vacNext.push_back(vacStamp[nb] == vacGen ? vacHead[nb] : -1);
                vacStamp[nb] = vacGen;
                vacHead[nb] = static_cast<int>(before);
              }
            };
            // Near vacuum copies close a surface cell.
            // A later copy sits outside the vertex ball and cannot cut it.
            bool sweepClipped = false;
            if (orthoRows && orthoGrid.allInBox) {
              auto &bins = scratchSlot.get().bins;
              bins.clear();
              const SearchBounds *sweepHull = activeOpen ? nullptr : &activeHull;
              orthoGrid.forEachBin(
                  static_cast<int>(site), xyz.data(), -1.0, sweepLimit,
                  [&](const OrthoGrid::BinRef &bin) {
                    if (hasVacuumShift({bin.sx, bin.sy, bin.sz})) {
                      bins.push_back(bin);
                    }
                  },
                  sweepHull);
              std::sort(bins.begin(), bins.end(),
                        [](const OrthoGrid::BinRef &a, const OrthoGrid::BinRef &b) {
                          return a.near2 < b.near2;
                        });
              double siteX = 0.0;
              double siteY = 0.0;
              double siteZ = 0.0;
              int imgX = 0;
              int imgY = 0;
              int imgZ = 0;
              orthoGrid.wrappedSite(static_cast<int>(site), xyz.data(), siteX,
                                    siteY, siteZ, imgX, imgY, imgZ);
              std::size_t applied = disp.size();
              for (const OrthoGrid::BinRef &bin : bins) {
                activeOpen = clipper.hasBoxFace();
                activeLimit = 4.0 * clipper.radiusSquared() * sweepPad;
                if (!activeOpen) {
                  activeHull = clipper.bounds();
                }
                if (bin.near2 > activeLimit) {
                  break;
                }
                if (!activeOpen &&
                    orthoGrid.binMissesKept(bin, siteX, siteY, siteZ,
                                            activeHull)) {
                  continue;
                }
                orthoGrid.emit(
                    bin, siteX, siteY, siteZ, imgX, imgY, imgZ, -1.0, activeLimit,
                    [&](int neighbour, double vx, double vy, double vz,
                        double squared, int sx, int sy, int sz) {
                      (void)squared;
                      sweepVacuum(neighbour, Vec3{vx, vy, vz}, {sx, sy, sz});
                    },
                    activeOpen ? nullptr : &activeHull);
                if (disp.size() <= applied) {
                  continue;
                }
                if (!clipper.canContinue()) {
                  clipper.reseed();
                  clipper.clip(disp, 0);
                } else {
                  clipper.clip(disp, applied);
                }
                applied = disp.size();
              }
              sweepClipped = true;
            } else {
              if (orthoRows) {
                const SearchBounds *sweepHull =
                    activeOpen ? nullptr : &activeHull;
                orthoGrid.visit(
                    static_cast<int>(site), xyz.data(), -1.0, sweepLimit,
                    [&](int neighbour, double vx, double vy, double vz,
                        double squared, int sx, int sy, int sz) {
                      const std::array<int, 3> image{sx, sy, sz};
                      if (!hasVacuumShift(image)) {
                        return;
                      }
                      (void)squared;
                      sweepVacuum(neighbour, Vec3{vx, vy, vz}, image);
                    },
                    sweepHull);
              } else {
                for (int neighbour = 0;
                     neighbour < static_cast<int>(result.size()); ++neighbour) {
                  const auto other = 3 * static_cast<std::size_t>(neighbour);
                  const auto here = 3 * site;
                  Vec3 base{xyz[here] - xyz[other],
                            xyz[here + 1] - xyz[other + 1],
                            xyz[here + 2] - xyz[other + 2]};
                  std::array<int, 3> baseShift{0, 0, 0};
                  for (int axis = 0; axis < 3; ++axis) {
                    const auto a = static_cast<std::size_t>(axis);
                    const double turns = std::round(base[a] / edge[axis]);
                    baseShift[a] = static_cast<int>(turns);
                    base[a] -= turns * edge[axis];
                  }
                  for (int s0 = lo0; s0 <= hi0; ++s0) {
                    for (int s1 = lo1; s1 <= hi1; ++s1) {
                      for (int s2 = lo2; s2 <= hi2; ++s2) {
                        if (s0 == 0 && s1 == 0 && s2 == 0) {
                          continue;
                        }
                        const Vec3 extra{
                            base[0] - static_cast<double>(s0) * edge[0],
                            base[1] - static_cast<double>(s1) * edge[1],
                            base[2] - static_cast<double>(s2) * edge[2]};
                        sweepVacuum(neighbour, extra,
                                    {baseShift[0] + s0, baseShift[1] + s1,
                                     baseShift[2] + s2});
                      }
                    }
                  }
                }
              }
            }
            if (!sweepClipped && disp.size() > sweepFrom) {
              if (!clipper.canContinue()) {
                clipper.reseed();
                clipper.clip(disp, 0);
              } else {
                clipper.clip(disp, sweepFrom);
              }
            }
          } else if (!stageShell) {
            clipper.clip(disp, firstNew);
          }
          const double radiusSq = clipper.radiusSquared();
          const bool hasBox = clipper.hasBoxFace();
          const bool bounded = closedByShell || certifiedNow();
          // Only a closed outer cell (no surviving seeding-box faces) bounds
          // all remaining bisectors and can safely be kept across passes.
          const bool outerCell = !hasBox;
          hint.nextCutoff = std::max(rowSearch, rowCutoff * kRadiusGrowthFactor);
          hint.priorCutoffSq = 0.0;
          hint.searchedSq = bounded ? 0.0 : rowSearchSq;
          hint.active.clear();
          // A closed cell keeps its mesh.
          // The next pass adds the outer shell.
          // A flat cell that still shows a seeding face widens that cube.
          const bool flat = clipper.selectiveReject();
          const bool keepCell = !bounded && outerCell && clipper.canContinue();
          if (!bounded && flat && !keepCell) {
            hint.widen = true;
            hint.searchedSq = 0.0;
          }
          if (shifts.size() != disp.size() && (keepCell || !singleImage)) {
            const auto known = shifts.size();
            shifts.resize(disp.size());
            if (singleImage && !frameBox.triclinic) {
              for (std::size_t t = known; t < disp.size(); ++t) {
                shifts[t] = latticeShift(t);
              }
            } else {
              for (std::size_t t = known; t < disp.size(); ++t) {
                const auto j = 3 * static_cast<std::size_t>(who[t]);
                const auto i0 = 3 * site;
                const auto &d = disp[t];
                const double z = std::round((xyz[i0 + 2] - xyz[j + 2] - d[2]) / frameBox.lz);
                const double y = std::round((xyz[i0 + 1] - xyz[j + 1] - d[1] - z * frameBox.yz) /
                                            frameBox.ly);
                const double x = std::round((xyz[i0] - xyz[j] - d[0] - z * frameBox.xz -
                                            y * frameBox.xy) / frameBox.lx);
                shifts[t] = {static_cast<int>(x), static_cast<int>(y), static_cast<int>(z)};
              }
            }
          }
          if (!bounded && outerCell) {
            const double sufficient = std::nextafter(2.0 * std::sqrt(radiusSq),
                                                    std::numeric_limits<double>::infinity());
            hint.nextCutoff = std::max(rowSearch, std::min(hint.nextCutoff, sufficient));
            hint.priorCutoffSq = rowCutoffSq *
                (1.0 - kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
            hint.bounds = clipper.bounds();
            clipper.generators([&](std::size_t t) {
              const auto shift = latticeShift(t);
              if (dot(disp[t], disp[t]) <= hint.priorCutoffSq ||
                  (vacuumMask != 0 && hasVacuumShift(shift))) {
                hint.active.push_back({disp[t], who[t], shift});
              }
            });
            if (hint.active.empty()) {
              hint.priorCutoffSq = 0.0;
            }
          }
          if (!bounded && asMesh) {
            if (keepCell) {
              if (!owned) {
                held[site] = std::make_unique<IndexedCellClipper>(std::move(localClip));
              }
              snap.disp.swap(disp);
              snap.who.swap(who);
              snap.shifts.swap(shifts);
            }
            ++pending;
            return;
          }
          const double total = clipper.measureFaces(
              disp, measuredFaces, measuredVerts, asMesh, areas,
              vertices);
          cell.neighbours.clear();
          cell.weights.clear();
          cell.displacements.clear();
          // Outside the search radius no bisector can reach these vertices.
          cell.certified = total > 0.0 && bounded;
          pending += !cell.certified;
          const double minimumArea = total * (asMesh
              ? kFaceAreaUlps * std::numeric_limits<double>::epsilon()
              : kMinWeightAreaFraction);
          retained.clear();
          for (std::size_t f = 0; f < measuredFaces.size(); ++f) {
            const auto &mf = measuredFaces[f];
            if (mf.area > minimumArea &&
                static_cast<std::size_t>(mf.label) < disp.size()) {
              retained.push_back(f);
            }
          }
          // Order only the surviving faces.
          if (queryRows) {
            const auto faceLess = [&](std::size_t a, std::size_t b) {
              const auto ta = static_cast<std::size_t>(measuredFaces[a].label);
              const auto tb = static_cast<std::size_t>(measuredFaces[b].label);
              if (who[ta] != who[tb]) {
                return who[ta] < who[tb];
              }
              return shifts[ta] < shifts[tb];
            };
            if (retained.size() <= 32) {
              for (std::size_t k = 1; k < retained.size(); ++k) {
                const auto key = retained[k];
                std::size_t j = k;
                while (j > 0 && faceLess(key, retained[j - 1])) {
                  retained[j] = retained[j - 1];
                  --j;
                }
                retained[j] = key;
              }
            } else {
              std::sort(retained.begin(), retained.end(), faceLess);
            }
          } else {
            if (retained.size() <= 32) {
              for (std::size_t k = 1; k < retained.size(); ++k) {
                const auto key = retained[k];
                const int keyLabel = measuredFaces[key].label;
                std::size_t j = k;
                while (j > 0 && measuredFaces[retained[j - 1]].label > keyLabel) {
                  retained[j] = retained[j - 1];
                  --j;
                }
                retained[j] = key;
              }
            } else {
              std::sort(retained.begin(), retained.end(), [&](auto a, auto b) {
                return measuredFaces[a].label < measuredFaces[b].label;
              });
            }
          }

          if (meshes != nullptr) {
            if (cell.certified) {
              // Each worker writes only its own pool.
#ifdef SEAMS_HAS_OPENMP
              const int worker = omp_get_thread_num();
#else
              const int worker = 0;
#endif
              auto &pool = pools[static_cast<std::size_t>(worker)];
              auto &mesh = meshes[site];
              mesh.pool = worker;
              mesh.faceBegin = static_cast<int>(pool.faceAreas.size());
              mesh.vertBegin = static_cast<int>(pool.xyz.size() / 3);
              int verts = 0;
              for (const auto f : retained) {
                const auto &mf = measuredFaces[f];
                const auto t = static_cast<std::size_t>(mf.label);
                const auto &d = disp[t];
                // Each pyramid has height half the site separation.
                mesh.volume += mf.area * std::sqrt(dot(d, d)) / 6.0;
                mesh.surface += mf.area;
                pool.faceAreas.push_back(mf.area);
                pool.neighbours.push_back(who[t]);
                const auto shift = latticeShift(t);
                pool.shifts.push_back(shift[0]);
                pool.shifts.push_back(shift[1]);
                pool.shifts.push_back(shift[2]);
                pool.counts.push_back(static_cast<int>(mf.vCount));
                if (mf.vCount > 0) {
                  const double *raw = measuredVerts[static_cast<std::size_t>(mf.vBegin)].data();
                  pool.xyz.insert(pool.xyz.end(), raw, raw + mf.vCount * 3);
                  verts += mf.vCount;
                }
              }
              mesh.faceCount = static_cast<int>(retained.size());
              mesh.vertCount = verts;
            }
            return;
          }

          if (asMesh) {
            if (cell.certified) {
              auto &shape = (*geometry)[site];
              shape.certified = true;
              shape.faces.reserve(retained.size());
              double areaSum = 0.0;
              for (const auto f : retained) {
                const auto &mf = measuredFaces[f];
                const auto t = static_cast<std::size_t>(mf.label);
                const auto &d = disp[t];
                // Each pyramid has height half the site separation.
                shape.volume += mf.area * std::sqrt(dot(d, d)) / 6.0;
                areaSum += mf.area;
                auto &face = shape.faces.emplace_back();
                face.neighbour = who[t];
                face.shift = latticeShift(t);
                face.area = mf.area;
                const auto *vPtr = measuredVerts.data() + mf.vBegin;
                face.vertices.assign(vPtr, vPtr + mf.vCount);
              }
              shape.surfaceArea += areaSum;
            }
            return;
          }

          double kept = 0.0;
          for (const auto f : retained) {
            const auto &mf = measuredFaces[f];
            const auto t = static_cast<std::size_t>(mf.label);
            cell.neighbours.push_back(who[t]);
            cell.weights.push_back(mf.area);
            cell.displacements.push_back(disp[t]);
            kept += mf.area;
          }
          for (double &weight : cell.weights) {
            weight /= kept;
          }
          if (!cell.certified && keepCell) {
            if (!owned) {
              held[site] = std::make_unique<IndexedCellClipper>(std::move(localClip));
            }
            snap.disp.swap(disp);
            snap.who.swap(who);
            snap.shifts.swap(shifts);
          }
        });
      }
    }
    errors.rethrow();
    if (pending == 0 || cutoff >= maxCutoff) {
      break;
    }
    if (orthoRows && vacuumMask == 0 && !retry) {
      const double gridEdge = std::max(binEdge, 8.0);
      orthoGrid.build(xyz.data(), static_cast<int>(result.size()), frameBox.ox,
                      frameBox.oy, frameBox.oz, frameBox.lx, frameBox.ly,
                      frameBox.lz, gridEdge, 0.0);
    }
    retry = true;
    cutoff = std::min(maxCutoff, std::max(cutoff * kRadiusGrowthFactor, searchRadius));
  }
  if (packed != nullptr) {
    const std::size_t nSites = siteMeshes.size();
    bool complete = true;
    std::size_t nFaces = 0;
    std::size_t nVerts = 0;
    for (std::size_t site = 0; site < nSites; ++site) {
      if (!result[site].certified) {
        complete = false;
        break;
      }
      nFaces += static_cast<std::size_t>(siteMeshes[site].faceCount);
      nVerts += static_cast<std::size_t>(siteMeshes[site].vertCount);
    }
    packed->complete = complete;
    if (complete) {
      // Each column is appended, so a fresh buffer is not zeroed first.
      packed->volumes.clear();
      packed->surfaceAreas.clear();
      packed->faceAreas.clear();
      packed->neighbours.clear();
      packed->shifts.clear();
      packed->vertices.clear();
      packed->volumes.reserve(nSites);
      packed->surfaceAreas.reserve(nSites);
      packed->faceAreas.reserve(nFaces);
      packed->neighbours.reserve(nFaces);
      packed->shifts.reserve(nFaces * 3);
      packed->vertices.reserve(nVerts * 3);
      packed->siteOffsets.clear();
      packed->faceOffsets.clear();
      packed->siteOffsets.reserve(nSites + 1);
      packed->faceOffsets.reserve(nFaces + 1);
      packed->siteOffsets.push_back(0);
      packed->faceOffsets.push_back(0);
      std::size_t faceAt = 0;
      std::size_t vertAt = 0;
      for (std::size_t site = 0; site < nSites; ++site) {
        const auto &mesh = siteMeshes[site];
        const auto &pool = pools[static_cast<std::size_t>(mesh.pool)];
        packed->volumes.push_back(mesh.volume);
        packed->surfaceAreas.push_back(mesh.surface);
        const auto faceBegin = static_cast<std::ptrdiff_t>(mesh.faceBegin);
        const auto faceCount = static_cast<std::size_t>(mesh.faceCount);
        const auto faceEnd = faceBegin + static_cast<std::ptrdiff_t>(faceCount);
        const auto vertBegin = static_cast<std::ptrdiff_t>(mesh.vertBegin);
        const auto vertEnd =
            vertBegin + static_cast<std::ptrdiff_t>(mesh.vertCount);
        packed->faceAreas.insert(packed->faceAreas.end(),
                                 pool.faceAreas.begin() + faceBegin,
                                 pool.faceAreas.begin() + faceEnd);
        packed->neighbours.insert(packed->neighbours.end(),
                                  pool.neighbours.begin() + faceBegin,
                                  pool.neighbours.begin() + faceEnd);
        packed->shifts.insert(packed->shifts.end(),
                              pool.shifts.begin() + faceBegin * 3,
                              pool.shifts.begin() + faceEnd * 3);
        packed->vertices.insert(packed->vertices.end(),
                                pool.xyz.begin() + vertBegin * 3,
                                pool.xyz.begin() + vertEnd * 3);
        for (std::size_t face = 0; face < faceCount; ++face) {
          const auto at = static_cast<std::size_t>(faceBegin) + face;
          vertAt += static_cast<std::size_t>(pool.counts[at]);
          packed->faceOffsets.push_back(vertAt);
        }
        faceAt += faceCount;
        packed->siteOffsets.push_back(faceAt);
      }
    }
  }
  return result;
}

chill::SteinhardtQl steinhardtQlFromCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<chill::VoronoiWeights> &cells, int orderL) {
  chill::SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(yCloud.nop), 0.0);
  result.qlBar.assign(static_cast<std::size_t>(yCloud.nop), 0.0);
  if (orderL != 3 && orderL != 4 && orderL != 6 && orderL != 8) {
    return result;
  }
  const int nComp = 2 * orderL + 1;
  const double prefactor = 4.0 * std::numbers::pi / (2.0 * orderL + 1.0);

  // Weighted q_lm(i) = sum_j w_ij Y_lm(u_ij), the facet weights replacing the
  // 1/N_b of the unweighted parameter
  std::vector<std::complex<double>> qlm(
      static_cast<size_t>(yCloud.nop) * static_cast<std::size_t>(nComp), {0.0, 0.0});
  for (int i = 0; i < yCloud.nop; i++) {
    const auto &cell = cells[static_cast<std::size_t>(i)];
    for (size_t k = 0; k < cell.neighbours.size(); k++) {
      const auto d = cell.displacements.empty() ? gen::relDist(yCloud, i, cell.neighbours[k])
                                               : cell.displacements[k];
      // radialCoord carries the r > 0 guard
      const std::array<double, 2> angles = sph::radialCoord(d);
      const auto ylm = sph::spheriHarmo(orderL, angles);
      for (int m = 0; m < nComp; m++) {
        qlm[static_cast<size_t>(i) * static_cast<std::size_t>(nComp) + static_cast<std::size_t>(m)] += cell.weights[k] * ylm[static_cast<std::size_t>(m)];
      }
    }
  }

  for (int i = 0; i < yCloud.nop; i++) {
    const size_t row = static_cast<size_t>(i) * static_cast<std::size_t>(nComp);
    double sumLocal = 0.0;
    for (int m = 0; m < nComp; m++) {
      sumLocal += std::norm(qlm[row + static_cast<std::size_t>(m)]);
    }
    result.ql[static_cast<std::size_t>(i)] = std::sqrt(prefactor * sumLocal);

    // Lechner-Dellago average of the weighted q_lm over the particle and its
    // facet neighbours
    std::vector<std::complex<double>> bar(qlm.begin() + static_cast<std::ptrdiff_t>(row),
                                          qlm.begin() + static_cast<std::ptrdiff_t>(row) + nComp);
    int contributing = 1;
    for (const int j : cells[static_cast<std::size_t>(i)].neighbours) {
      const size_t jRow = static_cast<size_t>(j) * static_cast<std::size_t>(nComp);
      for (int m = 0; m < nComp; m++) {
        bar[static_cast<std::size_t>(m)] += qlm[jRow + static_cast<std::size_t>(m)];
      }
      contributing++;
    }
    double sumBar = 0.0;
    for (int m = 0; m < nComp; m++) {
      bar[static_cast<std::size_t>(m)] /= static_cast<double>(contributing);
      sumBar += std::norm(bar[static_cast<std::size_t>(m)]);
    }
    result.qlBar[static_cast<std::size_t>(i)] = std::sqrt(prefactor * sumBar);
  }
  return result;
}

} // namespace

std::vector<chill::VoronoiWeights> chill::voronoiFacetWeights(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff) {
  return voronoiFacets(yCloud, candidateCutoff, nullptr);
}

std::vector<chill::VoronoiCell> chill::voronoiCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff) {
  std::vector<VoronoiCell> geometry(static_cast<std::size_t>(yCloud.nop));
  voronoiFacets(yCloud, candidateCutoff, &geometry);
  return geometry;
}

chill::VoronoiPacked chill::voronoiPacked(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff) {
  VoronoiPacked packed;
  voronoiFacets(yCloud, candidateCutoff, nullptr, &packed);
  return packed;
}

chill::SteinhardtQl chill::steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, int orderL) {
  return steinhardtQlFromCells(yCloud, chill::voronoiFacetWeights(yCloud, candidateCutoff),
                               orderL);
}

chill::SteinhardtQl chill::steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<chill::VoronoiWeights> &cells, int orderL) {
  return steinhardtQlFromCells(yCloud, cells, orderL);
}
