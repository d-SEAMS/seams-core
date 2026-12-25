//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <compiler_compat.hpp>
#include <order_parameter.hpp>

#include <cpu_features.hpp>
#include <franzblau.hpp>
#include <generic.hpp>
#include <neighbours.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define SEAMS_COVERAGE_AVX512 1
#endif

namespace {

struct V3 {
  double x;
  double y;
  double z;
};

struct Plane {
  double xy;
  double xz;
  double yz;
};

struct Acc {
  double xy = 0.0;
  double xz = 0.0;
  double yz = 0.0;
  double sxy[4] = {};
  double sxz[4] = {};
  double syz[4] = {};
  std::int64_t n3 = 0;
  std::int64_t n4 = 0;
  std::int64_t n5 = 0;
  std::int64_t n6 = 0;
};

Plane cross(V3 a, V3 b) {
  return {a.x * b.y - a.y * b.x, a.x * b.z - a.z * b.x, a.y * b.z - a.z * b.y};
}

Plane addp(Plane a, Plane b) {
  return {a.xy + b.xy, a.xz + b.xz, a.yz + b.yz};
}

// Shoelace on the same coordinates as projAreaSingleRing: the source atom
// stays put, and every other vertex is the image already stored relative
// to that source. Halve the ring, then the caller adds it. Doing the
// halving on the finished sum rounds differently.
void add_ring(Acc &a, const V3 *r, int k, const V3 &origin) {
  double xy = 0.0;
  double xz = 0.0;
  double yz = 0.0;
  for (int i = 0; i < k; ++i) {
    const int j = (i + 1 == k) ? 0 : i + 1;
    const double xi = r[i].x + origin.x;
    const double yi = r[i].y + origin.y;
    const double zi = r[i].z + origin.z;
    const double xj = r[j].x + origin.x;
    const double yj = r[j].y + origin.y;
    const double zj = r[j].z + origin.z;
    xy += (xj + xi) * (yj - yi);
    xz += (xj + xi) * (zj - zi);
    yz += (yj + yi) * (zj - zi);
  }
  const double axy = std::fabs(xy) * 0.5;
  const double axz = std::fabs(xz) * 0.5;
  const double ayz = std::fabs(yz) * 0.5;
  a.xy += axy;
  a.xz += axz;
  a.yz += ayz;
  if (k >= 3 && k <= 6) {
    const int slot = k - 3;
    a.sxy[slot] += axy;
    a.sxz[slot] += axz;
    a.syz[slot] += ayz;
  }
}

struct GroupSum {
  double xy;
  double xz;
  double yz;
  std::int64_t n;
};

GroupSum pentagon_scalar(const int *lid, const double *lxy, const double *lxz, const double *lyz,
                         int nl, const int *rid, const double *rxy, const double *rxz,
                         const double *ryz, int nr, const std::uint64_t *bits, int words) {
  auto has = [&](int i, int j) {
    return (bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
                 (static_cast<unsigned>(j) >> 6)] >>
            (static_cast<unsigned>(j) & 63u)) &
           1ull;
  };
  GroupSum s{0.0, 0.0, 0.0, 0};
  for (int i = 0; i < nl; ++i) {
    const int a = lid[i];
    for (int c = 0; c < nr; ++c) {
      if (has(a, rid[c])) {
        continue;
      }
      s.xy += std::fabs(lxy[i] + rxy[c]) * 0.5;
      s.xz += std::fabs(lxz[i] + rxz[c]) * 0.5;
      s.yz += std::fabs(lyz[i] + ryz[c]) * 0.5;
      ++s.n;
    }
  }
  return s;
}

#ifdef SEAMS_COVERAGE_AVX512
SEAMS_INLINE_ATTR __attribute__((target("avx512f"))) inline GroupSum
pentagon_avx(const int *lid, const double *lxy, const double *lxz, const double *lyz, int nl,
             const int *rid, const double *rxy, const double *rxz, const double *ryz, int nr,
             const std::uint64_t *bits, int words) {
  auto has = [&](int i, int j) {
    return (bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
                 (static_cast<unsigned>(j) >> 6)] >>
            (static_cast<unsigned>(j) & 63u)) &
           1ull;
  };
  const __m512i keep = _mm512_set1_epi64(0x7fffffffffffffffLL);
  GroupSum s{0.0, 0.0, 0.0, 0};
  for (int i = 0; i < nl; ++i) {
    const __m512d fx = _mm512_set1_pd(lxy[i]);
    const __m512d fy = _mm512_set1_pd(lxz[i]);
    const __m512d fz = _mm512_set1_pd(lyz[i]);
    __m512d sx = _mm512_setzero_pd();
    __m512d sy = _mm512_setzero_pd();
    __m512d sz = _mm512_setzero_pd();
    const int a = lid[i];
    const std::uint64_t *row =
        bits + static_cast<std::size_t>(a) * static_cast<std::size_t>(words);
    int c = 0;
    alignas(64) std::int64_t widx[8];
    alignas(64) std::int64_t sh[8];
    for (; c + 8 <= nr; c += 8) {
      for (int k = 0; k < 8; ++k) {
        const unsigned id = static_cast<unsigned>(rid[c + k]);
        widx[k] = static_cast<std::int64_t>(id >> 6);
        sh[k] = static_cast<std::int64_t>(id & 63u);
      }
      const __m512i gathered = _mm512_i64gather_epi64(_mm512_load_si512(widx), row, 8);
      const __m512i bitv = _mm512_sllv_epi64(_mm512_set1_epi64(1), _mm512_load_si512(sh));
      const __mmask8 adj = _mm512_test_epi64_mask(gathered, bitv);
      const __mmask8 m = static_cast<__mmask8>(adj ^ 0xff);
      const __m512d half = _mm512_set1_pd(0.5);
      const __m512d vx = _mm512_mul_pd(
          half, _mm512_castsi512_pd(_mm512_and_si512(
                    _mm512_castpd_si512(_mm512_add_pd(fx, _mm512_loadu_pd(rxy + c))), keep)));
      const __m512d vy = _mm512_mul_pd(
          half, _mm512_castsi512_pd(_mm512_and_si512(
                    _mm512_castpd_si512(_mm512_add_pd(fy, _mm512_loadu_pd(rxz + c))), keep)));
      const __m512d vz = _mm512_mul_pd(
          half, _mm512_castsi512_pd(_mm512_and_si512(
                    _mm512_castpd_si512(_mm512_add_pd(fz, _mm512_loadu_pd(ryz + c))), keep)));
      sx = _mm512_mask_add_pd(sx, m, sx, vx);
      sy = _mm512_mask_add_pd(sy, m, sy, vy);
      sz = _mm512_mask_add_pd(sz, m, sz, vz);
      s.n += __builtin_popcount(static_cast<unsigned>(m));
    }
    s.xy += _mm512_reduce_add_pd(sx);
    s.xz += _mm512_reduce_add_pd(sy);
    s.yz += _mm512_reduce_add_pd(sz);
    for (; c < nr; ++c) {
      if (has(a, rid[c])) {
        continue;
      }
      s.xy += std::fabs(lxy[i] + rxy[c]) * 0.5;
      s.xz += std::fabs(lxz[i] + rxz[c]) * 0.5;
      s.yz += std::fabs(lyz[i] + ryz[c]) * 0.5;
      ++s.n;
    }
  }
  return s;
}
#endif

template <typename Sum>
void add_source_pentagons(Acc &acc, const std::vector<int> &L2,
                          const std::vector<std::vector<int>> &arms, const std::vector<V3> &image,
                          const std::uint64_t *bits, int words, Sum &&sum_pairs) {
  auto has = [&](int i, int j) {
    return (bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
                 (static_cast<unsigned>(j) >> 6)] >>
            (static_cast<unsigned>(j) & 63u)) &
           1ull;
  };
  std::vector<int> left, right, lid, rid;
  std::vector<double> lxy, lxz, lyz, rxy, rxz, ryz;
  for (std::size_t pi = 0; pi < L2.size(); ++pi) {
    const int p = L2[pi];
    const auto &ap = arms[static_cast<std::size_t>(p)];
    if (ap.empty()) {
      continue;
    }
    const V3 P = image[static_cast<std::size_t>(p)];
    for (std::size_t qi = pi + 1; qi < L2.size(); ++qi) {
      const int q = L2[qi];
      if (!has(p, q)) {
        continue;
      }
      const auto &aq = arms[static_cast<std::size_t>(q)];
      const V3 Q = image[static_cast<std::size_t>(q)];
      const Plane K = cross(P, Q);
      left.clear();
      right.clear();
      for (int a : ap) {
        if (!has(a, q)) {
          left.push_back(a);
        }
      }
      for (int c : aq) {
        if (!has(p, c)) {
          right.push_back(c);
        }
      }
      if (left.empty() || right.empty()) {
        continue;
      }
      lid.clear();
      rid.clear();
      lxy.clear();
      lxz.clear();
      lyz.clear();
      rxy.clear();
      rxz.clear();
      ryz.clear();
      for (int a : left) {
        const Plane fa = cross(image[static_cast<std::size_t>(a)], P);
        lid.push_back(a);
        lxy.push_back(fa.xy);
        lxz.push_back(fa.xz);
        lyz.push_back(fa.yz);
      }
      for (int c : right) {
        const Plane gc = addp(cross(Q, image[static_cast<std::size_t>(c)]), K);
        rid.push_back(c);
        rxy.push_back(gc.xy);
        rxz.push_back(gc.xz);
        ryz.push_back(gc.yz);
      }
      const GroupSum g = sum_pairs(lid.data(), lxy.data(), lxz.data(), lyz.data(),
                                   static_cast<int>(lid.size()), rid.data(), rxy.data(), rxz.data(),
                                   ryz.data(), static_cast<int>(rid.size()), bits, words);
      acc.xy += g.xy;
      acc.xz += g.xz;
      acc.yz += g.yz;
      acc.sxy[2] += g.xy;
      acc.sxz[2] += g.xz;
      acc.syz[2] += g.yz;
      acc.n5 += g.n;
    }
  }
}

#ifdef SEAMS_COVERAGE_AVX512
__attribute__((target("avx512f"))) void add_source_pentagons_avx(
    Acc &acc, const std::vector<int> &L2, const std::vector<std::vector<int>> &arms,
    const std::vector<V3> &image, const std::uint64_t *bits, int words) {
  auto has = [&](int i, int j) {
    return (bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
                 (static_cast<unsigned>(j) >> 6)] >>
            (static_cast<unsigned>(j) & 63u)) &
           1ull;
  };
  std::vector<int> left, right, lid, rid;
  std::vector<double> lxy, lxz, lyz, rxy, rxz, ryz;
  for (std::size_t pi = 0; pi < L2.size(); ++pi) {
    const int p = L2[pi];
    const auto &ap = arms[static_cast<std::size_t>(p)];
    if (ap.empty()) {
      continue;
    }
    const V3 P = image[static_cast<std::size_t>(p)];
    for (std::size_t qi = pi + 1; qi < L2.size(); ++qi) {
      const int q = L2[qi];
      if (!has(p, q)) {
        continue;
      }
      const auto &aq = arms[static_cast<std::size_t>(q)];
      const V3 Q = image[static_cast<std::size_t>(q)];
      const Plane K = cross(P, Q);
      left.clear();
      right.clear();
      for (int a : ap) {
        if (!has(a, q)) {
          left.push_back(a);
        }
      }
      for (int c : aq) {
        if (!has(p, c)) {
          right.push_back(c);
        }
      }
      if (left.empty() || right.empty()) {
        continue;
      }
      lid.clear();
      rid.clear();
      lxy.clear();
      lxz.clear();
      lyz.clear();
      rxy.clear();
      rxz.clear();
      ryz.clear();
      for (int a : left) {
        const Plane fa = cross(image[static_cast<std::size_t>(a)], P);
        lid.push_back(a);
        lxy.push_back(fa.xy);
        lxz.push_back(fa.xz);
        lyz.push_back(fa.yz);
      }
      for (int c : right) {
        const Plane gc = addp(cross(Q, image[static_cast<std::size_t>(c)]), K);
        rid.push_back(c);
        rxy.push_back(gc.xy);
        rxz.push_back(gc.xz);
        ryz.push_back(gc.yz);
      }
      const GroupSum g = pentagon_avx(lid.data(), lxy.data(), lxz.data(), lyz.data(),
                                      static_cast<int>(lid.size()), rid.data(), rxy.data(),
                                      rxz.data(), ryz.data(), static_cast<int>(rid.size()), bits, words);
      acc.xy += g.xy;
      acc.xz += g.xz;
      acc.yz += g.yz;
      acc.sxy[2] += g.xy;
      acc.sxz[2] += g.xz;
      acc.syz[2] += g.yz;
      acc.n5 += g.n;
    }
  }
}
#endif

void add_source_pentagons_scalar(Acc &acc, const std::vector<int> &L2,
                                 const std::vector<std::vector<int>> &arms,
                                 const std::vector<V3> &image, const std::uint64_t *bits, int words) {
  add_source_pentagons(acc, L2, arms, image, bits, words,
                       [](const int *lid, const double *lxy, const double *lxz, const double *lyz,
                          int nl, const int *rid, const double *rxy, const double *rxz,
                          const double *ryz, int nr, const std::uint64_t *row, int w) {
                         return pentagon_scalar(lid, lxy, lxz, lyz, nl, rid, rxy, rxz, ryz, nr, row, w);
                       });
}

int max_degree(const std::vector<int> &offsets) {
  int maxDeg = 0;
  if (offsets.size() < 2) {
    return 0;
  }
  const int n = static_cast<int>(offsets.size()) - 1;
  for (int i = 0; i < n; ++i) {
    const int deg = offsets[static_cast<std::size_t>(i) + 1] - offsets[static_cast<std::size_t>(i)];
    if (deg > maxDeg) {
      maxDeg = deg;
    }
  }
  return maxDeg;
}

// Same degree that seams_rings_find treats as too wide to store.
constexpr int kDenseDegree = 64;

} // namespace

topoparam::PrimitiveRingCoverage topoparam::primitiveRingCoverage(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, const std::vector<int> &offsets,
    const std::vector<int> &cols, int maxDepth) {
  if (maxDepth < 3 || maxDepth > 6) {
    throw std::invalid_argument("streaming coverage depth must be from 3 to 6");
  }
  const int n = yCloud.nop;
  if (n < 0 || static_cast<int>(yCloud.pts.size()) < n) {
    throw std::invalid_argument("coverage cloud has fewer points than nop");
  }
  if (n == 0) {
    return {};
  }
  if (static_cast<int>(offsets.size()) != n + 1 || offsets.front() != 0 ||
      offsets.back() != static_cast<int>(cols.size())) {
    throw std::invalid_argument("coverage neighbour CSR does not match the cloud");
  }
  for (int i = 0; i < n; ++i) {
    const int begin = offsets[static_cast<std::size_t>(i)];
    const int end = offsets[static_cast<std::size_t>(i) + 1];
    if (begin < 0 || end < begin || end > static_cast<int>(cols.size())) {
      throw std::invalid_argument("coverage neighbour CSR offsets are not monotone");
    }
  }
  const gen::FracBox box = gen::makeFracBox(yCloud);
  if (!box.ok) {
    throw std::invalid_argument("coverage needs a periodic box");
  }

  // A frame this narrow is the one calcCoverageArea sums from the stored
  // ring list. Visit each source's rings in that list's order without
  // holding the frame's rings in memory, and halve each ring identically to
  // projAreaSingleRing.
  if (max_degree(offsets) <= kDenseDegree) {
    struct NarrowCtx {
      const molSys::PointCloud<molSys::Point<double>, double> *cloud;
      const gen::FracBox *box;
      topoparam::PrimitiveRingCoverage out;
    };
    NarrowCtx ctx{&yCloud, &box, {}};
    auto visit = [](const int *ring, int k, void *raw) {
      if (k < 3 || k > 6) {
        return;
      }
      auto &c = *static_cast<NarrowCtx *>(raw);
      const auto &cloud = *c.cloud;
      double xs[6];
      double ys[6];
      double zs[6];
      const int origin = ring[0];
      const auto &p0 = cloud.pts[static_cast<std::size_t>(origin)];
      xs[0] = p0.x;
      ys[0] = p0.y;
      zs[0] = p0.z;
      for (int i = 1; i < k; ++i) {
        const auto &pi = cloud.pts[static_cast<std::size_t>(ring[i])];
        const auto dr = gen::relDistFromPoint(*c.box, cloud, origin, pi.x, pi.y, pi.z);
        xs[i] = p0.x - dr[0];
        ys[i] = p0.y - dr[1];
        zs[i] = p0.z - dr[2];
      }
      double areaXY = 0.0;
      double areaXZ = 0.0;
      double areaYZ = 0.0;
      for (int i = 0; i < k; ++i) {
        const int next = (i + 1) % k;
        areaXY += (xs[next] + xs[i]) * (ys[next] - ys[i]);
        areaXZ += (xs[next] + xs[i]) * (zs[next] - zs[i]);
        areaYZ += (ys[next] + ys[i]) * (zs[next] - zs[i]);
      }
      areaXY = std::abs(areaXY * 0.5);
      areaXZ = std::abs(areaXZ * 0.5);
      areaYZ = std::abs(areaYZ * 0.5);
      c.out.xy += areaXY;
      c.out.xz += areaXZ;
      c.out.yz += areaYZ;
      const int slot = k - 3;
      c.out.by_size[slot][0] += areaXY;
      c.out.by_size[slot][1] += areaXZ;
      c.out.by_size[slot][2] += areaYZ;
      if (k == 3) {
        ++c.out.n3;
      } else if (k == 4) {
        ++c.out.n4;
      } else if (k == 5) {
        ++c.out.n5;
      } else if (k == 6) {
        ++c.out.n6;
      }
    };
    primitive::forEachRing(offsets, cols, maxDepth, visit, &ctx);
    return ctx.out;
  }

  const int words = (n + 63) >> 6;
  std::vector<std::uint64_t> bits(static_cast<std::size_t>(n) * static_cast<std::size_t>(words), 0);
  auto setb = [&](int i, int j) {
    bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
         (static_cast<unsigned>(j) >> 6)] |=
        1ull << (static_cast<unsigned>(j) & 63u);
  };
  auto has = [&](int i, int j) {
    return (bits[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
                 (static_cast<unsigned>(j) >> 6)] >>
            (static_cast<unsigned>(j) & 63u)) &
           1ull;
  };
  for (int i = 0; i < n; ++i) {
    const int begin = offsets[static_cast<std::size_t>(i)];
    const int end = offsets[static_cast<std::size_t>(i) + 1];
    for (int k = begin; k < end; ++k) {
      const int j = cols[static_cast<std::size_t>(k)];
      if (j == i || j < 0 || j >= n) {
        continue;
      }
      setb(i, j);
    }
  }

  std::vector<std::uint64_t> near;
  if (maxDepth >= 6) {
    near.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(words), 0);
    std::vector<std::uint64_t> row(static_cast<std::size_t>(words), 0);
    for (int i = 0; i < n; ++i) {
      std::fill(row.begin(), row.end(), 0);
      const int begin = offsets[static_cast<std::size_t>(i)];
      const int end = offsets[static_cast<std::size_t>(i) + 1];
      for (int k = begin; k < end; ++k) {
        const int j = cols[static_cast<std::size_t>(k)];
        if (j < 0 || j >= n) {
          continue;
        }
        for (int w = 0; w < words; ++w) {
          row[static_cast<std::size_t>(w)] |=
              bits[static_cast<std::size_t>(j) * static_cast<std::size_t>(words) +
                   static_cast<std::size_t>(w)];
        }
        row[static_cast<unsigned>(j) >> 6] |= 1ull << (static_cast<unsigned>(j) & 63u);
      }
      for (int w = 0; w < words; ++w) {
        near[static_cast<std::size_t>(i) * static_cast<std::size_t>(words) +
             static_cast<std::size_t>(w)] = row[static_cast<std::size_t>(w)];
      }
    }
  }
  // Check 2-hop bitmask directly without a local lambda to keep GCC 15 lcov
  // records consistent when the 6-ring branch is skipped on small inputs.

  std::vector<V3> image(static_cast<std::size_t>(n));
  std::vector<char> have(static_cast<std::size_t>(n), 0);
  std::vector<int> lvl(static_cast<std::size_t>(n), -1);
  std::vector<int> touched;
  std::vector<std::vector<int>> arms(static_cast<std::size_t>(n));
  std::vector<int> L1, L2, L3;
  std::vector<std::vector<int>> by(static_cast<std::size_t>(n));
  std::vector<int> used;
  Acc acc;
#ifdef SEAMS_COVERAGE_AVX512
  const bool use_avx = seams::cpu::simdKernelsAllowed() && seams::cpu::features().avx512f;
#endif

  auto at = [&](int src, int v) -> V3 {
    if (!have[static_cast<std::size_t>(v)]) {
      const auto &p = yCloud.pts[static_cast<std::size_t>(v)];
      const auto dr = gen::relDistFromPoint(box, yCloud, src, p.x, p.y, p.z);
      image[static_cast<std::size_t>(v)] = {-dr[0], -dr[1], -dr[2]};
      have[static_cast<std::size_t>(v)] = 1;
    }
    return image[static_cast<std::size_t>(v)];
  };

  for (int src = 0; src < n; ++src) {
    for (int v : touched) {
      lvl[static_cast<std::size_t>(v)] = -1;
      have[static_cast<std::size_t>(v)] = 0;
    }
    touched.clear();
    lvl[static_cast<std::size_t>(src)] = 0;
    touched.push_back(src);
    for (std::size_t qi = 0; qi < touched.size(); ++qi) {
      const int u = touched[qi];
      if (lvl[static_cast<std::size_t>(u)] == 3) {
        continue;
      }
      const int ub = offsets[static_cast<std::size_t>(u)];
      const int ue = offsets[static_cast<std::size_t>(u) + 1];
      for (int k = ub; k < ue; ++k) {
        const int w = cols[static_cast<std::size_t>(k)];
        if (w < 0 || w >= n) {
          continue;
        }
        if (lvl[static_cast<std::size_t>(w)] < 0) {
          lvl[static_cast<std::size_t>(w)] = lvl[static_cast<std::size_t>(u)] + 1;
          touched.push_back(w);
        }
      }
    }
    for (int v : touched) {
      if (v < src) {
        lvl[static_cast<std::size_t>(v)] = -1;
      }
    }
    L1.clear();
    L2.clear();
    L3.clear();
    for (int v : touched) {
      const int d = lvl[static_cast<std::size_t>(v)];
      if (d == 1) {
        L1.push_back(v);
      } else if (d == 2) {
        L2.push_back(v);
      } else if (d == 3 && maxDepth >= 6) {
        L3.push_back(v);
      }
    }
    std::sort(L1.begin(), L1.end());
    std::sort(L2.begin(), L2.end());
    std::sort(L3.begin(), L3.end());
    const auto &src_pt = yCloud.pts[static_cast<std::size_t>(src)];
    const V3 origin = {src_pt.x, src_pt.y, src_pt.z};

    if (maxDepth >= 3) {
      for (std::size_t i = 0; i < L1.size(); ++i) {
        const int a = L1[i];
        for (std::size_t j = i + 1; j < L1.size(); ++j) {
          const int b = L1[j];
          if (!has(a, b)) {
            continue;
          }
          const V3 ring[3] = {{0, 0, 0}, at(src, a), at(src, b)};
          add_ring(acc, ring, 3, origin);
          ++acc.n3;
        }
      }
    }
    if (maxDepth >= 4) {
      for (int b : L2) {
        auto &ar = arms[static_cast<std::size_t>(b)];
        ar.clear();
        for (int a : L1) {
          if (has(a, b)) {
            ar.push_back(a);
          }
        }
      }
      for (int b : L2) {
        auto &ar = arms[static_cast<std::size_t>(b)];
        const V3 B = at(src, b);
        for (std::size_t i = 0; i < ar.size(); ++i) {
          for (std::size_t j = i + 1; j < ar.size(); ++j) {
            const int a = ar[i];
            const int c = ar[j];
            if (has(a, c)) {
              continue;
            }
            const V3 ring[4] = {{0, 0, 0}, at(src, a), B, at(src, c)};
            add_ring(acc, ring, 4, origin);
            ++acc.n4;
          }
        }
      }
    }
    if (maxDepth >= 5) {
      for (int a : L1) {
        (void)at(src, a);
      }
      for (int b : L2) {
        (void)at(src, b);
      }
#ifdef SEAMS_COVERAGE_AVX512
      if (use_avx) {
        add_source_pentagons_avx(acc, L2, arms, image, bits.data(), words);
      } else
#endif
      {
        add_source_pentagons_scalar(acc, L2, arms, image, bits.data(), words);
      }
    }
    if (maxDepth >= 6 && !L3.empty()) {
      for (int p : L3) {
        struct Arm {
          int a;
          int b;
        };
        std::vector<Arm> ap;
        for (int b : L2) {
          if (!has(b, p)) {
            continue;
          }
          for (int a : arms[static_cast<std::size_t>(b)]) {
            ap.push_back({a, b});
          }
        }
        used.clear();
        for (const Arm arm : ap) {
          auto &bucket = by[static_cast<std::size_t>(arm.b)];
          if (bucket.empty()) {
            used.push_back(arm.b);
          }
          bucket.push_back(arm.a);
        }
        const V3 P = at(src, p);
        for (std::size_t i = 0; i < used.size(); ++i) {
          const int b = used[i];
          for (std::size_t j = i + 1; j < used.size(); ++j) {
            const int b2 = used[j];
            if (has(b, b2)) {
              continue;
            }
            for (int a : by[static_cast<std::size_t>(b)]) {
              if ((near[static_cast<std::size_t>(a) * static_cast<std::size_t>(words) +
                        (static_cast<unsigned>(b2) >> 6)] >>
                   (static_cast<unsigned>(b2) & 63u)) &
                  1ull) {
                continue;
              }
              for (int a2 : by[static_cast<std::size_t>(b2)]) {
                if (a == a2 || has(a, a2) ||
                    ((near[static_cast<std::size_t>(b) * static_cast<std::size_t>(words) +
                           (static_cast<unsigned>(a2) >> 6)] >>
                      (static_cast<unsigned>(a2) & 63u)) &
                     1ull)) {
                  continue;
                }
                const V3 ring[6] = {{0, 0, 0}, at(src, a), at(src, b), P, at(src, b2), at(src, a2)};
                add_ring(acc, ring, 6, origin);
                ++acc.n6;
              }
            }
          }
        }
        for (int b : used) {
          by[static_cast<std::size_t>(b)].clear();
        }
      }
    }
    for (int b : L2) {
      arms[static_cast<std::size_t>(b)].clear();
    }
  }

  topoparam::PrimitiveRingCoverage out;
  out.xy = acc.xy;
  out.xz = acc.xz;
  out.yz = acc.yz;
  for (int slot = 0; slot < 4; ++slot) {
    out.by_size[slot][0] = acc.sxy[slot];
    out.by_size[slot][1] = acc.sxz[slot];
    out.by_size[slot][2] = acc.syz[slot];
  }
  out.n3 = acc.n3;
  out.n4 = acc.n4;
  out.n5 = acc.n5;
  out.n6 = acc.n6;
  return out;
}

std::vector<double> topoparam::calcCoverageArea(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff, int maxDepth,
    double sheetArea, std::size_t storedRingLimit) {
  if (!(sheetArea > 0.0) || !std::isfinite(sheetArea)) {
    throw std::invalid_argument("coverage sheet area must be positive");
  }
  if (maxDepth < 3 || maxDepth > 12) {
    throw std::invalid_argument("coverage depth must be from 3 to 12");
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    throw std::invalid_argument("coverage cutoff must be positive");
  }
  std::vector<int> offsets;
  std::vector<int> cols;
  if (!nneigh::orthoFullCsr(yCloud, nullptr, cutoff, offsets, cols, false)) {
    throw std::invalid_argument("coverage needs a periodic box");
  }
  const int maxDeg = max_degree(offsets);
  // The stored ring list is what projAreaSingleRing sums, so a frame whose
  // rings fit keeps that sum bit for bit. Past the stored limit the three
  // areas are summed while the rings are counted. The packed size counter
  // walks every candidate, so the decision uses the shell census instead.
  if (maxDeg > kDenseDegree && maxDepth <= 6) {
    const int n = static_cast<int>(offsets.size()) - 1;
    std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      const int a = offsets[static_cast<std::size_t>(i)];
      const int b = offsets[static_cast<std::size_t>(i) + 1];
      auto &row = rows[static_cast<std::size_t>(i)];
      row.reserve(static_cast<std::size_t>(std::max(b - a, 0)) + 1);
      row.push_back(i);
      if (a >= 0 && b >= a && b <= static_cast<int>(cols.size())) {
        row.insert(row.end(), cols.begin() + a, cols.begin() + b);
      }
    }
    std::size_t total = 0;
    bool over = false;
    try {
      const std::vector<int> hist = primitive::ringCensusCounts(rows, maxDepth);
      for (int count : hist) {
        if (count < 0) {
          over = true;
          break;
        }
        total += static_cast<std::size_t>(count);
      }
    } catch (const std::overflow_error &) {
      over = true;
    }
    if (over || total > storedRingLimit) {
      const PrimitiveRingCoverage sum = primitiveRingCoverage(yCloud, offsets, cols, maxDepth);
      const double scale = 100.0 / sheetArea;
      return {sum.xy * scale, sum.xz * scale, sum.yz * scale};
    }
  }
  const auto rings = primitive::ringNetwork(offsets, cols, maxDepth);
  return calcCoverageArea(yCloud, rings, sheetArea);
}
