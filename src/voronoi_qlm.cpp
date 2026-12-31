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
#include <site_tree.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstddef>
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
#include <utility>
#include <vector>

namespace {

using seams::sites::dot;
using seams::sites::floorInt;
using seams::sites::minus;
using seams::sites::SiteTree;
using seams::sites::Vec3;

// A buffer that lives with the thread, moved onto the stack for the call so
// the site loop addresses it like any other local.
template <typename T>
struct TlsSlot {
  T &slot;
  T buf;
  explicit TlsSlot(T &from) : slot(from), buf(std::move(from)) {}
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
// The list of neighbours reaches this many spacings of the sites, which
// closes nearly every cell away from a surface.
constexpr double kSeedSpacings = 2.3;
// A caller's radius is taken up to this many times that one.
constexpr double kWidestSeed = 1.5;
// A box counts as filled when at least this share of its bins, cut for this
// many sites each, holds a site.
constexpr double kFilledShare = 0.9;
constexpr double kSitesPerBin = 5.0;
// Sites farther from the box, in periods, are in no bin. The tree refuses them.
constexpr double kMostPeriods = 1e9;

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

Vec3 cross(const Vec3 &a, const Vec3 &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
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
};

template <typename Vertices, typename GetPoint>
double measureFace(const Vertices &face, GetPoint point, std::vector<Vec3> *output) {
  const auto &origin = point(face.front());
  Vec3 areaVector{};
  for (std::size_t k = 2; k < face.size(); ++k) {
    const auto triangle =
        cross(minus(point(face[k - 1]), origin), minus(point(face[k]), origin));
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

  // Visits the corners, each once for every face that meets there.
  template <typename Visit> void corners(const Visit &visit) const {
    for (std::size_t f = 0; f < active; ++f) {
      for (const Vec3 &corner : faces[f].vertices) {
        visit(corner);
      }
    }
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
      const auto delta = minus(point, other.xyz);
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
      const auto u = minus(cap.front().xyz, centre);
      const auto v = cross(normal, u);
      for (auto &corner : cap) {
        const auto delta = minus(corner.xyz, centre);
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
    for (int i = 0; i < 8; ++i) {
      auto &vertex = v[i];
      x[i] = (i & 1) != 0 ? hx : -hx;
      y[i] = (i & 2) != 0 ? hy : -hy;
      z[i] = (i & 4) != 0 ? hz : -hz;
      deg[i] = 3;
      for (int slot = 0; slot < 3; ++slot) {
        vertex.to[slot] = kCubeTo[i][slot];
        vertex.bk[slot] = kCubeBack[i][slot];
        vertex.face[slot] = kBoxFace;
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

  // Visits the corners.
  template <typename Visit> void corners(const Visit &visit) const {
    for (int i = 0; i < nv; ++i) {
      if (deg[i] >= 3) {
        visit(Vec3{x[i], y[i], z[i]});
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
    useFallback = false;
    edgeLive = true;
    edge.reset(hx, hy, hz);
  }

  void loadCube() {
    const double hx = half[0];
    const double hy = half[1];
    const double hz = half[2];
    radiusSq = hx * hx + hy * hy + hz * hz;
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
      faces[2 * axis].generator = noIndex;
      faces[2 * axis].vertices.assign({v, u | v, u, 0});
      faces[2 * axis + 1].generator = noIndex;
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

  // False once the coordinate clipper owns the cell.
  bool applyOne(const std::vector<Vec3> &displacements, double distanceSq,
                std::size_t generator) {
    if (hull.misses(displacements[generator], distanceSq)) {
      return true;
    }
    const int status = cut(displacements[generator], 0.5 * distanceSq, generator);
    if (status < 0) {
      useFallback = true;
      fallback.reset(half[0], half[1], half[2]);
      fallback.clip(displacements, 0);
      return false;
    }
    if (status > 0) {
      refreshHull();
    }
    return true;
  }

  void clip(const std::vector<Vec3> &displacements, std::size_t first = 0) {
    if (useFallback) {
      fallback.reset(half[0], half[1], half[2]);
      fallback.clip(displacements);
      return;
    }
    if (edgeLive) {
      const int built = edge.clip(displacements, first);
      if (built == 0) {
        return;
      }
      if (built > 0 && adopt(edge)) {
        edgeLive = false;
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
      first = 0;
    }
    order.clear();
    order.reserve(displacements.size() - first);
    for (std::size_t i = first; i < displacements.size(); ++i) {
      order.emplace_back(dot(displacements[i], displacements[i]), i);
    }
    std::sort(order.begin(), order.end());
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

  // Visits the corners, a corner more than once where the coordinate clipper
  // holds the cell.
  template <typename Visit> void corners(const Visit &visit) const {
    if (useFallback) {
      fallback.corners(visit);
    } else if (edgeLive) {
      edge.corners(visit);
    } else {
      for (const std::size_t vertex : live) {
        visit(points[vertex]);
      }
    }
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
  bool edgeLive = false;
  bool useFallback = false;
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

// A periodic frame and the rounding of the displacements in it.
struct Frame {
  gen::FracBox box;
  linkcell::Cell cell; // the vectors of the box
  const std::vector<double> &xyz;
  Vec3 inverse; // of the edges lx, ly and lz
  double slack; // rounding of a displacement

  [[nodiscard]] std::size_t sites() const { return xyz.size() / 3; }

  // From the image of a neighbour that a shift names to a site.
  [[nodiscard]] Vec3 apart(std::size_t site, int neighbour,
                           const std::array<int, 3> &shift) const {
    const std::size_t other = 3 * static_cast<std::size_t>(neighbour);
    Vec3 delta{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
      delta[axis] = xyz[3 * site + axis] - xyz[other + axis] -
                    shift[0] * cell.a[axis] - shift[1] * cell.b[axis] -
                    shift[2] * cell.c[axis];
    }
    return delta;
  }

  // The shift that names the image with this displacement to a site.
  [[nodiscard]] std::array<int, 3> shiftOf(std::size_t site, int neighbour,
                                           const Vec3 &delta) const {
    const double *here = xyz.data() + 3 * site;
    const double *there = xyz.data() + 3 * static_cast<std::size_t>(neighbour);
    const int third =
        floorInt((here[2] - there[2] - delta[2]) * inverse[2] + 0.5);
    const int second = floorInt(
        (here[1] - there[1] - delta[1] - third * box.yz) * inverse[1] + 0.5);
    const int first = floorInt(
        (here[0] - there[0] - delta[0] - third * box.xz - second * box.xy) *
            inverse[0] +
        0.5);
    return {first, second, third};
  }
};

// The planes halfway between a site and images of its neighbours, each as the
// displacement from the image to the site.
struct Planes {
  std::vector<Vec3> disp;
  std::vector<int> who;
  // The first `bare` planes come from a list with one image of each neighbour,
  // which leaves out the shifts.
  std::vector<std::array<int, 3>> shifts;
  std::size_t bare = 0;
  bool strict = false; // refuses a neighbour in the place of the site

  void clear() {
    disp.clear();
    who.clear();
    shifts.clear();
    bare = 0;
  }

  // Leaves out a neighbour in the place of the site.
  void add(int neighbour, const Vec3 &apart) {
    if (!coincide(apart)) {
      disp.push_back(apart);
      who.push_back(neighbour);
    }
  }
  void add(int neighbour, const Vec3 &apart, const std::array<int, 3> &shift) {
    if (!coincide(apart)) {
      disp.push_back(apart);
      who.push_back(neighbour);
      shifts.push_back(shift);
    }
  }

  [[nodiscard]] std::array<int, 3> shiftOf(const Frame &frame, std::size_t site,
                                           std::size_t plane) const {
    return plane < bare ? frame.shiftOf(site, who[plane], disp[plane])
                        : shifts[plane - bare];
  }

  [[nodiscard]] bool hold(const Frame &frame, std::size_t site, int neighbour,
                          const std::array<int, 3> &shift) const {
    for (std::size_t plane = 0; plane < who.size(); ++plane) {
      if (who[plane] == neighbour && shiftOf(frame, site, plane) == shift) {
        return true;
      }
    }
    return false;
  }

private:
  [[nodiscard]] bool coincide(const Vec3 &apart) const {
    if (apart[0] != 0.0 || apart[1] != 0.0 || apart[2] != 0.0) {
      return false;
    }
    if (strict) {
      throw std::invalid_argument(
          "Voronoi sites coincide under periodic boundaries");
    }
    return true;
  }
};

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
[[gnu::noinline]] void appendBoxRow(const Frame &frame, const int *cols,
                                    int begin, int end, std::size_t site,
                                    Planes &planes) {
  const double *xyz = frame.xyz.data();
  const double xi = xyz[3 * site];
  const double yi = xyz[3 * site + 1];
  const double zi = xyz[3 * site + 2];
  const double lx = frame.box.lx;
  const double ly = frame.box.ly;
  const double lz = frame.box.lz;
  const double hx = 0.5 * lx;
  const double hy = 0.5 * ly;
  const double hz = 0.5 * lz;
  const int count = end - begin;
  int done = 0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
  const seams::cpu::Features &cpu = seams::cpu::features();
  if (count >= 8 && cpu.avx512f && cpu.avx512dq &&
      seams::cpu::simdKernelsAllowed()) {
    // A neighbour row fits in this buffer. A longer row is wrapped in pieces.
    constexpr int kChunk = 64;
    alignas(64) double dxs[kChunk];
    alignas(64) double dys[kChunk];
    alignas(64) double dzs[kChunk];
    while (done + 8 <= count) {
      const int chunk = std::min(kChunk, count - done);
      const int wrapped =
          wrapBox8(xyz, cols + begin + done, chunk - (chunk % 8), xi, yi, zi,
                   lx, ly, lz, dxs, dys, dzs);
      for (int lane = 0; lane < wrapped; ++lane) {
        planes.add(cols[begin + done + lane],
                   {dxs[lane], dys[lane], dzs[lane]});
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
    planes.add(neighbour, {dx, dy, dz});
  }
}

// A value that the first thread to ask for it makes while the others go on.
template <typename T> class MadeOnce {
public:
  // The value, or nullptr while another thread makes it.
  template <typename Make> const T *get(const Make &make) {
    const T *ready = ready_.load(std::memory_order_acquire);
    if (ready != nullptr ||
        claimed_.exchange(true, std::memory_order_relaxed)) {
      return ready;
    }
    value_ = std::make_unique<const T>(make());
    ready_.store(value_.get(), std::memory_order_release);
    return value_.get();
  }

private:
  std::atomic<const T *> ready_{nullptr};
  std::atomic<bool> claimed_{false};
  std::unique_ptr<const T> value_;
};

// The sites in their tree, and what cuts a cell whatever its neighbours are.
struct FarSites {
  SiteTree tree;
  double covering; // no point is farther from an image of a site
  // The images of a site itself between which the lattice's own cell lies.
  std::array<std::array<int, 3>, 14> own{};
};

FarSites farSitesOf(const Frame &frame) {
  const auto lattice = seams::sites::latticeOf(frame.box);
  FarSites far{SiteTree(frame.box, lattice, frame.xyz), lattice.covering, {}};
  for (std::size_t n = 0; n < far.own.size(); ++n) {
    for (std::size_t k = 0; k < 3; ++k) {
      const auto times = static_cast<int>(lattice.faces[n / 2].times[k]);
      far.own[n][k] = n % 2 == 0 ? times : -times;
    }
  }
  return far;
}

// The share of filled bins in a box cut into about one bin for every five
// sites. A liquid or a crystal fills nearly all of them.
double filledShare(const Frame &frame) {
  const gen::FracBox &box = frame.box;
  const std::array<double, 3> widths{box.wx, box.wy, box.wz};
  std::array<std::size_t, 3> axes{0, 1, 2};
  std::sort(axes.begin(), axes.end(), [&](std::size_t a, std::size_t b) {
    return widths[a] < widths[b];
  });
  // The narrowest axis comes first, because it may have to stay whole.
  double left =
      std::max(1.0, static_cast<double>(frame.sites()) / kSitesPerBin);
  std::array<int, 3> bins{};
  const auto divide = [&](std::size_t axis, double edge) {
    bins[axis] =
        static_cast<int>(std::min(std::max(1.0, widths[axis] / edge), left));
    left /= bins[axis];
  };
  const auto [thin, middle, wide] = axes;
  divide(thin, std::cbrt(widths[thin] * widths[middle] * widths[wide] / left));
  divide(middle, std::sqrt(widths[middle] * widths[wide] / left));
  divide(wide, widths[wide] / left);

  std::vector<char> filled(static_cast<std::size_t>(bins[0]) *
                           static_cast<std::size_t>(bins[1]) *
                           static_cast<std::size_t>(bins[2]));
  for (std::size_t site = 0; site < frame.sites(); ++site) {
    const double *at = frame.xyz.data() + 3 * site;
    Vec3 share{};
    share[2] = (at[2] - box.oz) * frame.inverse[2];
    share[1] = (at[1] - box.oy - share[2] * box.yz) * frame.inverse[1];
    share[0] = (at[0] - box.ox - share[1] * box.xy - share[2] * box.xz) *
               frame.inverse[0];
    std::size_t bin = 0;
    for (std::size_t axis = 0; axis < 3; ++axis) {
      if (!(std::abs(share[axis]) < kMostPeriods)) {
        return 1.0;
      }
      const double within = share[axis] - floorInt(share[axis]);
      const int number = static_cast<int>(within * bins[axis]);
      bin = bin * static_cast<std::size_t>(bins[axis]) +
            static_cast<std::size_t>(std::min(number, bins[axis] - 1));
    }
    filled[bin] = 1;
  }
  return static_cast<double>(std::count(filled.begin(), filled.end(), 1)) /
         static_cast<double>(filled.size());
}

// Cuts a cell that reaches past the list of its neighbours until no image of
// any site cuts it. The list holds every image that cuts a corner within
// sqrt(certain).
[[gnu::noinline]] void closeCell(const Frame &frame, const FarSites &far,
                                 std::size_t site, double half, double certain,
                                 IndexedCellClipper &clipper, Planes &planes,
                                 std::vector<Vec3> &looked) {
  const int self = static_cast<int>(site);
  if (clipper.hasBoxFace() || frame.sites() == 1) {
    if (half < far.covering) {
      // The cell may reach past the cube that it was cut from.
      clipper.reset(far.covering, far.covering, far.covering);
      clipper.clip(planes.disp);
    }
    const std::size_t listed = planes.disp.size();
    for (const auto &shift : far.own) {
      if (!planes.hold(frame, site, self, shift)) {
        planes.add(self, frame.apart(site, self, shift), shift);
      }
    }
    clipper.clip(planes.disp, listed);
  }
  if (frame.sites() == 1) {
    return;
  }

  const SiteTree &tree = far.tree;
  const std::size_t place = tree.place(site);
  const auto known = [&](const seams::sites::Image &image) {
    return planes.hold(frame, site, tree.site(image.place),
                       tree.shift(place, image));
  };
  looked.clear();
  for (;;) {
    // The farthest corner that has not been looked up.
    Vec3 farthest{};
    double most = certain;
    clipper.corners([&](const Vec3 &corner) {
      const double squared = dot(corner, corner);
      if (squared > most &&
          std::find(looked.begin(), looked.end(), corner) == looked.end()) {
        most = squared;
        farthest = corner;
      }
    });
    if (!(most > certain)) {
      return;
    }
    looked.push_back(farthest);
    // The clipper holds the mirror image of the cell.
    seams::sites::Image image;
    if (tree.cutting(place, {-farthest[0], -farthest[1], -farthest[2]},
                     far.covering, frame.slack, known, image)) {
      const int neighbour = tree.site(image.place);
      const auto shift = tree.shift(place, image);
      const std::size_t first = planes.disp.size();
      planes.add(neighbour, frame.apart(site, neighbour, shift), shift);
      clipper.clip(planes.disp, first);
    }
  }
}

// What one thread needs to cut cells.
struct Scratch {
  IndexedCellClipper clipper;
  Planes planes;
  std::vector<Vec3> looked;
  std::vector<MeasuredFace> faces;
  std::vector<Vec3> corners;
  std::vector<std::size_t> retained;
  std::vector<double> areas;
  std::vector<std::vector<Vec3>> vertices;
  std::vector<int> later; // sites whose cells wait for the tree
  // The images about the sites of one last box of the tree.
  seams::sites::Gathered gathered;
  std::size_t leaf = 0;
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
      !std::isfinite(candidateCutoff) || candidateCutoff < 0.0) {
    return result;
  }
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
  double maxCoordinate = std::max(
      {std::abs(frameBox.ox), std::abs(frameBox.oy), std::abs(frameBox.oz)});
  Vec3 low{xyz[0], xyz[1], xyz[2]};
  Vec3 high = low;
  for (std::size_t i = 0; i < xyz.size(); ++i) {
    if (!std::isfinite(xyz[i])) {
      throw std::invalid_argument("a coordinate is not finite");
    }
    maxCoordinate = std::max(maxCoordinate, std::abs(xyz[i]));
    low[i % 3] = std::min(low[i % 3], xyz[i]);
    high[i % 3] = std::max(high[i % 3], xyz[i]);
  }
  // One subtraction wraps a pair only when both points lie in the box.
  const bool inBox =
      !frameBox.triclinic && low[0] >= frameBox.ox &&
      high[0] <= frameBox.ox + frameBox.lx && low[1] >= frameBox.oy &&
      high[1] <= frameBox.oy + frameBox.ly && low[2] >= frameBox.oz &&
      high[2] <= frameBox.oz + frameBox.lz;
  // A point wrapped into the centred fundamental cell lies within half
  // the sum of the basis lengths of the site's nearest periodic image.
  // A bisector farther than twice that bound cannot cut the cell.
  const double maxCutoff =
      std::nextafter(frameBox.lx + std::hypot(frameBox.xy, frameBox.ly) +
                         std::hypot(frameBox.xz, frameBox.yz, frameBox.lz),
                     std::numeric_limits<double>::infinity());
  const Frame frame{frameBox,
                    nneigh::lammpsBoxToLinkcell(yCloud),
                    xyz,
                    {1.0 / frameBox.lx, 1.0 / frameBox.ly, 1.0 / frameBox.lz},
                    kPlaneComparisonUlps *
                        std::numeric_limits<double>::epsilon() *
                        (maxCoordinate + maxCutoff)};

  MadeOnce<FarSites> farSites;
  const auto makeFar = [&] { return farSitesOf(frame); };
  const double volume = std::abs(frameBox.lx * frameBox.ly * frameBox.lz);
  const double sites = static_cast<double>(result.size());
  const bool sparse = filledShare(frame) < kFilledShare;
  // How far a list reaches about sites with this spacing. A caller's radius is
  // taken unless it is shorter than that or much longer.
  const auto reachFor = [&](double spacing) {
    const double own = kSeedSpacings * spacing;
    const bool given =
        candidateCutoff > own && candidateCutoff <= kWidestSeed * own;
    return std::min(given ? candidateCutoff : own, maxCutoff);
  };
  const double cutoff = reachFor(std::cbrt(volume / sites));
  const double searchRadius =
      std::nextafter(cutoff, std::numeric_limits<double>::infinity());
  if (!std::isfinite(searchRadius * searchRadius)) {
    return result;
  }
  // Within this radius two images of one site cannot both qualify.
  const bool singleImage =
      gen::plainWrapCertifies(frameBox, maxCoordinate) &&
      maxCoordinate < frameBox.halfMin * kMaxImageIndex &&
      searchRadius < frameBox.halfMin * kOneImageSafetyFraction;
  // linkcell lists the neighbours in a filled box with one image of each in
  // reach. Few cells reach past such a list, and the first of them makes the
  // tree. In any other box the tree lists the images. Where much of the box is
  // empty, the spacing of the sites in each of its last boxes says how far.
  const bool rows = singleImage && !sparse;
  const bool team = yCloud.nop >= kMinParallelSites;
  thread_local linkcell::PairCsr nearestStore;
  TlsSlot<linkcell::PairCsr> nearestSlot(nearestStore);
  auto &nearest = nearestSlot.get();
  if (rows) {
    // The threads of the call before may still spin on the cpus that linkcell's
    // pool needs.
    seams::withTeamAsleep(team ? seams::teamWidth() : 1, [&] {
      linkcell::pairs_within_csr(xyz.data(), result.size(), frame.cell,
                                 searchRadius, nearest);
    });
  }
  const FarSites *listed = rows ? nullptr : farSites.get(makeFar);

  // Cuts the cell of a site. False when the cell needs the tree that another
  // thread makes.
  const auto cutCell = [&](std::size_t site, std::size_t worker, Scratch &own) {
    auto &planes = own.planes;
    auto &clipper = own.clipper;
    planes.clear();
    double reach = cutoff;
    if (rows) {
      const int begin = nearest.offsets[site];
      const int end = nearest.offsets[site + 1];
      if (inBox) {
        appendBoxRow(frame, nearest.cols.data(), begin, end, site, planes);
      } else {
        const double *here = xyz.data() + 3 * site;
        for (int p = begin; p < end; ++p) {
          const int neighbour = nearest.cols[static_cast<std::size_t>(p)];
          const double *there =
              xyz.data() + 3 * static_cast<std::size_t>(neighbour);
          planes.add(neighbour,
                     gen::fracDelta(frameBox, here[0], here[1], here[2],
                                    there[0], there[1], there[2]));
        }
      }
      planes.bare = planes.disp.size();
    } else if (frame.sites() > 1) {
      const SiteTree &tree = listed->tree;
      const std::size_t place = tree.place(site);
      const std::size_t leaf = tree.leaf(place);
      if (sparse) {
        reach = reachFor(tree.spacing(leaf));
      }
      const double radius = reach + 4.0 * frame.slack;
      if (own.leaf != leaf) {
        tree.gather(leaf, radius, own.gathered);
        own.leaf = leaf;
      }
      tree.near(place, radius, own.gathered,
                [&](const seams::sites::Image &image, double) {
                  const int neighbour = tree.site(image.place);
                  const auto shift = tree.shift(place, image);
                  planes.add(neighbour, frame.apart(site, neighbour, shift),
                             shift);
                });
    }
    // The list holds every image that can cut a corner this near.
    const double certain = 0.25 * reach * reach;
    const double half = sparse ? listed->covering : reach;
    clipper.reset(half, half, half);
    clipper.clip(planes.disp);
    const bool closed =
        !clipper.hasBoxFace() && clipper.radiusSquared() <= certain;
    if (!closed) {
      const FarSites *far = farSites.get(makeFar);
      if (far == nullptr) {
        return false;
      }
      closeCell(frame, *far, site, half, certain, clipper, planes, own.looked);
    }

    auto &cell = result[site];
    const auto &faces = own.faces;
    const double total = clipper.measureFaces(
        planes.disp, own.faces, own.corners, asMesh, own.areas, own.vertices);
    cell.certified = total > 0.0 && (closed || !clipper.hasBoxFace());
    if (asMesh && !cell.certified) {
      return true;
    }
    const double minimumArea =
        total * (asMesh ? kFaceAreaUlps * std::numeric_limits<double>::epsilon()
                        : kMinWeightAreaFraction);
    auto &retained = own.retained;
    retained.clear();
    for (std::size_t f = 0; f < faces.size(); ++f) {
      if (faces[f].area > minimumArea) {
        retained.push_back(f);
      }
    }
    const auto planeOf = [&](std::size_t f) {
      return static_cast<std::size_t>(faces[f].label);
    };
    if (closed && rows) {
      // linkcell's rows are in the order of the neighbours.
      std::sort(retained.begin(), retained.end(),
                [&](std::size_t a, std::size_t b) {
                  return faces[a].label < faces[b].label;
                });
    } else {
      std::sort(retained.begin(), retained.end(),
                [&](std::size_t a, std::size_t b) {
                  const std::size_t first = planeOf(a);
                  const std::size_t second = planeOf(b);
                  return planes.who[first] != planes.who[second]
                             ? planes.who[first] < planes.who[second]
                             : planes.shiftOf(frame, site, first) <
                                   planes.shiftOf(frame, site, second);
                });
    }

    if (meshes != nullptr) {
      // Each worker writes only its own pool.
      auto &pool = pools[worker];
      auto &mesh = meshes[site];
      mesh.pool = static_cast<int>(worker);
      mesh.faceBegin = static_cast<int>(pool.faceAreas.size());
      mesh.vertBegin = static_cast<int>(pool.xyz.size() / 3);
      int verts = 0;
      for (const auto f : retained) {
        const auto &mf = faces[f];
        const auto t = planeOf(f);
        const auto &d = planes.disp[t];
        // Each pyramid has height half the site separation.
        mesh.volume += mf.area * std::sqrt(dot(d, d)) / 6.0;
        mesh.surface += mf.area;
        pool.faceAreas.push_back(mf.area);
        pool.neighbours.push_back(planes.who[t]);
        const auto shift = planes.shiftOf(frame, site, t);
        pool.shifts.push_back(shift[0]);
        pool.shifts.push_back(shift[1]);
        pool.shifts.push_back(shift[2]);
        pool.counts.push_back(static_cast<int>(mf.vCount));
        if (mf.vCount > 0) {
          const double *raw =
              own.corners[static_cast<std::size_t>(mf.vBegin)].data();
          pool.xyz.insert(pool.xyz.end(), raw, raw + mf.vCount * 3);
          verts += mf.vCount;
        }
      }
      mesh.faceCount = static_cast<int>(retained.size());
      mesh.vertCount = verts;
      return true;
    }

    if (asMesh) {
      auto &shape = (*geometry)[site];
      shape.certified = true;
      shape.faces.reserve(retained.size());
      double areaSum = 0.0;
      for (const auto f : retained) {
        const auto &mf = faces[f];
        const auto t = planeOf(f);
        const auto &d = planes.disp[t];
        // Each pyramid has height half the site separation.
        shape.volume += mf.area * std::sqrt(dot(d, d)) / 6.0;
        areaSum += mf.area;
        auto &face = shape.faces.emplace_back();
        face.neighbour = planes.who[t];
        face.shift = planes.shiftOf(frame, site, t);
        face.area = mf.area;
        const auto *vPtr = own.corners.data() + mf.vBegin;
        face.vertices.assign(vPtr, vPtr + mf.vCount);
      }
      shape.surfaceArea += areaSum;
      return true;
    }

    double kept = 0.0;
    for (const auto f : retained) {
      const auto t = planeOf(f);
      cell.neighbours.push_back(planes.who[t]);
      cell.weights.push_back(faces[f].area);
      cell.displacements.push_back(planes.disp[t]);
      kept += faces[f].area;
    }
    for (double &weight : cell.weights) {
      weight /= kept;
    }
    return true;
  };

  seams::RegionErrors errors;
  // One thread does not fork a team. The serial loop keeps that call.
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (team && omp_get_max_threads() > 1)
#endif
  {
    // Capacity stays with the thread.
    thread_local Scratch scratchStore;
    TlsSlot<Scratch> scratchSlot(scratchStore);
    Scratch &own = scratchSlot.get();
    own.planes.strict = asMesh;
    own.later.clear();
    own.leaf = std::numeric_limits<std::size_t>::max();
#ifdef SEAMS_HAS_OPENMP
    const auto worker = static_cast<std::size_t>(omp_get_thread_num());
#pragma omp for schedule(guided)
#else
    const std::size_t worker = 0;
#endif
    for (int i = 0; i < yCloud.nop; ++i) {
      errors.run([&] {
        // Sites in the order of the tree share what is gathered for their box.
        const auto at = static_cast<std::size_t>(i);
        const int site = listed != nullptr ? listed->tree.site(at) : i;
        if (!cutCell(static_cast<std::size_t>(site), worker, own)) {
          own.later.push_back(site);
        }
      });
    }
    // The tree is there once every thread has left the loop.
    for (const int i : own.later) {
      errors.run([&] { cutCell(static_cast<std::size_t>(i), worker, own); });
    }
  }
  errors.rethrow();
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
