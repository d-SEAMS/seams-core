//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <voronoi_qlm.hpp>

#include <generic.hpp>
#include <neighbours.hpp>
#include <region_errors.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>

extern "C" void lc_row_set_clip_bounds(const double *lower, const double *upper);
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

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
  void reset(double size) {
    active = 6;
    radiusSq = 3.0 * size * size;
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
          position[axis] = sign * size;
          position[u] = (vertex == 0 || vertex == 3) ? -size : size;
          position[v] = (vertex < 2 ? -sign : sign) * size;
        }
      }
    }
    const double mergeTolerance =
        kIntersectionMergeUlps * std::numeric_limits<double>::epsilon() * size;
    mergeToleranceSq = mergeTolerance * mergeTolerance;
  }

  void clip(const std::vector<Vec3> &displacements) {
    order.resize(displacements.size());
    squaredDistances.resize(displacements.size());
    for (std::size_t k = 0; k < displacements.size(); ++k) {
      order[k] = k;
      squaredDistances[k] = dot(displacements[k], displacements[k]);
    }
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return std::tie(squaredDistances[a], a) < std::tie(squaredDistances[b], b);
    });
    for (const auto generator : order) {
      const double distanceSq = squaredDistances[generator];
      // All remaining bisectors lie outside the cell's enclosing sphere.
      if (distanceSq > 4.0 * radiusSq) {
        break;
      }
      if (distanceSq > 0.0) {
        cut(displacements[generator], 0.5 * distanceSq, generator);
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
  std::size_t active = 0;
  std::vector<Face> faces;
  std::vector<Vec3> clipped;
  std::vector<double> sides;
  std::vector<Corner> cap;
  std::vector<std::size_t> order;
  std::vector<double> squaredDistances;
};

// The indexed polygon mesh shares plane tests and intersections across faces.
// The coordinate clipper handles marginal vertices and their degeneracies.
class IndexedCellClipper {
public:
  void reset(double size) {
    initialSize = size;
    primed = true;
    useFallback = false;
    elongated = false;
    radiusSq = 3.0 * size * size;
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
      for (std::size_t axis = 0; axis < 3; ++axis) {
        points[corner][axis] = corner & (std::size_t{1} << axis) ? size : -size;
      }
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

  void clip(const std::vector<Vec3> &displacements, std::size_t first = 0) {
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
      if (elongated && hull.misses(displacements[generator], distanceSq)) {
        continue;
      }
      const int status = cut(displacements[generator], 0.5 * distanceSq, generator);
      if (status < 0) {
        useFallback = true;
        fallback.reset(initialSize);
        fallback.clip(displacements);
        return;
      }
      if (status > 0 && (elongated || ++cutsSinceHull == 8)) {
        cutsSinceHull = 0;
        refreshHull();
        const double ex = hull.upper[0] - hull.lower[0];
        const double ey = hull.upper[1] - hull.lower[1];
        const double ez = hull.upper[2] - hull.lower[2];
        const double big = std::max(ex, std::max(ey, ez));
        const double small = std::min(ex, std::min(ey, ez));
        elongated = small > 0.0 && big > 2.5 * small;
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
    return useFallback ? fallback.radiusSquared() : radiusSq;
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

  template <typename Visit>
  void generators(Visit visitor) const {
    if (useFallback) {
      fallback.generators(visitor);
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
    for (auto edge = firstCrossing[outside]; edge != noIndex; edge = crossings[edge].next) {
      if (crossings[edge].inside == inside) {
        return crossings[edge].vertex;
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
  bool useFallback = false;
  bool primed = false;
  bool elongated = false;
  int cutsSinceHull = 0;
  double initialSize = 0.0;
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

std::vector<chill::VoronoiWeights> voronoiFacets(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, std::vector<chill::VoronoiCell> *geometry) {
  std::vector<chill::VoronoiWeights> result(static_cast<std::size_t>(yCloud.nop));
  const auto frameBox = gen::makeFracBox(yCloud);
  if (result.empty() || !frameBox.ok ||
      !std::isfinite(candidateCutoff) || candidateCutoff <= 0.0) {
    return result;
  }
  const auto box = nneigh::lammpsBoxToLinkcell(yCloud.box, yCloud.boxLow);
  std::vector<double> xyz;
  xyz.reserve(3 * result.size());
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
  // An axis whose particles occupy a thin slice of the periodic box is closed
  // by a periodic image, not by another particle in the empty direction.
  const double edge[3] = {frameBox.lx, frameBox.ly, frameBox.lz};
  int vacuumMask = 0;
  for (int axis = 0; axis < 3; ++axis) {
    const double span = cloudMax[axis] - cloudMin[axis];
    if (edge[axis] > 0.0 && span + 2.0 < 0.5 * edge[axis]) {
      vacuumMask |= 1 << axis;
    }
  }
  const bool wrapSafe = gen::plainWrapCertifies(frameBox, maxCoordinate) &&
                        maxCoordinate < frameBox.halfMin * kMaxImageIndex;
  linkcell::PairCsr nearest;
  std::unique_ptr<linkcell::RowGrid> retryGrid;
  std::vector<RetryHint> hints(result.size());
  std::vector<std::size_t> offsets(result.size() + 1);
  std::vector<std::size_t> order;

  // A point wrapped into the centred fundamental cell lies within half
  // the sum of the basis lengths of the site's nearest periodic image.
  // A bisector farther than twice that bound cannot cut the cell.
  const double maxCutoff = std::nextafter(
      frameBox.lx + std::hypot(frameBox.xy, frameBox.ly) +
          std::hypot(frameBox.xz, frameBox.yz, frameBox.lz),
      std::numeric_limits<double>::infinity());
  const double imagePadding = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                              (maxCoordinate + maxCutoff);
  const double maxRowRadius =
      std::nextafter(maxCutoff, std::numeric_limits<double>::infinity()) + imagePadding;
  struct NeighSnap {
    std::vector<Vec3> disp;
    std::vector<int> who;
    std::vector<std::array<int, 3>> shifts;
  };
  std::vector<std::unique_ptr<IndexedCellClipper>> held(result.size());
  std::vector<NeighSnap> snaps(result.size());
  double retryGridRadius = 0.0;
  // The caller cutoff is only the first radius. A start near one neighbour
  // shell reaches a certifiable cell in one pass instead of several.
  const double naturalSeed = 2.3 * std::cbrt(std::abs(frameBox.lx * frameBox.ly * frameBox.lz) /
                                             static_cast<double>(result.size()));
  double cutoff = std::min(maxCutoff, std::max(candidateCutoff, naturalSeed));
  bool retry = false;
  for (;;) {
    const double searchRadius = std::nextafter(cutoff, std::numeric_limits<double>::infinity());
    if (!std::isfinite(searchRadius * searchRadius)) {
      break;
    }
    // Inside this ball two images of one site cannot both qualify.
    const double rowRadius = searchRadius + imagePadding;
    const bool canQueryRows = wrapSafe && retry && searchRadius < frameBox.halfMin * kMaxImageIndex;
    if (canQueryRows && retryGridRadius < rowRadius) {
      const double meanSpacing = std::cbrt(frameBox.lx) * std::cbrt(frameBox.ly) *
                                 std::cbrt(frameBox.lz) / std::cbrt(result.size());
      linkcell::RowQuery query;
      query.cell_hint = std::max(meanSpacing, 0.5 * cutoff);
      query.closed = true;
      // Very thin boxes can exceed LinkCell's image limit at the covering
      // radius. A grid bounded by the current pass still serves its rows.
      const double preferredRadius = retryGrid ? rowRadius : maxRowRadius;
      for (const double limit : {preferredRadius, rowRadius}) {
        query.cutoff = limit;
        try {
          retryGrid = std::make_unique<linkcell::RowGrid>(xyz.data(), result.size(), box, query);
          retryGridRadius = limit;
          break;
        } catch (const linkcell::Error &error) {
          if (error.status() != LC_STATUS_TOO_MANY_IMAGES &&
              error.status() != LC_STATUS_TOO_MANY_CELLS &&
              error.status() != LC_STATUS_OVERFLOW) {
            throw;
          }
          if (limit == rowRadius) {
            break;
          }
        }
      }
    }
    const bool queryRows = canQueryRows && retryGridRadius >= rowRadius;
    const bool singleImage = !queryRows && wrapSafe &&
                             searchRadius < frameBox.halfMin * kOneImageSafetyFraction;
    std::vector<linkcell::ShiftedPair> pairs;
    if (singleImage) {
      linkcell::pairs_within_csr(xyz.data(), result.size(), box, searchRadius, nearest);
    } else if (!queryRows) {
      pairs = linkcell::pairs_within(xyz.data(), result.size(), box, searchRadius);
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
#pragma omp parallel if (yCloud.nop >= kMinParallelSites) reduction(+ : pending)
    {
      std::vector<Vec3> disp;
      std::vector<std::size_t> retained;
      std::vector<int> who;
      std::vector<std::array<int, 3>> shifts;
      std::vector<std::vector<Vec3>> vertices;
      std::vector<double> areas;
      IndexedCellClipper localClip;
#pragma omp for schedule(guided)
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
          const double rowCutoff = queryRows && cutoff < maxCutoff && hint.nextCutoff > 0.0
                                       ? hint.nextCutoff
                                       : cutoff;
          const double rowCutoffSq = rowCutoff * rowCutoff;
          const double rowSearch = std::nextafter(rowCutoff, std::numeric_limits<double>::infinity());
          const double rowSearchSq = rowSearch * rowSearch;
          const bool cont = owned && clipper.canContinue() && hint.searchedSq > 0.0 &&
                            !snap.disp.empty();
          const std::size_t firstNew = cont ? snap.disp.size() : 0;
          if (cont) {
            disp.swap(snap.disp);
            who.swap(snap.who);
            shifts.swap(snap.shifts);
          } else {
            disp.clear();
            who.clear();
            shifts.clear();
          }
          const auto append = [&](int neighbour, const Vec3 &delta, const std::array<int, 3> &shift) {
            if (delta == Vec3{}) {
              if (geometry != nullptr) {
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
          const auto latticeShift = [&](std::size_t t) {
            if (!singleImage) {
              return shifts[t];
            }
            const auto j = 3 * static_cast<std::size_t>(who[t]);
            const auto i0 = 3 * site;
            const auto &d = disp[t];
            const double z = std::round((xyz[i0 + 2] - xyz[j + 2] - d[2]) / frameBox.lz);
            const double y = std::round((xyz[i0 + 1] - xyz[j + 1] - d[1] - z * frameBox.yz) /
                                        frameBox.ly);
            const double x = std::round((xyz[i0] - xyz[j] - d[0] - z * frameBox.xz -
                                        y * frameBox.xy) / frameBox.lx);
            return std::array{static_cast<int>(x), static_cast<int>(y), static_cast<int>(z)};
          };
          struct ClipRejectGuard {
            bool armed = false;
            explicit ClipRejectGuard(const SearchBounds &hull) {
              double lower[3];
              double upper[3];
              for (int axis = 0; axis < 3; ++axis) {
                const double span = std::max(
                    1.0, std::abs(hull.upper[static_cast<std::size_t>(axis)]) +
                             std::abs(hull.lower[static_cast<std::size_t>(axis)]));
                const double pad = 0.05 + 1e-6 * span;
                lower[axis] = hull.lower[static_cast<std::size_t>(axis)] - pad;
                upper[axis] = hull.upper[static_cast<std::size_t>(axis)] + pad;
              }
              lc_row_set_clip_bounds(lower, upper);
              armed = true;
            }
            ~ClipRejectGuard() {
              if (armed) {
                lc_row_set_clip_bounds(nullptr, nullptr);
              }
            }
            ClipRejectGuard(const ClipRejectGuard &) = delete;
            ClipRejectGuard &operator=(const ClipRejectGuard &) = delete;
          };
          std::unique_ptr<ClipRejectGuard> rejectBins;
          if (cont && clipper.selectiveReject()) {
            rejectBins = std::make_unique<ClipRejectGuard>(clipper.bounds());
          }
          if (queryRows) {
            if (!cont) {
              for (const auto &plane : hint.active) {
                append(plane.neighbour, plane.displacement, plane.shift);
              }
            }
            const double lowerSq = cont ? hint.searchedSq : hint.priorCutoffSq;
            const double inner = std::sqrt(lowerSq) - imagePadding;
            const double outer = rowSearch + imagePadding;
            const auto consider = [&](const linkcell::Row &row) {
              const int neighbour = static_cast<int>(row.j);
              const auto &shift = row.shift;
              const auto delta = shiftedDelta(neighbour, shift);
              const auto squared = dot(delta, delta);
              if (squared > lowerSq && squared <= rowSearchSq &&
                  (hint.active.empty() || !hint.bounds.misses(delta, squared))) {
                append(neighbour, delta, shift);
              }
            };
            // The linked-cell grid folds coordinates before measuring
            // distances. Round the interval outward before applying the
            // exact shifted-coordinate filter in the visitor.
            // The full row uses the stencil tabulated when the grid was
            // built. A narrower query rebuilds that stencil per site.
            if (outer + 1e-12 >= retryGridRadius) {
              retryGrid->for_point(site, false, consider);
            } else if (inner > 0.0) {
              retryGrid->for_point_shell(site, inner * inner, outer, false, consider);
            } else {
              retryGrid->for_point_within(site, outer, false, consider);
            }
          } else if (singleImage) {
            for (int p = nearest.offsets[site]; p < nearest.offsets[site + 1]; ++p) {
              const int neighbour = nearest.cols[static_cast<std::size_t>(p)];
              const auto other = 3 * static_cast<std::size_t>(neighbour);
              const auto delta = gen::fracDelta(frameBox, xyz[3 * site], xyz[3 * site + 1],
                                               xyz[3 * site + 2], xyz[other], xyz[other + 1],
                                               xyz[other + 2]);
              if (cont && dot(delta, delta) <= hint.searchedSq) {
                continue;
              }
              append(neighbour, delta, {});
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
          if (vacuumMask != 0) {
            // The closing plane is an image of a neighbour already in hand.
            // A cube the size of this cutoff cannot reach that image.
            hint.widen = true;
            const std::size_t baseCount = disp.size();
            for (std::size_t t = firstNew; t < baseCount; ++t) {
              const auto baseShift = latticeShift(t);
              for (int axis = 0; axis < 3; ++axis) {
                if ((vacuumMask & (1 << axis)) == 0 ||
                    baseShift[static_cast<std::size_t>(axis)] != 0) {
                  continue;
                }
                for (int step : {-1, 1}) {
                  auto image = baseShift;
                  image[static_cast<std::size_t>(axis)] += step;
                  const auto extra = shiftedDelta(who[t], image);
                  const double extraSq = dot(extra, extra);
                  // The row query returns one image. The copy across the
                  // empty axis is a second shift of the same neighbour.
                  if (extraSq > rowSearchSq && extraSq < 4.0 * maxCutoff * maxCutoff) {
                    append(who[t], extra, image);
                  }
                }
              }
            }
          }
          if (!cont) {
            // A cell that closes inside this cutoff keeps the cube. One that
            // still shows a cube face is rebuilt on a cube that can hold it.
            clipper.reset(hint.widen ? maxCutoff : rowCutoff);
          }
          clipper.clip(disp, firstNew);
          const double radiusSq = clipper.radiusSquared();
          const bool bounded = radiusSq <= 0.25 * rowCutoffSq;
          // A surviving cube face would put a vertex at least one cutoff
          // away. Only a closed outer cell bounds all remaining bisectors.
          const bool outerCell = radiusSq < rowCutoffSq *
              (1.0 - kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
          hint.nextCutoff = std::max(rowSearch, rowCutoff * kRadiusGrowthFactor);
          hint.priorCutoffSq = 0.0;
          hint.searchedSq = bounded ? 0.0 : rowSearchSq;
          hint.active.clear();
          // Round cells rebuild on the cutoff cube, as before. A flat cell keeps
          // its mesh, or moves to a cube large enough once a cube face remains.
          const bool flat = clipper.selectiveReject();
          const bool keepCell = !bounded && flat && (outerCell || hint.widen);
          if (!bounded && flat && !keepCell) {
            hint.widen = true;
            hint.searchedSq = 0.0;
          }
          if (shifts.size() != disp.size() && (keepCell || !singleImage)) {
            const auto known = shifts.size();
            shifts.resize(disp.size());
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
          if (!bounded && outerCell) {
            const double sufficient = std::nextafter(2.0 * std::sqrt(radiusSq),
                                                    std::numeric_limits<double>::infinity());
            hint.nextCutoff = std::max(rowSearch, std::min(hint.nextCutoff, sufficient));
            hint.priorCutoffSq = rowCutoffSq *
                (1.0 - kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
            hint.bounds = clipper.bounds();
            clipper.generators([&](std::size_t t) {
              if (dot(disp[t], disp[t]) <= hint.priorCutoffSq) {
                hint.active.push_back({disp[t], who[t], latticeShift(t)});
              }
            });
            if (hint.active.empty()) {
              hint.priorCutoffSq = 0.0;
            }
          }
          if (!bounded && geometry != nullptr) {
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
          areas.resize(disp.size());
          if (geometry != nullptr) {
            vertices.resize(disp.size());
          }
          const double total = clipper.measure(areas, geometry == nullptr ? nullptr : &vertices);
          cell.neighbours.clear();
          cell.weights.clear();
          cell.displacements.clear();
          // Outside the search radius no bisector can reach these vertices.
          cell.certified = total > 0.0 && bounded;
          pending += !cell.certified;
          const double minimumArea = total * (geometry != nullptr
              ? kFaceAreaUlps * std::numeric_limits<double>::epsilon()
              : kMinWeightAreaFraction);
          retained.clear();
          for (std::size_t t = 0; t < areas.size(); ++t) {
            if (areas[t] > minimumArea) {
              retained.push_back(t);
            }
          }
          // Grid rows arrive in bin order. Order only the surviving faces.
          if (queryRows) {
            std::sort(retained.begin(), retained.end(), [&](auto a, auto b) {
              return std::tie(who[a], shifts[a]) < std::tie(who[b], shifts[b]);
            });
          }

          if (geometry != nullptr) {
            if (cell.certified) {
              auto &shape = (*geometry)[site];
              shape.certified = true;
              shape.faces.reserve(retained.size());
              for (const auto t : retained) {
                const auto &d = disp[t];
                // Each pyramid has height half the site separation.
                shape.volume += areas[t] * std::sqrt(dot(d, d)) / 6.0;
                shape.surfaceArea += areas[t];
                shape.faces.push_back({who[t], latticeShift(t), areas[t], std::move(vertices[t])});
              }
            }
            return;
          }

          double kept = 0.0;
          for (const auto t : retained) {
            cell.neighbours.push_back(who[t]);
            cell.weights.push_back(areas[t]);
            cell.displacements.push_back(disp[t]);
            kept += areas[t];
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
    retry = true;
    cutoff = std::min(maxCutoff, std::max(cutoff * kRadiusGrowthFactor, searchRadius));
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
