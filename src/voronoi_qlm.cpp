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
#include <cstdint>
#include <limits>
#include <memory>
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
    useFallback = false;
    radiusSq = 3.0 * size * size;
    points.resize(8);
    live.resize(points.size());
    std::iota(live.begin(), live.end(), 0);
    active = 6;
    if (faces.size() < active) {
      faces.resize(active);
    }
    for (int corner = 0; corner < 8; ++corner) {
      for (int axis = 0; axis < 3; ++axis) {
        points[corner][axis] = corner & (1 << axis) ? size : -size;
      }
    }
    for (int axis = 0; axis < 3; ++axis) {
      const int u = 1 << ((axis + 1) % 3);
      const int v = 1 << ((axis + 2) % 3);
      const int high = 1 << axis;
      faces[2 * axis].generator = noGenerator;
      faces[2 * axis].vertices.assign({v, u | v, u, 0});
      faces[2 * axis + 1].generator = noGenerator;
      faces[2 * axis + 1].vertices.assign({high, high | u, high | u | v, high | v});
    }
  }

  void clip(const std::vector<Vec3> &displacements) {
    order.clear();
    for (std::size_t i = 0; i < displacements.size(); ++i) {
      order.emplace_back(dot(displacements[i], displacements[i]), i);
    }
    std::sort(order.begin(), order.end());
    for (const auto &[distanceSq, generator] : order) {
      if (distanceSq > 4.0 * radiusSq) {
        break;
      }
      if (distanceSq > 0.0 && !cut(displacements[generator], 0.5 * distanceSq, generator)) {
        useFallback = true;
        fallback.reset(initialSize);
        fallback.clip(displacements);
        return;
      }
    }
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
      if (face.generator == noGenerator) {
        continue;
      }
      auto *output = vertices == nullptr ? nullptr : &(*vertices)[face.generator];
      const double area = measureFace(
          face.vertices, [&](int vertex) -> const Vec3 & { return points[vertex]; }, output);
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
      if (faces[i].generator != noGenerator) {
        visitor(faces[i].generator);
      }
    }
  }

  SearchBounds bounds() const {
    if (useFallback) {
      return fallback.bounds();
    }
    SearchBounds result;
    for (const int vertex : live) {
      result.extend(points[vertex]);
    }
    return result;
  }

private:
  static constexpr auto noGenerator = std::numeric_limits<std::size_t>::max();
  struct Face {
    std::size_t generator = noGenerator;
    std::vector<int> vertices;
  };
  struct Crossing {
    int inside;
    int vertex;
    int next;
  };

  int intersection(int inside, int outside) {
    for (int edge = firstCrossing[outside]; edge >= 0; edge = crossings[edge].next) {
      if (crossings[edge].inside == inside) {
        return crossings[edge].vertex;
      }
    }
    const auto &p = points[inside];
    const auto &q = points[outside];
    const double fraction = sides[inside] / (sides[inside] - sides[outside]);
    const int vertex = static_cast<int>(points.size());
    points.push_back({p[0] + fraction * (q[0] - p[0]),
                          p[1] + fraction * (q[1] - p[1]),
                          p[2] + fraction * (q[2] - p[2])});
    live.push_back(vertex);
    capSuccessor.push_back(-1);
    crossings.push_back({inside, vertex, firstCrossing[outside]});
    firstCrossing[outside] = static_cast<int>(crossings.size() - 1);
    return vertex;
  }

  bool cut(const Vec3 &normal, double rhs, std::size_t generator) {
    sides.resize(points.size());
    const double tolerance = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                             (rhs + std::sqrt(2.0 * rhs * radiusSq));
    bool outside = false;
    bool marginal = false;
    for (const int i : live) {
      const double side = dot(normal, points[i]) - rhs;
      sides[i] = side;
      outside |= side > tolerance;
      marginal |= std::abs(side) <= tolerance;
    }
    if (!outside) {
      return true;
    }
    if (marginal) {
      return false;
    }

    // Polygon rows keep their vertex indices across cuts.
    live.erase(std::remove_if(live.begin(), live.end(),
                              [&](int vertex) { return sides[vertex] > 0.0; }),
               live.end());
    const int capStart = static_cast<int>(points.size());
    crossings.clear();
    firstCrossing.assign(points.size(), -1);
    capSuccessor.clear();

    for (std::size_t f = 0; f < active;) {
      auto &vertices = faces[f].vertices;
      if (std::none_of(vertices.begin(), vertices.end(),
                       [&](int vertex) { return sides[vertex] > 0.0; })) {
        ++f;
        continue;
      }
      clipped.clear();
      int enter = -1;
      int exit = -1;
      int previous = vertices.back();
      for (const int current : vertices) {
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
      if (enter >= 0) {
        if (exit < 0 || capSuccessor[enter - capStart] >= 0) {
          return false;
        }
        // The cap traverses the shared edge in the opposite direction
        // to the closing edge of the clipped polygon.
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
      return false;
    }
    if (active == faces.size()) {
      faces.emplace_back();
    }
    auto &cap = faces[active++];
    cap.generator = generator;
    cap.vertices.clear();
    int vertex = capStart;
    for (std::size_t i = 0; i < capSuccessor.size(); ++i) {
      cap.vertices.push_back(vertex);
      vertex = capSuccessor[vertex - capStart];
      if (vertex < capStart || (vertex == capStart && i + 1 != capSuccessor.size())) {
        return false;
      }
    }
    if (vertex != capStart) {
      return false;
    }

    radiusSq = 0.0;
    for (const int vertex : live) {
      radiusSq = std::max(radiusSq, dot(points[vertex], points[vertex]));
    }
    return true;
  }

  CoordinateCellClipper fallback;
  bool useFallback = false;
  double initialSize = 0.0;
  double radiusSq = 0.0;
  std::size_t active = 0;
  std::vector<Face> faces;
  std::vector<Vec3> points;
  std::vector<int> live;
  std::vector<double> sides;
  std::vector<int> firstCrossing;
  std::vector<Crossing> crossings;
  std::vector<int> clipped;
  std::vector<int> capSuccessor;
  std::vector<std::pair<double, std::size_t>> order;
};

// Retry queries visit only the periodic bins intersecting one site's search
// ball. LinkCell supplies the initial all-site pass.
class PeriodicRetryGrid {
public:
  using Shift = std::array<int, 3>;

  struct BinImage {
    int index;
    int shift;
    double lowerDistanceSq;
  };
  using AxisBins = std::array<std::vector<BinImage>, 3>;

  PeriodicRetryGrid(const std::vector<double> &xyz, const gen::FracBox &box,
                    double maxCoordinate, double firstRetryCutoff)
      : widths{box.wx, box.wy, box.wz}, sites(xyz.size() / 3) {
    coordinatePadding = kPlaneComparisonUlps * std::numeric_limits<double>::epsilon() *
                        (maxCoordinate + box.lx + box.ly + box.lz +
                         std::abs(box.xy) + std::abs(box.xz) + std::abs(box.yz));
    const double nx = box.wx / box.lx;
    const double ny = box.wy / box.ly;
    const double xy = box.xy / box.ly;
    const double yz = box.yz / box.lz;
    const double xz = box.xz / box.lz;
    const std::array normals{
        Vec3{nx, -nx * xy, nx * (xy * yz - xz)},
        Vec3{0.0, ny, -ny * yz},
        Vec3{0.0, 0.0, box.wz / box.lz},
    };
    // The reciprocal normals are not generally orthogonal. The maximum
    // Gram row sum bounds the squared norm of their projection map.
    for (const auto &normal : normals) {
      double row = 0.0;
      for (const auto &other : normals) {
        row += std::abs(dot(normal, other));
      }
      projectionBound = std::isfinite(row) ? std::max(projectionBound, row)
                                           : std::numeric_limits<double>::infinity();
    }
    projectionBound *= 1.0 + kPlaneComparisonUlps * std::numeric_limits<double>::epsilon();
    const double meanSpacing = std::cbrt(box.lx) * std::cbrt(box.ly) * std::cbrt(box.lz) /
                               std::cbrt(static_cast<double>(sites.size()));
    // Use bins comparable to the first search ball so sparse retries
    // visit a small number of bins without allocating empty cells.
    const double binWidth = std::max(meanSpacing, 0.5 * firstRetryCutoff);
    for (std::size_t axis = 0; axis < dims.size(); ++axis) {
      dims[axis] = std::max(1, static_cast<int>(std::min(
          widths[axis] / binWidth, static_cast<double>(sites.size()))));
    }
    while (static_cast<double>(dims[0]) * dims[1] * dims[2] > sites.size()) {
      *std::max_element(dims.begin(), dims.end()) /= 2;
    }

    offsets.resize(static_cast<std::size_t>(dims[0]) * dims[1] * dims[2] + 1);
    std::vector<std::size_t> bins(sites.size());
    for (std::size_t i = 0; i < sites.size(); ++i) {
      const double z = (xyz[3 * i + 2] - box.oz) / box.lz;
      const double y = (xyz[3 * i + 1] - box.oy - box.yz * z) / box.ly;
      const double x = (xyz[3 * i] - box.ox - box.xy * y - box.xz * z) / box.lx;
      auto &site = sites[i];
      site.fraction = {x, y, z};
      Shift bin{};
      for (std::size_t axis = 0; axis < dims.size(); ++axis) {
        site.winding[axis] = static_cast<int>(std::floor(site.fraction[axis]));
        site.fraction[axis] -= site.winding[axis];
        bin[axis] = std::min(dims[axis] - 1,
                             static_cast<int>(site.fraction[axis] * dims[axis]));
      }
      bins[i] = binIndex(bin[0], bin[1], bin[2]);
      ++offsets[bins[i] + 1];
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    auto cursor = offsets;
    rows.resize(sites.size());
    for (std::size_t i = 0; i < sites.size(); ++i) {
      rows[cursor[bins[i]]++] = static_cast<int>(i);
    }
  }

  template <typename Visit>
  void within(int site, double radius, AxisBins &bins, Visit visit) const {
    const auto &centre = sites[site];
    const double padded = radius + coordinatePadding;
    const double limit = padded * padded * projectionBound;
    for (std::size_t axis = 0; axis < dims.size(); ++axis) {
      auto &images = bins[axis];
      images.clear();
      const int count = dims[axis];
      const double middle = centre.fraction[axis] * count;
      const double width = widths[axis] / count;
      const auto first = static_cast<std::int64_t>(std::floor(middle - padded / width));
      const auto last = static_cast<std::int64_t>(std::floor(middle + padded / width));
      for (auto bin = first; bin <= last; ++bin) {
        const auto [index, shift] = wrapBin(bin, count);
        const double distance = width * std::max(0.0, std::abs(bin + 0.5 - middle) - 0.5);
        images.push_back({index, shift, distance * distance});
      }
    }
    for (const auto &x : bins[0]) {
      for (const auto &y : bins[1]) {
        const double remaining = limit - x.lowerDistanceSq - y.lowerDistanceSq;
        if (remaining < 0.0) {
          continue;
        }
        for (const auto &z : bins[2]) {
          if (z.lowerDistanceSq > remaining) {
            continue;
          }
          const auto bin = binIndex(x.index, y.index, z.index);
          for (std::size_t row = offsets[bin]; row < offsets[bin + 1]; ++row) {
            const int other = rows[row];
            if (other == site && x.shift == 0 && y.shift == 0 && z.shift == 0) {
              continue;
            }
            const auto &winding = sites[other].winding;
            visit(other, Shift{x.shift + centre.winding[0] - winding[0],
                               y.shift + centre.winding[1] - winding[1],
                               z.shift + centre.winding[2] - winding[2]});
          }
        }
      }
    }
  }

private:
  struct Site {
    Vec3 fraction{};
    Shift winding{};
  };

  static std::pair<int, int> wrapBin(std::int64_t bin, int count) {
    auto local = bin % count;
    if (local < 0) {
      local += count;
    }
    return {static_cast<int>(local), static_cast<int>((bin - local) / count)};
  }

  [[nodiscard]] std::size_t binIndex(int x, int y, int z) const {
    return (static_cast<std::size_t>(x) * dims[1] + y) * dims[2] + z;
  }

  Vec3 widths;
  double coordinatePadding = 0.0;
  double projectionBound = 1.0;
  Shift dims{};
  std::vector<Site> sites;
  std::vector<std::size_t> offsets;
  std::vector<int> rows;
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
  for (const double coordinate : xyz) {
    maxCoordinate = std::max(maxCoordinate, std::abs(coordinate));
  }
  const bool wrapSafe = gen::plainWrapCertifies(frameBox, maxCoordinate) &&
                        maxCoordinate < frameBox.halfMin * kMaxImageIndex;
  linkcell::PairCsr nearest;
  std::unique_ptr<PeriodicRetryGrid> retryGrid;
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
  double cutoff = std::min(candidateCutoff, maxCutoff);
  bool retry = false;
  for (;;) {
    const double searchRadius = std::nextafter(cutoff, std::numeric_limits<double>::infinity());
    if (!std::isfinite(searchRadius * searchRadius)) {
      break;
    }
    // Inside this ball two images of one site cannot both qualify.
    const bool queryRows = wrapSafe && retry && searchRadius < frameBox.halfMin * kMaxImageIndex;
    const bool singleImage = !queryRows && wrapSafe && searchRadius < frameBox.halfMin * kOneImageSafetyFraction;
    if (queryRows && !retryGrid) {
      retryGrid = std::make_unique<PeriodicRetryGrid>(xyz, frameBox, maxCoordinate, cutoff);
    }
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
      PeriodicRetryGrid::AxisBins bins;
      std::vector<int> who;
      std::vector<std::array<int, 3>> shifts;
      std::vector<std::vector<Vec3>> vertices;
      std::vector<double> areas;
      IndexedCellClipper clipper;
#pragma omp for schedule(guided)
      for (int i = 0; i < yCloud.nop; ++i) {
        errors.run([&] {
          const auto site = static_cast<std::size_t>(i);
          auto &cell = result[site];
          if (cell.certified) {
            return;
          }
          auto &hint = hints[site];
          const double rowCutoff = queryRows && cutoff < maxCutoff ? hint.nextCutoff : cutoff;
          const double rowCutoffSq = rowCutoff * rowCutoff;
          const double rowSearch = std::nextafter(rowCutoff, std::numeric_limits<double>::infinity());
          const double rowSearchSq = rowSearch * rowSearch;
          disp.clear();
          who.clear();
          shifts.clear();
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
          if (queryRows) {
            for (const auto &plane : hint.active) {
              append(plane.neighbour, plane.displacement, plane.shift);
            }
            retryGrid->within(i, rowSearch, bins, [&](int neighbour, const auto &shift) {
              const auto delta = shiftedDelta(neighbour, shift);
              const auto squared = dot(delta, delta);
              if (squared > hint.priorCutoffSq && squared <= rowSearchSq &&
                  (hint.active.empty() || !hint.bounds.misses(delta, squared))) {
                append(neighbour, delta, shift);
              }
            });
          } else if (singleImage) {
            for (int p = nearest.offsets[site]; p < nearest.offsets[site + 1]; ++p) {
              const int neighbour = nearest.cols[static_cast<std::size_t>(p)];
              const auto other = 3 * static_cast<std::size_t>(neighbour);
              append(neighbour, gen::fracDelta(frameBox, xyz[3 * site], xyz[3 * site + 1],
                                             xyz[3 * site + 2], xyz[other], xyz[other + 1],
                                             xyz[other + 2]), {});
            }
          } else {
            const auto first = order.begin() + static_cast<std::ptrdiff_t>(offsets[site]);
            const auto last = order.begin() + static_cast<std::ptrdiff_t>(offsets[site + 1]);
            std::sort(first, last, [&](std::size_t a, std::size_t b) {
              return std::tie(pairs[a].j, pairs[a].shift) < std::tie(pairs[b].j, pairs[b].shift);
            });
            for (std::size_t p = offsets[site]; p < offsets[site + 1]; ++p) {
              const auto &pair = pairs[order[p]];
              append(pair.j, shiftedDelta(pair.j, pair.shift), pair.shift);
            }
          }
          clipper.reset(rowCutoff);
          clipper.clip(disp);
          const double radiusSq = clipper.radiusSquared();
          const bool bounded = radiusSq <= 0.25 * rowCutoffSq;
          // A surviving cube face would put a vertex at least one cutoff
          // away. Only a closed outer cell bounds all remaining bisectors.
          const bool outerCell = radiusSq < rowCutoffSq *
              (1.0 - kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
          hint.nextCutoff = std::max(rowSearch, rowCutoff * kRadiusGrowthFactor);
          hint.priorCutoffSq = 0.0;
          hint.active.clear();
          if (!bounded && outerCell) {
            const double sufficient = std::nextafter(2.0 * std::sqrt(radiusSq),
                                                    std::numeric_limits<double>::infinity());
            hint.nextCutoff = std::max(rowSearch, std::min(hint.nextCutoff, sufficient));
            hint.priorCutoffSq = rowCutoffSq *
                (1.0 - kPlaneComparisonUlps * std::numeric_limits<double>::epsilon());
            hint.bounds = clipper.bounds();
            // Once the artificial faces are gone, the supporting planes
            // describe the full partial cell. Redundant planes from the
            // same search stay redundant as the cell shrinks.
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
