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
  for (;;) {
    const double searchRadius = std::nextafter(cutoff, std::numeric_limits<double>::infinity());
    if (!std::isfinite(searchRadius * searchRadius)) {
      break;
    }
    // Inside this ball two images of one site cannot both qualify.
    const bool singleImage = wrapSafe && searchRadius < frameBox.halfMin * kOneImageSafetyFraction;
    std::vector<linkcell::ShiftedPair> pairs;
    if (singleImage) {
      linkcell::pairs_within_csr(xyz.data(), result.size(), box, searchRadius, nearest);
    } else {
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
    const double cutoffSq = cutoff * cutoff;
    seams::RegionErrors errors;
#pragma omp parallel if (yCloud.nop >= kMinParallelSites) reduction(+ : pending)
    {
      std::vector<Vec3> disp;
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
            if (geometry != nullptr && !singleImage) {
              shifts.push_back(shift);
            }
          };
          if (singleImage) {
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
              Vec3 dr{};
              const auto other = static_cast<std::size_t>(pair.j);
              for (std::size_t axis = 0; axis < 3; ++axis) {
                dr[axis] = xyz[3 * site + axis] - xyz[3 * other + axis] -
                           pair.shift[0] * box.a[axis] - pair.shift[1] * box.b[axis] -
                           pair.shift[2] * box.c[axis];
              }
              append(pair.j, dr, pair.shift);
            }
          }
          areas.resize(disp.size());
          if (geometry != nullptr) {
            vertices.resize(disp.size());
          }
          clipper.reset(cutoff);
          clipper.clip(disp);
          const double total = clipper.measure(areas, geometry == nullptr ? nullptr : &vertices);
          cell.neighbours.clear();
          cell.weights.clear();
          cell.displacements.clear();
          // Outside the search radius no bisector can reach these vertices.
          cell.certified = total > 0.0 && clipper.radiusSquared() <= 0.25 * cutoffSq;
          pending += !cell.certified;

          if (geometry != nullptr) {
            if (cell.certified) {
              auto &shape = (*geometry)[site];
              shape.certified = true;
              const double minArea = kFaceAreaUlps * std::numeric_limits<double>::epsilon() * total;
              for (std::size_t t = 0; t < disp.size(); ++t) {
                if (areas[t] > minArea) {
                  const auto &d = disp[t];
                  // Each pyramid has height half the site separation.
                  shape.volume += areas[t] * std::sqrt(dot(d, d)) / 6.0;
                  shape.surfaceArea += areas[t];
                  std::array<int, 3> shift{};
                  if (singleImage) {
                    const auto j = 3 * static_cast<std::size_t>(who[t]);
                    const auto i0 = 3 * site;
                    const double z = std::round((xyz[i0 + 2] - xyz[j + 2] - d[2]) / frameBox.lz);
                    const double y = std::round((xyz[i0 + 1] - xyz[j + 1] - d[1] - z * frameBox.yz) /
                                                frameBox.ly);
                    const double x = std::round((xyz[i0] - xyz[j] - d[0] - z * frameBox.xz -
                                                 y * frameBox.xy) / frameBox.lx);
                    shift = {static_cast<int>(x), static_cast<int>(y), static_cast<int>(z)};
                  } else {
                    shift = shifts[t];
                  }
                  shape.faces.push_back({who[t], shift, areas[t], std::move(vertices[t])});
                }
              }
            }
            return;
          }

          double kept = 0.0;
          for (std::size_t t = 0; t < disp.size(); ++t) {
            if (areas[t] > kMinWeightAreaFraction * total) {
              cell.neighbours.push_back(who[t]);
              cell.weights.push_back(areas[t]);
              cell.displacements.push_back(disp[t]);
              kept += areas[t];
            }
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
