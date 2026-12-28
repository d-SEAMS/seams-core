#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <radical_cells.hpp>
#include <seams_input.hpp>
#include <voronoi_qlm.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// The radical cell of a site holds the points whose power |x - x_i|^2 - r_i^2
// is least for that site. Two properties decide a whole tessellation: no corner
// of a cell belongs to another image, and the cells fill the box. The general
// frames are checked by both, from the corners alone; the others have cells
// whose planes, areas and volumes are known.

namespace {

using Catch::Matchers::WithinAbs;
using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Vec3 = std::array<double, 3>;
using Shift = std::array<int, 3>;
using Faces = std::map<std::pair<int, Shift>, double>;

// The box vectors are a = (lx, 0, 0), b = (xy, ly, 0) and c = (xz, yz, lz).
struct Box {
  double lx = 0.0;
  double ly = 0.0;
  double lz = 0.0;
  double xy = 0.0;
  double xz = 0.0;
  double yz = 0.0;

  [[nodiscard]] Vec3 at(double i, double j, double k) const {
    return {i * lx + j * xy + k * xz, j * ly + k * yz, k * lz};
  }
  [[nodiscard]] double volume() const { return lx * ly * lz; }
};

struct Frame {
  Box box;
  std::vector<Vec3> sites;
  std::vector<double> radii;
};

double dot(const Vec3 &a, const Vec3 &b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec3 minus(const Vec3 &a, const Vec3 &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec3 plus(const Vec3 &a, const Vec3 &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }

Vec3 cross(const Vec3 &a, const Vec3 &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Cloud cloudOf(const Frame &frame) {
  Cloud cloud;
  int id = 1;
  for (const Vec3 &site : frame.sites) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = id;
    p.molID = id;
    p.x = site[0];
    p.y = site[1];
    p.z = site[2];
    cloud.pts.push_back(p);
    cloud.idIndexMap[id] = id - 1;
    ++id;
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  const Box &box = frame.box;
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, box.lx, box.ly, box.lz, box.xy,
                                        box.xz, box.yz));
  return cloud;
}

chill::VoronoiPacked cellsOf(const Frame &frame, double seed = 0.0) {
  return chill::radicalCells(cloudOf(frame), frame.radii, seed);
}

// Every standard library draws the same numbers from these bits.
double draw(std::mt19937_64 &source) {
  return static_cast<double>(source() >> 11U) * 0x1p-53;
}

// Sites anywhere in the slab of the box between two heights along c.
Frame randomFrame(const Box &box, int sites, double largest, unsigned seed, double low = 0.0,
                  double high = 1.0) {
  std::mt19937_64 source(seed);
  Frame frame;
  frame.box = box;
  for (int i = 0; i < sites; ++i) {
    const double a = draw(source);
    const double b = draw(source);
    const double c = low + (high - low) * draw(source);
    frame.sites.push_back(box.at(a, b, c));
    frame.radii.push_back(largest * draw(source));
  }
  return frame;
}

// Faces of one site with more than this share of its surface.
Faces facesOf(const chill::VoronoiPacked &cells, std::size_t site, double share = 0.0) {
  Faces faces;
  for (std::size_t f = cells.siteOffsets[site]; f < cells.siteOffsets[site + 1]; ++f) {
    if (cells.faceAreas[f] > share * cells.surfaceAreas[site]) {
      const Shift shift{cells.shifts[3 * f], cells.shifts[3 * f + 1], cells.shifts[3 * f + 2]};
      faces[{cells.neighbours[f], shift}] += cells.faceAreas[f];
    }
  }
  return faces;
}

Vec3 cornerOf(const chill::VoronoiPacked &cells, std::size_t vertex) {
  return {cells.vertices[3 * vertex], cells.vertices[3 * vertex + 1],
          cells.vertices[3 * vertex + 2]};
}

// Squared distance to the nearest image. The two next images of each axis are
// tried beside the one that whole box vectors give.
double nearestSquared(const Box &box, const Vec3 &d) {
  const double k = std::round(d[2] / box.lz);
  const double j = std::round((d[1] - k * box.yz) / box.ly);
  const double i = std::round((d[0] - j * box.xy - k * box.xz) / box.lx);
  double least = std::numeric_limits<double>::infinity();
  for (int c = -2; c <= 2; ++c) {
    for (int b = -2; b <= 2; ++b) {
      for (int a = -2; a <= 2; ++a) {
        const Vec3 v = minus(d, box.at(i + a, j + b, k + c));
        least = std::min(least, dot(v, v));
      }
    }
  }
  return least;
}

// Returns how many sites own no point.
int requirePowerCells(const Frame &frame, const chill::VoronoiPacked &cells) {
  const std::size_t sites = frame.sites.size();
  REQUIRE(cells.complete);
  REQUIRE(cells.volumes.size() == sites);
  REQUIRE(cells.surfaceAreas.size() == sites);
  REQUIRE(cells.siteOffsets.size() == sites + 1);
  REQUIRE(cells.siteOffsets.back() == cells.faceAreas.size());
  REQUIRE(cells.neighbours.size() == cells.faceAreas.size());
  REQUIRE(cells.shifts.size() == 3 * cells.faceAreas.size());
  REQUIRE(cells.faceOffsets.size() == cells.faceAreas.size() + 1);
  REQUIRE(3 * cells.faceOffsets.back() == cells.vertices.size());

  int swallowed = 0;
  double filled = 0.0;
  double offPlane = 0.0; // powers of the two sites of a face differ on it
  double foreign = 0.0;  // another image has less power at a corner
  double measured = 0.0; // areas and volumes differ from those of the corners
  int inward = 0;
  int open = 0;
  std::map<std::tuple<int, int, Shift>, double> areas;
  for (std::size_t i = 0; i < sites; ++i) {
    const double own = frame.radii[i] * frame.radii[i];
    std::set<Vec3> corners;
    std::size_t sides = 0;
    double volume = 0.0;
    double surface = 0.0;
    const std::size_t first = cells.siteOffsets[i];
    const std::size_t last = cells.siteOffsets[i + 1];
    for (std::size_t f = first; f < last; ++f) {
      const int j = cells.neighbours[f];
      REQUIRE(j >= 0);
      REQUIRE(static_cast<std::size_t>(j) < sites);
      const Shift shift{cells.shifts[3 * f], cells.shifts[3 * f + 1], cells.shifts[3 * f + 2]};
      const auto other = static_cast<std::size_t>(j);
      const Vec3 image = minus(plus(frame.sites[other], frame.box.at(shift[0], shift[1], shift[2])),
                               frame.sites[i]);
      const double theirs = frame.radii[other] * frame.radii[other];
      const std::size_t begin = cells.faceOffsets[f];
      const std::size_t end = cells.faceOffsets[f + 1];
      REQUIRE(end - begin >= 3);
      Vec3 area{};
      for (std::size_t v = begin; v < end; ++v) {
        const Vec3 corner = cornerOf(cells, v);
        const Vec3 next = cornerOf(cells, v + 1 == end ? begin : v + 1);
        const Vec3 part = cross(corner, next);
        for (std::size_t k = 0; k < 3; ++k) {
          area[k] += 0.5 * part[k];
        }
        const Vec3 away = minus(corner, image);
        offPlane = std::max(offPlane, std::fabs(dot(corner, corner) - own -
                                                (dot(away, away) - theirs)));
        corners.insert(corner);
      }
      sides += end - begin;
      inward += dot(area, image) > 0.0 ? 0 : 1;
      const double size = std::sqrt(dot(area, area));
      measured = std::max(measured, std::fabs(size - cells.faceAreas[f]));
      surface += size;
      volume += dot(cornerOf(cells, begin), area) / 3.0;
      areas[{static_cast<int>(i), j, shift}] = cells.faceAreas[f];
    }
    measured = std::max(measured, std::fabs(volume - cells.volumes[i]));
    measured = std::max(measured, std::fabs(surface - cells.surfaceAreas[i]));
    filled += volume;
    if (first == last) {
      ++swallowed;
      REQUIRE(cells.volumes[i] == 0.0);
      REQUIRE(cells.surfaceAreas[i] == 0.0);
      continue;
    }
    // Every edge bounds two faces of a closed cell.
    open += corners.size() + (last - first) == sides / 2 + 2 ? 0 : 1;
    for (const Vec3 &corner : corners) {
      const Vec3 point = plus(frame.sites[i], corner);
      double power = std::numeric_limits<double>::infinity();
      for (std::size_t j = 0; j < sites; ++j) {
        power = std::min(power, nearestSquared(frame.box, minus(point, frame.sites[j])) -
                                    frame.radii[j] * frame.radii[j]);
      }
      foreign = std::max(foreign, dot(corner, corner) - own - power);
    }
  }
  REQUIRE_THAT(filled, WithinAbs(frame.box.volume(), 1e-9 * frame.box.volume()));
  REQUIRE(offPlane < 1e-8);
  REQUIRE(foreign < 1e-8);
  REQUIRE(measured < 1e-8);
  REQUIRE(inward == 0);
  REQUIRE(open == 0);
  int alone = 0;
  for (const auto &[pair, area] : areas) {
    const auto &[i, j, shift] = pair;
    const auto partner = areas.find({j, i, Shift{-shift[0], -shift[1], -shift[2]}});
    const double there = partner == areas.end() ? 0.0 : partner->second;
    alone += std::fabs(area - there) < 1e-8 ? 0 : 1;
  }
  REQUIRE(alone == 0);
  return swallowed;
}

// The same faces and volumes, but for faces that rounding can add or remove.
void requireAlike(const chill::VoronoiPacked &one, const chill::VoronoiPacked &two) {
  REQUIRE(one.complete);
  REQUIRE(two.complete);
  REQUIRE(one.volumes.size() == two.volumes.size());
  double apart = 0.0;
  for (std::size_t site = 0; site < one.volumes.size(); ++site) {
    apart = std::max(apart, std::fabs(one.volumes[site] - two.volumes[site]));
    apart = std::max(apart, std::fabs(one.surfaceAreas[site] - two.surfaceAreas[site]));
    const Faces here = facesOf(one, site);
    const Faces there = facesOf(two, site);
    for (const auto &[face, area] : here) {
      const auto same = there.find(face);
      apart = std::max(apart, std::fabs(area - (same == there.end() ? 0.0 : same->second)));
    }
    for (const auto &[face, area] : there) {
      apart = std::max(apart, here.contains(face) ? 0.0 : area);
    }
  }
  REQUIRE(apart < 1e-8);
}

void requireSameBytes(const chill::VoronoiPacked &one, const chill::VoronoiPacked &two) {
  REQUIRE(one.complete == two.complete);
  REQUIRE(one.volumes == two.volumes);
  REQUIRE(one.surfaceAreas == two.surfaceAreas);
  REQUIRE(one.siteOffsets == two.siteOffsets);
  REQUIRE(one.faceAreas == two.faceAreas);
  REQUIRE(one.neighbours == two.neighbours);
  REQUIRE(one.shifts == two.shifts);
  REQUIRE(one.faceOffsets == two.faceOffsets);
  REQUIRE(one.vertices == two.vertices);
}

// Boxes and fillings whose cells one search finishes, and others whose corners
// have to look farther: dense, tilted either way, thinner than a cell is wide,
// nearly empty, a layer and a drop under vacuum, and two large sites that small
// ones far away have to know of.
std::vector<std::pair<std::string, Frame>> mixedFrames() {
  std::vector<std::pair<std::string, Frame>> frames;
  frames.emplace_back("orthorhombic", randomFrame({12.0, 13.0, 11.0}, 90, 2.0, 11));
  frames.emplace_back("tilted", randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 2.0, 12));
  frames.emplace_back("tilted back",
                      randomFrame({12.0, 11.0, 13.0, -6.0, 5.5, -5.0}, 90, 2.0, 13));
  frames.emplace_back("thin", randomFrame({3.0, 20.0, 19.0}, 70, 2.0, 14));
  frames.emplace_back("thin and tilted",
                      randomFrame({16.0, 3.0, 17.0, 1.2, -6.0, 1.4}, 60, 2.0, 15));
  frames.emplace_back("three sites", randomFrame({5.0, 6.0, 4.5, 1.5, -1.0, 2.0}, 3, 1.5, 16));
  frames.emplace_back("layer", randomFrame({12.0, 12.0, 60.0}, 90, 2.0, 17, 0.3, 0.5));
  frames.emplace_back("tilted layer",
                      randomFrame({12.0, 12.0, 50.0, 3.0, 5.0, -4.0}, 90, 2.0, 18, 0.0, 0.25));
  Frame drop = randomFrame({40.0, 40.0, 40.0}, 60, 1.5, 19);
  for (Vec3 &site : drop.sites) {
    for (double &value : site) {
      value = 14.0 + 0.3 * value;
    }
  }
  frames.emplace_back("drop", std::move(drop));
  Frame uneven = randomFrame({13.0, 12.0, 14.0, 0.0, 2.0, -3.0}, 110, 0.4, 20);
  uneven.radii[17] = 4.0;
  uneven.radii[60] = 2.5;
  frames.emplace_back("two large sites", std::move(uneven));
  return frames;
}

} // namespace

TEST_CASE("A lone site has the cell of the lattice, whatever its radius", "[radical]") {
  SECTION("a cube") {
    const Frame frame{{3.0, 3.0, 3.0}, {{0.4, 2.9, 1.0}}, {1.7}};
    const auto cells = cellsOf(frame);
    REQUIRE(requirePowerCells(frame, cells) == 0);
    REQUIRE_THAT(cells.volumes[0], WithinAbs(27.0, 1e-11));
    const Faces faces = facesOf(cells, 0);
    REQUIRE(faces.size() == 6);
    for (const auto &[face, area] : faces) {
      const auto &shift = face.second;
      REQUIRE(std::abs(shift[0]) + std::abs(shift[1]) + std::abs(shift[2]) == 1);
      REQUIRE_THAT(area, WithinAbs(9.0, 1e-11));
    }
  }
  SECTION("a hexagonal prism") {
    const double a = 3.0;
    const double c = 5.0;
    const Frame frame{{a, a * std::sqrt(3.0) / 2.0, c, -a / 2.0}, {{0.0, 0.0, 0.0}}, {0.5}};
    const auto cells = cellsOf(frame);
    REQUIRE(requirePowerCells(frame, cells) == 0);
    REQUIRE_THAT(cells.volumes[0], WithinAbs(a * a * c * std::sqrt(3.0) / 2.0, 1e-11));
    REQUIRE(facesOf(cells, 0).size() == 8);
  }
  SECTION("a rhombic dodecahedron, from three boxes of one lattice") {
    const double s = 4.0;
    const Box face{s, s * std::sqrt(3.0) / 2.0, s * std::sqrt(2.0 / 3.0), s / 2.0, s / 2.0,
                   s / (2.0 * std::sqrt(3.0))};
    // Whole box vectors added to b and c leave the lattice as it is.
    Box sheared = face;
    sheared.xy += 7.0 * face.lx;
    sheared.xz += -5.0 * face.lx + 3.0 * face.xy;
    sheared.yz += 3.0 * face.ly;
    Box back = face;
    back.xy -= 2000.0 * face.lx;
    for (const Box &box : {face, sheared, back}) {
      const Frame frame{box, {{1.0, 2.0, 3.0}}, {0.0}};
      const auto cells = cellsOf(frame);
      REQUIRE(cells.complete);
      REQUIRE_THAT(cells.volumes[0], WithinAbs(s * s * s / std::sqrt(2.0), 1e-8));
      const Faces faces = facesOf(cells, 0, 1e-9);
      REQUIRE(faces.size() == 12);
      for (const auto &[key, area] : faces) {
        REQUIRE_THAT(area, WithinAbs(s * s * std::sqrt(2.0) / 4.0, 1e-8));
        const Vec3 v = box.at(key.second[0], key.second[1], key.second[2]);
        REQUIRE_THAT(std::sqrt(dot(v, v)), WithinAbs(s, 1e-8));
      }
    }
  }
}

TEST_CASE("The larger of two sites takes the larger part of the line", "[radical]") {
  // The planes across x lie (d^2 + r0^2 - r1^2) / (2 d) from the first site, for
  // the neighbour at 4 and for its image at -6.
  const Frame frame{{10.0, 4.0, 4.0}, {{2.0, 1.0, 1.0}, {6.0, 1.0, 1.0}}, {1.5, 1.0}};
  const double right = (16.0 + 1.25) / 8.0;
  const double left = (36.0 + 1.25) / 12.0;
  const auto cells = cellsOf(frame);
  REQUIRE(requirePowerCells(frame, cells) == 0);
  REQUIRE_THAT(cells.volumes[0], WithinAbs(16.0 * (right + left), 1e-11));
  REQUIRE_THAT(cells.volumes[1], WithinAbs(16.0 * (10.0 - right - left), 1e-11));
  const Faces faces = facesOf(cells, 0);
  REQUIRE(faces.size() == 6);
  REQUIRE_THAT(faces.at({1, {0, 0, 0}}), WithinAbs(16.0, 1e-11));
  REQUIRE_THAT(faces.at({1, {-1, 0, 0}}), WithinAbs(16.0, 1e-11));
  REQUIRE_THAT(faces.at({0, {0, 1, 0}}), WithinAbs(4.0 * (right + left), 1e-11));
}

TEST_CASE("A site can lie outside its own cell", "[radical]") {
  // The second site has the points from 1 to 13/3 beyond itself.
  const Frame frame{{10.0, 10.0, 10.0}, {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}, {2.0, 1.0}};
  const auto cells = cellsOf(frame);
  REQUIRE(requirePowerCells(frame, cells) == 0);
  REQUIRE_THAT(cells.volumes[0], WithinAbs(2000.0 / 3.0, 1e-9));
  REQUIRE_THAT(cells.volumes[1], WithinAbs(1000.0 / 3.0, 1e-9));
  const Faces faces = facesOf(cells, 1);
  REQUIRE(faces.size() == 6);
  REQUIRE(faces.contains({0, {0, 0, 0}}));
  REQUIRE(faces.contains({0, {1, 0, 0}}));
  double low = std::numeric_limits<double>::infinity();
  double high = -low;
  for (std::size_t v = cells.faceOffsets[cells.siteOffsets[1]]; v < cells.faceOffsets.back(); ++v) {
    low = std::min(low, cornerOf(cells, v)[0]);
    high = std::max(high, cornerOf(cells, v)[0]);
  }
  REQUIRE_THAT(low, WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(high, WithinAbs(13.0 / 3.0, 1e-12));
}

TEST_CASE("A further search finds a large site behind a small one", "[radical]") {
  // The planes of the second and of the third site lie at 2 and at 1.9 before the
  // first one. The third one reaches over the second, which has no point.
  const Frame frame{{20.0, 6.0, 6.0},
                    {{2.0, 1.0, 1.0}, {6.0, 1.0, 1.0}, {7.0, 1.0, 1.0}},
                    {0.5, 0.5, 2.5}};
  // A search within 4.5 of the first site finds the second alone.
  for (const double seed : {0.0, 4.5}) {
    CAPTURE(seed);
    const auto cells = cellsOf(frame, seed);
    REQUIRE(requirePowerCells(frame, cells) == 1);
    REQUIRE_THAT(cells.volumes[0], WithinAbs(36.0 * 9.2, 1e-10));
    REQUIRE_THAT(cells.volumes[2], WithinAbs(36.0 * 10.8, 1e-10));
  }
}

TEST_CASE("Two radii move the hexagons of a caesium chloride lattice", "[radical]") {
  // The cell of a site is the cube between its equals cut by |x| + |y| + |z| < t
  // with t = 3 a / 4 + (r^2 - s^2) / a, where s is the radius of the other kind.
  const double a = 4.0;
  const double radii[2] = {1.4, 1.1};
  Frame frame;
  frame.box = {3.0 * a, 3.0 * a, 3.0 * a};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      for (int k = 0; k < 3; ++k) {
        for (const int kind : {0, 1}) {
          const double half = 0.5 * kind;
          frame.sites.push_back({a * (i + half), a * (j + half), a * (k + half)});
          frame.radii.push_back(radii[kind]);
        }
      }
    }
  }
  const auto cells = cellsOf(frame);
  REQUIRE(requirePowerCells(frame, cells) == 0);
  for (std::size_t site = 0; site < frame.sites.size(); ++site) {
    const double own = radii[site % 2];
    const double other = radii[1 - site % 2];
    const double t = 0.75 * a + (own - other) * (own + other) / a;
    const double h = t - 0.5 * a;
    REQUIRE_THAT(cells.volumes[site], WithinAbs(4.0 * t * t * t / 3.0 - 4.0 * h * h * h, 1e-10));
    int squares = 0;
    int hexagons = 0;
    for (const auto &[face, area] : facesOf(cells, site)) {
      if (static_cast<std::size_t>(face.first) % 2 == site % 2) {
        ++squares;
        REQUIRE_THAT(area, WithinAbs(2.0 * h * h, 1e-10));
      } else {
        ++hexagons;
        REQUIRE_THAT(area, WithinAbs(std::sqrt(3.0) / 2.0 * (t * t - 3.0 * h * h), 1e-10));
      }
    }
    REQUIRE(squares == 6);
    REQUIRE(hexagons == 8);
  }
}

TEST_CASE("Radical facets weight the bond order", "[radical]") {
  SECTION("as the ordinary facets do when the radii are equal") {
    for (const Box &box : {Box{12.0, 13.0, 11.0}, Box{12.0, 11.0, 13.0, 4.0, -3.0, 5.0}}) {
      const Frame frame = randomFrame(box, 100, 0.0, 71);
      const Cloud cloud = cloudOf(frame);
      const auto weights = chill::facetWeights(cloud, chill::radicalCells(cloud, frame.radii));
      REQUIRE(weights.size() == frame.sites.size());
      for (const int degree : {3, 4, 6, 8}) {
        const auto radical = chill::steinhardtQlVoronoi(cloud, weights, degree);
        const auto ordinary = chill::steinhardtQlVoronoi(cloud, 6.0, degree);
        double apart = 0.0;
        for (std::size_t site = 0; site < weights.size(); ++site) {
          apart = std::max(apart, std::fabs(radical.ql[site] - ordinary.ql[site]));
          apart = std::max(apart, std::fabs(radical.qlBar[site] - ordinary.qlBar[site]));
        }
        REQUIRE(apart < 1e-9);
      }
    }
  }
  SECTION("by the area that each radius leaves") {
    // Six neighbours along the axes add 1 and eight along the diagonals -2/3 to
    // the cubic harmonic of degree four, 1 and 16/9 to that of degree six.
    const double a = 4.0;
    const double radii[2] = {1.5, 1.0};
    const Frame frame{{a, a, a}, {{0.0, 0.0, 0.0}, {2.0, 2.0, 2.0}}, {radii[0], radii[1]}};
    const Cloud cloud = cloudOf(frame);
    const auto weights = chill::facetWeights(cloud, chill::radicalCells(cloud, frame.radii));
    double four[2] = {};
    double six[2] = {};
    for (std::size_t site = 0; site < 2; ++site) {
      const double t = 0.75 * a + (radii[site] - radii[1 - site]) * 2.5 / a;
      const double h = t - 0.5 * a;
      const double squares = 12.0 * h * h;
      const double hexagons = 4.0 * std::sqrt(3.0) * (t * t - 3.0 * h * h);
      four[site] = std::sqrt(7.0 / 12.0) * (squares - 2.0 / 3.0 * hexagons) / (squares + hexagons);
      six[site] = std::sqrt(0.125) * (squares + 16.0 / 9.0 * hexagons) / (squares + hexagons);
    }
    const auto three = chill::steinhardtQlVoronoi(cloud, weights, 3);
    const auto q4 = chill::steinhardtQlVoronoi(cloud, weights, 4);
    const auto q6 = chill::steinhardtQlVoronoi(cloud, weights, 6);
    for (std::size_t site = 0; site < 2; ++site) {
      REQUIRE(weights[site].certified);
      REQUIRE(weights[site].weights.size() == 14);
      REQUIRE_THAT(std::accumulate(weights[site].weights.begin(), weights[site].weights.end(), 0.0),
                   WithinAbs(1.0, 1e-14));
      REQUIRE_THAT(three.ql[site], WithinAbs(0.0, 1e-12));
      REQUIRE_THAT(q4.ql[site], WithinAbs(std::fabs(four[site]), 1e-12));
      REQUIRE_THAT(q6.ql[site], WithinAbs(six[site], 1e-12));
      // The site itself and its six equals, then the eight others.
      REQUIRE_THAT(q4.qlBar[site],
                   WithinAbs(std::fabs(7.0 * four[site] + 8.0 * four[1 - site]) / 15.0, 1e-12));
      REQUIRE_THAT(q6.qlBar[site],
                   WithinAbs((7.0 * six[site] + 8.0 * six[1 - site]) / 15.0, 1e-12));
    }
  }
  SECTION("on the way from each neighbour image to the site") {
    // The orders themselves are the same for neighbours turned or mirrored.
    for (const auto &[name, frame] : mixedFrames()) {
      CAPTURE(name);
      const Cloud cloud = cloudOf(frame);
      const auto cells = chill::radicalCells(cloud, frame.radii);
      const auto weights = chill::facetWeights(cloud, cells);
      double apart = 0.0;
      for (std::size_t site = 0; site < frame.sites.size(); ++site) {
        const std::size_t first = cells.siteOffsets[site];
        const std::size_t last = cells.siteOffsets[site + 1];
        REQUIRE(weights[site].neighbours.size() == last - first);
        REQUIRE(weights[site].displacements.size() == last - first);
        for (std::size_t f = first; f < last; ++f) {
          REQUIRE(weights[site].neighbours[f - first] == cells.neighbours[f]);
          const int *shift = cells.shifts.data() + 3 * f;
          const Vec3 image = plus(frame.sites[static_cast<std::size_t>(cells.neighbours[f])],
                                  frame.box.at(shift[0], shift[1], shift[2]));
          const Vec3 off = minus(plus(image, weights[site].displacements[f - first]),
                                 frame.sites[site]);
          apart = std::max(apart, std::sqrt(dot(off, off)));
        }
      }
      REQUIRE(apart < 1e-12);
    }
  }
  SECTION("and a site without a cell has none") {
    const Frame frame{{4.0, 4.0, 4.0}, {{0.0, 0.0, 0.0}, {2.0, 2.0, 2.0}}, {3.5, 0.1}};
    const Cloud cloud = cloudOf(frame);
    const auto weights = chill::facetWeights(cloud, chill::radicalCells(cloud, frame.radii));
    REQUIRE(weights[0].neighbours == std::vector<int>(6, 0));
    REQUIRE(weights[1].neighbours.empty());
    const auto q6 = chill::steinhardtQlVoronoi(cloud, weights, 6);
    REQUIRE_THAT(q6.ql[0], WithinAbs(std::sqrt(0.125), 1e-12));
    REQUIRE(q6.ql[1] == 0.0);
  }
  SECTION("only from the finished cells of the frame") {
    const Frame frame = randomFrame({12.0, 13.0, 11.0}, 20, 1.0, 72);
    const Cloud cloud = cloudOf(frame);
    const Cloud fewer = cloudOf(randomFrame({12.0, 13.0, 11.0}, 19, 1.0, 72));
    auto cells = cellsOf(frame);
    REQUIRE_THROWS_AS(chill::facetWeights(fewer, cells), std::invalid_argument);
    cells.complete = false;
    REQUIRE_THROWS_AS(chill::facetWeights(cloud, cells), std::invalid_argument);
  }
}

TEST_CASE("Mixed radii give every point to the site of least power", "[radical]") {
  int swallowed = 0;
  for (const auto &[name, frame] : mixedFrames()) {
    CAPTURE(name);
    swallowed += requirePowerCells(frame, cellsOf(frame));
  }
  REQUIRE(swallowed > 0);
}

TEST_CASE("A site in the cell of a larger one has no cell and changes no other", "[radical]") {
  Frame frame = randomFrame({12.0, 13.0, 11.0, 2.0, 0.0, -3.0}, 70, 0.8, 21);
  frame.radii[5] = 2.5;
  const auto before = cellsOf(frame);
  REQUIRE(requirePowerCells(frame, before) == 0);
  const std::size_t added = frame.sites.size();
  SECTION("beside it") {
    frame.sites.push_back(plus(frame.sites[5], {0.2, -0.1, 0.1}));
    frame.radii.push_back(0.3);
  }
  SECTION("at the same place") {
    frame.sites.push_back(frame.sites[5]);
    frame.radii.push_back(2.4999);
  }
  SECTION("at the same place in another image") {
    frame.sites.push_back(plus(frame.sites[5], frame.box.at(1.0, -1.0, 0.0)));
    frame.radii.push_back(0.0);
  }
  const auto after = cellsOf(frame);
  REQUIRE(after.complete);
  REQUIRE(after.volumes[added] == 0.0);
  REQUIRE(after.surfaceAreas[added] == 0.0);
  REQUIRE(after.siteOffsets[added] == after.siteOffsets[added + 1]);
  for (std::size_t site = 0; site < added; ++site) {
    REQUIRE_THAT(after.volumes[site], WithinAbs(before.volumes[site], 1e-10));
    const Faces here = facesOf(before, site);
    const Faces there = facesOf(after, site);
    REQUIRE(here.size() == there.size());
    for (const auto &[face, area] : here) {
      REQUIRE_THAT(there.at(face), WithinAbs(area, 1e-10));
    }
  }
}

TEST_CASE("One site far larger than the others keeps the whole box", "[radical]") {
  Frame frame = randomFrame({9.0, 10.0, 8.0, 3.0, -2.0, 1.0}, 40, 1.0, 22);
  for (const double radius : {30.0, 1e6, 1e150}) {
    frame.radii[7] = radius;
    const auto cells = cellsOf(frame);
    REQUIRE(cells.complete);
    REQUIRE_THAT(cells.volumes[7], WithinAbs(frame.box.volume(), 1e-9));
    for (std::size_t site = 0; site < frame.sites.size(); ++site) {
      if (site != 7) {
        REQUIRE(cells.volumes[site] == 0.0);
      }
    }
    for (const auto &[face, area] : facesOf(cells, 7)) {
      REQUIRE(face.first == 7);
      REQUIRE(area > 0.0);
    }
  }
}

TEST_CASE("Equal radii give the ordinary cells", "[radical]") {
  const auto compare = [](const Cloud &cloud, double volume) {
    const auto sites = static_cast<std::size_t>(cloud.nop);
    const double seed = 2.3 * std::cbrt(volume / static_cast<double>(sites));
    const auto ordinary = chill::voronoiPacked(cloud, seed);
    for (const double radius : {0.0, 1.3}) {
      requireAlike(chill::radicalCells(cloud, std::vector<double>(sites, radius)), ordinary);
    }
  };
  SECTION("in random frames") {
    for (const Box &box : {Box{12.0, 13.0, 11.0}, Box{12.0, 11.0, 13.0, 4.0, -3.0, 5.0},
                           Box{12.0, 12.0, 45.0, -5.0, 2.0, 1.0}}) {
      const Frame frame = randomFrame(box, 100, 0.0, 31);
      compare(cloudOf(frame), box.volume());
    }
  }
  SECTION("in lattices whose planes meet in one corner") {
    const std::vector<std::vector<Vec3>> bases{
        {{0.0, 0.0, 0.0}},
        {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}},
        {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}};
    const std::size_t expected[3] = {6, 14, 12};
    for (std::size_t basis = 0; basis < bases.size(); ++basis) {
      Frame frame;
      const double a = 3.7;
      frame.box = {3.0 * a, 3.0 * a, 3.0 * a};
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          for (int k = 0; k < 3; ++k) {
            for (const Vec3 &b : bases[basis]) {
              frame.sites.push_back({a * (i + b[0]), a * (j + b[1]), a * (k + b[2])});
            }
          }
        }
      }
      frame.radii.assign(frame.sites.size(), 1.1);
      const auto cells = cellsOf(frame);
      for (std::size_t site = 0; site < frame.sites.size(); ++site) {
        REQUIRE(facesOf(cells, site).size() == expected[basis]);
      }
      compare(cloudOf(frame), frame.box.volume());
    }
  }
  SECTION("in ice") {
    Cloud ice;
    ice = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, ice);
    REQUIRE(ice.nop == 128);
    compare(ice, ice.box[0] * ice.box[1] * ice.box[2]);
  }
}

TEST_CASE("One number added to every squared radius changes no cell", "[radical]") {
  Frame frame = randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 2.0, 41);
  const auto before = cellsOf(frame);
  for (double &radius : frame.radii) {
    radius = std::sqrt(radius * radius + 9.0);
  }
  requireAlike(before, cellsOf(frame));
}

TEST_CASE("The first search radius changes no radical cell", "[radical]") {
  for (const auto &[name, frame] : mixedFrames()) {
    CAPTURE(name);
    const auto cells = cellsOf(frame);
    for (const double seed : {0.5, 7.0, 25.0}) {
      CAPTURE(seed);
      requireAlike(cells, cellsOf(frame, seed));
    }
  }
}

TEST_CASE("Sites given in other images keep their radical cells", "[radical]") {
  Frame frame = randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 2.0, 51);
  const auto cells = cellsOf(frame);
  std::mt19937_64 source(52);
  std::vector<Shift> moved;
  for (Vec3 &site : frame.sites) {
    Shift by{};
    for (int &times : by) {
      times = static_cast<int>(source() % 7U) - 3;
    }
    moved.push_back(by);
    site = plus(site, frame.box.at(by[0], by[1], by[2]));
  }
  const auto after = cellsOf(frame);
  REQUIRE(after.complete);
  for (std::size_t site = 0; site < frame.sites.size(); ++site) {
    REQUIRE_THAT(after.volumes[site], WithinAbs(cells.volumes[site], 1e-9));
    const Faces there = facesOf(after, site);
    double apart = 0.0;
    for (const auto &[face, area] : facesOf(cells, site)) {
      const Shift &by = moved[static_cast<std::size_t>(face.first)];
      Shift shift = face.second;
      for (std::size_t k = 0; k < 3; ++k) {
        shift[k] += moved[site][k] - by[k];
      }
      const auto same = there.find({face.first, shift});
      apart = std::max(apart, std::fabs(area - (same == there.end() ? 0.0 : same->second)));
    }
    REQUIRE(apart < 1e-9);
  }
}

TEST_CASE("Radical cells are the same bytes from every number of threads", "[radical]") {
#ifdef SEAMS_HAS_OPENMP
  const int before = omp_get_max_threads();
  for (const auto &[name, frame] : mixedFrames()) {
    CAPTURE(name);
    omp_set_num_threads(1);
    const auto alone = cellsOf(frame);
    for (const int threads : {2, 3, 4, 8}) {
      CAPTURE(threads);
      omp_set_num_threads(threads);
      const auto cells = cellsOf(frame);
      omp_set_num_threads(before);
      requireSameBytes(alone, cells);
    }
  }
#else
  SKIP("the library has no threads");
#endif
}

TEST_CASE("Radical cells refuse what has no answer", "[radical]") {
  const double huge = std::numeric_limits<double>::max();
  const double infinite = std::numeric_limits<double>::infinity();
  const double none = std::numeric_limits<double>::quiet_NaN();
  Frame frame = randomFrame({12.0, 13.0, 11.0}, 20, 1.0, 61);
  const Cloud cloud = cloudOf(frame);
  const auto &radii = frame.radii;
  REQUIRE(chill::radicalCells(cloud, radii).complete);
  SECTION("radii") {
    REQUIRE_THROWS_AS(chill::radicalCells(cloud, {}), std::invalid_argument);
    REQUIRE_THROWS_AS(chill::radicalCells(cloud, std::vector<double>(19, 1.0)),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(chill::radicalCells(cloud, std::vector<double>(21, 1.0)),
                      std::invalid_argument);
    for (const double bad : {-1e-300, none, infinite, huge}) {
      auto wrong = radii;
      wrong[13] = bad;
      REQUIRE_THROWS_AS(chill::radicalCells(cloud, wrong), std::invalid_argument);
    }
  }
  SECTION("search radii") {
    for (const double bad : {-1.0, none, infinite}) {
      REQUIRE_THROWS_AS(chill::radicalCells(cloud, radii, bad), std::invalid_argument);
    }
  }
  SECTION("frames") {
    REQUIRE_THROWS_AS(chill::radicalCells(Cloud{}, {}), std::invalid_argument);
    Cloud open = cloud;
    open.box.clear();
    REQUIRE_THROWS_AS(chill::radicalCells(open, radii), std::invalid_argument);
    Cloud lost = cloud;
    lost.pts[3].y = none;
    REQUIRE_THROWS_AS(chill::radicalCells(lost, radii), std::invalid_argument);
  }
  SECTION("a box too thin for its height") {
    Frame thin = randomFrame({1.0, 1.0, 1e5}, 2, 0.1, 62);
    REQUIRE_THROWS_AS(cellsOf(thin), std::invalid_argument);
    // The cell of a lone site asks for no other image.
    thin.sites.pop_back();
    thin.radii.pop_back();
    REQUIRE_THAT(cellsOf(thin).volumes[0], WithinAbs(1e5, 1e-6));
  }
  SECTION("two equal sites at one place") {
    frame.sites[4] = plus(frame.sites[9], frame.box.at(0.0, 1.0, 0.0));
    frame.radii[4] = frame.radii[9];
    REQUIRE_THROWS_AS(cellsOf(frame), std::invalid_argument);
    frame.radii[4] = 0.5 * frame.radii[9];
    REQUIRE(cellsOf(frame).volumes[4] == 0.0);
  }
}
