// Copyright (c) d-SEAMS developers
// Periodic frames of sites with radii, and the checks that decide a whole
// tessellation of their box.
#pragma once

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <radical_cells.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace dseams_test::cells {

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

inline double dot(const Vec3 &a, const Vec3 &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 minus(const Vec3 &a, const Vec3 &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline Vec3 plus(const Vec3 &a, const Vec3 &b) {
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

inline Vec3 cross(const Vec3 &a, const Vec3 &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

// The box may begin anywhere: its corner moves no site.
inline Cloud cloudOf(const Frame &frame, const Vec3 &corner = {}) {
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
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, corner[0], corner[1], corner[2],
                                        box.lx, box.ly, box.lz, box.xy, box.xz,
                                        box.yz));
  return cloud;
}

inline chill::VoronoiPacked cellsOf(const Frame &frame, double seed = 0.0) {
  return chill::radicalCells(cloudOf(frame), frame.radii, seed);
}

// Every standard library draws the same numbers from these bits.
inline double draw(std::mt19937_64 &source) {
  return static_cast<double>(source() >> 11U) * 0x1p-53;
}

// Sites anywhere in the slab of the box between two heights along c.
inline Frame randomFrame(const Box &box, int sites, double largest,
                         unsigned seed, double low = 0.0, double high = 1.0) {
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
inline Faces facesOf(const chill::VoronoiPacked &cells, std::size_t site,
                     double share = 0.0) {
  Faces faces;
  for (std::size_t f = cells.siteOffsets[site]; f < cells.siteOffsets[site + 1];
       ++f) {
    if (cells.faceAreas[f] > share * cells.surfaceAreas[site]) {
      const Shift shift{cells.shifts[3 * f], cells.shifts[3 * f + 1],
                        cells.shifts[3 * f + 2]};
      faces[{cells.neighbours[f], shift}] += cells.faceAreas[f];
    }
  }
  return faces;
}

inline Vec3 cornerOf(const chill::VoronoiPacked &cells, std::size_t vertex) {
  return {cells.vertices[3 * vertex], cells.vertices[3 * vertex + 1],
          cells.vertices[3 * vertex + 2]};
}

// Squared distance to the nearest image. The two next images of each axis are
// tried beside the one that whole box vectors give.
inline double nearestSquared(const Box &box, const Vec3 &d) {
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

// How far areas and squared lengths in a box can be off by rounding.
inline double limitIn(const Box &box) {
  const double longest = std::max({box.lx, box.ly, box.lz});
  return std::max(1e-8, 64.0 * std::numeric_limits<double>::epsilon() *
                            longest * longest);
}

// Returns how many sites own no point. `everyCorner` compares each corner with
// every site, which takes long for many sites and does not hold for a box that
// leans far. Without it the cells are exact too: each lies between planes
// halfway to images of the sites, so none is too small, and together they fill
// the box, so none is too large.
inline int requirePowerCells(const Frame &frame,
                             const chill::VoronoiPacked &cells,
                             bool everyCorner = true) {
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
      const Shift shift{cells.shifts[3 * f], cells.shifts[3 * f + 1],
                        cells.shifts[3 * f + 2]};
      const auto other = static_cast<std::size_t>(j);
      const Vec3 image = minus(
          plus(frame.sites[other], frame.box.at(shift[0], shift[1], shift[2])),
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
    if (!everyCorner) {
      continue;
    }
    for (const Vec3 &corner : corners) {
      const Vec3 point = plus(frame.sites[i], corner);
      double power = std::numeric_limits<double>::infinity();
      for (std::size_t j = 0; j < sites; ++j) {
        power = std::min(
            power, nearestSquared(frame.box, minus(point, frame.sites[j])) -
                       frame.radii[j] * frame.radii[j]);
      }
      foreign = std::max(foreign, dot(corner, corner) - own - power);
    }
  }
  REQUIRE_THAT(filled, Catch::Matchers::WithinAbs(frame.box.volume(),
                                                  1e-9 * frame.box.volume()));
  const double limit = limitIn(frame.box);
  REQUIRE(offPlane < limit);
  REQUIRE(foreign < limit);
  REQUIRE(measured < limit);
  REQUIRE(inward == 0);
  REQUIRE(open == 0);
  int alone = 0;
  for (const auto &[pair, area] : areas) {
    const auto &[i, j, shift] = pair;
    const auto partner =
        areas.find({j, i, Shift{-shift[0], -shift[1], -shift[2]}});
    const double there = partner == areas.end() ? 0.0 : partner->second;
    alone += std::fabs(area - there) < limit ? 0 : 1;
  }
  REQUIRE(alone == 0);
  return swallowed;
}

// The same faces and volumes, but for faces that rounding can add or remove.
inline void requireAlike(const chill::VoronoiPacked &one,
                         const chill::VoronoiPacked &two, double limit = 1e-8) {
  REQUIRE(one.complete);
  REQUIRE(two.complete);
  REQUIRE(one.volumes.size() == two.volumes.size());
  double apart = 0.0;
  for (std::size_t site = 0; site < one.volumes.size(); ++site) {
    apart = std::max(apart, std::fabs(one.volumes[site] - two.volumes[site]));
    apart = std::max(
        apart, std::fabs(one.surfaceAreas[site] - two.surfaceAreas[site]));
    const Faces here = facesOf(one, site);
    const Faces there = facesOf(two, site);
    for (const auto &[face, area] : here) {
      const auto same = there.find(face);
      apart = std::max(
          apart, std::fabs(area - (same == there.end() ? 0.0 : same->second)));
    }
    for (const auto &[face, area] : there) {
      apart = std::max(apart, here.contains(face) ? 0.0 : area);
    }
  }
  REQUIRE(apart < limit);
}

inline void requireSameBytes(const chill::VoronoiPacked &one,
                             const chill::VoronoiPacked &two) {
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
inline std::vector<std::pair<std::string, Frame>> mixedFrames() {
  std::vector<std::pair<std::string, Frame>> frames;
  frames.emplace_back("orthorhombic",
                      randomFrame({12.0, 13.0, 11.0}, 90, 2.0, 11));
  frames.emplace_back(
      "tilted", randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 2.0, 12));
  frames.emplace_back(
      "tilted back",
      randomFrame({12.0, 11.0, 13.0, -6.0, 5.5, -5.0}, 90, 2.0, 13));
  frames.emplace_back("thin", randomFrame({3.0, 20.0, 19.0}, 70, 2.0, 14));
  frames.emplace_back(
      "thin and tilted",
      randomFrame({16.0, 3.0, 17.0, 1.2, -6.0, 1.4}, 60, 2.0, 15));
  frames.emplace_back("three sites",
                      randomFrame({5.0, 6.0, 4.5, 1.5, -1.0, 2.0}, 3, 1.5, 16));
  frames.emplace_back("layer",
                      randomFrame({12.0, 12.0, 60.0}, 90, 2.0, 17, 0.3, 0.5));
  frames.emplace_back(
      "tilted layer",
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

} // namespace dseams_test::cells
