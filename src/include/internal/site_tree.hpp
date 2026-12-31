//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#pragma once

#include <generic.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

// The sites of a periodic frame in a tree of boxes. The cell of a site at a
// surface reaches far into empty space, and a search for what cuts it there
// meets few boxes however the sites lie. This header is not installed.
namespace seams::sites {

using Vec3 = std::array<double, 3>;

inline double dot(const Vec3 &a, const Vec3 &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 minus(const Vec3 &a, const Vec3 &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline void addCross(Vec3 &sum, const Vec3 &a, const Vec3 &b) {
  sum[0] += a[1] * b[2] - a[2] * b[1];
  sum[1] += a[2] * b[0] - a[0] * b[2];
  sum[2] += a[0] * b[1] - a[1] * b[0];
}

// A lattice vector as whole multiples of the box vectors a = (lx, 0, 0),
// b = (xy, ly, 0) and c = (xz, yz, lz).
using Multiples = std::array<std::int64_t, 3>;

inline Vec3 latticeVector(const gen::FracBox &box, const Multiples &times) {
  const auto a = static_cast<double>(times[0]);
  const auto b = static_cast<double>(times[1]);
  const auto c = static_cast<double>(times[2]);
  return {a * box.lx + b * box.xy + c * box.xz, b * box.ly + c * box.yz,
          c * box.lz};
}

// The lattice of a box in vectors as short as it has them.
struct Lattice {
  struct Vector {
    Multiples times{};
    Vec3 vector{};
  };
  // The shortest that span it, the longest of them last.
  std::array<Vector, 3> basis{};
  // Every face of the lattice's own Voronoi cell lies halfway to one of these
  // or to its negative (euclidean_mic.hpp).
  std::array<Vector, 7> faces{};
  // Half the sum of the lengths of the basis: no point is farther from the
  // lattice.
  double covering = 0.0;
};

// Throws std::invalid_argument for a box that takes more than 2^30 multiples of
// a vector to reduce, or whose squared lengths no double holds.
Lattice latticeOf(const gen::FracBox &box);

// floor() of a number that an int holds; the library's function is a call.
inline int floorInt(double value) {
  const int towards = static_cast<int>(value);
  return towards - (static_cast<double>(towards) > value ? 1 : 0);
}

// Visits the layers of a stack from the nearest one on, as long as their
// squared distance is within left(), which may fall on the way. Layer n fills
// [n * thick - less, (n + 1) * thick + more], and layers with less than nothing
// more have gaps between them.
template <typename Left, typename Visit>
void outwards(double at, double thick, double less, double more,
              const Left &left, const Visit &visit) {
  int down = floorInt(at / thick);
  int up = down + 1;
  double below = std::max(0.0, at - up * thick - more);
  double above = std::max(0.0, up * thick - less - at);
  for (;;) {
    if (below <= above) {
      if (!(below * below <= left())) {
        return;
      }
      visit(down, below * below);
      below = std::max(0.0, at - down * thick - more);
      --down;
    } else {
      if (!(above * above <= left())) {
        return;
      }
      visit(up, above * above);
      ++up;
      above = std::max(0.0, up * thick - less - at);
    }
  }
}

// An image of a site as the place of the site in the tree and the box vectors
// from there, with its vector from the site whose cell it may cut. The vector
// holds the rounding of the sites that the tree has moved.
struct Image {
  Vec3 vector{};
  std::size_t place = 0;
  Multiples times{};
};

// Images of sites as spans of places that are moved by the same box vectors,
// with the coordinates of all of them in one row.
struct Gathered {
  struct Span {
    std::size_t first = 0; // the place of its first site
    std::size_t begin = 0; // where that site stands in the row
    std::size_t end = 0;
    Multiples times{};
  };
  std::vector<Span> spans;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  // Of the search about one site.
  std::vector<double> squared;
  std::vector<std::size_t> within;
};

// The sites with their coordinates in one period of the lattice, which begins
// where the most room is between them. Each box is the smallest about its
// sites, and half of them, on one side across its longest edge, go into each of
// the two boxes in it. The boxes are numbered from 1 on, those in box n are 2 n
// and 2 n + 1, and the sites of a box are a span of places. Empty space belongs
// to no box. The order of the sites is a function of their coordinates and
// numbers alone.
class SiteTree {
public:
  // Three coordinates for each of one or more sites. Radii make the tree one of
  // spheres, `largest` the largest of them; without radii every site is a
  // point. Throws std::invalid_argument for a site more than 2^30 periods away
  // from the box or without a finite place, and for a box so thin that an int
  // does not count the periods in reach.
  SiteTree(const gen::FracBox &box, const Lattice &lattice,
           std::span<const double> xyz, std::span<const double> radii = {},
           double largest = 0.0);

  [[nodiscard]] std::size_t sites() const { return site_.size(); }
  // The last boxes, the places of their sites, the box that holds a place, and
  // the edge of the cube that a site there has for itself.
  [[nodiscard]] std::size_t leaves() const { return leaves_; }
  [[nodiscard]] std::pair<std::size_t, std::size_t>
  places(std::size_t leaf) const {
    return {firstOf(leaf, leaves_, site_.size()),
            firstOf(leaf + 1, leaves_, site_.size())};
  }
  [[nodiscard]] std::size_t leaf(std::size_t place) const {
    return ((place + 1) * leaves_ - 1) / site_.size();
  }
  [[nodiscard]] double spacing(std::size_t leaf) const {
    return spacing_[leaf];
  }
  [[nodiscard]] int site(std::size_t place) const { return site_[place]; }
  [[nodiscard]] std::size_t place(std::size_t site) const {
    return place_[site];
  }
  [[nodiscard]] double radius(std::size_t place) const {
    return radius_[place];
  }
  // By how much the squared radius lies under the largest one.
  [[nodiscard]] double below(std::size_t place) const { return below_[place]; }

  // Every image within the radius about any site of a last box, among others.
  // Throws std::invalid_argument when more than 2^24 periods are in reach.
  void gather(std::size_t leaf, double radius, Gathered &found) const;

  // Calls take(image, squared length) for every image within the radius about a
  // site, those of the site itself too, out of those gathered for its box.
  template <typename Take>
  void near(std::size_t place, double radius, Gathered &found,
            const Take &take) const {
    const Vec3 own{x_[place], y_[place], z_[place]};
    const std::size_t many = found.x.size();
    found.squared.resize(many);
    found.within.resize(many);
    for (std::size_t k = 0; k < many; ++k) {
      const double dx = found.x[k] - own[0];
      const double dy = found.y[k] - own[1];
      const double dz = found.z[k] - own[2];
      found.squared[k] = dx * dx + dy * dy + dz * dz;
    }
    const double most = radius * radius;
    std::size_t count = 0;
    for (std::size_t k = 0; k < many; ++k) {
      found.within[count] = k;
      count += static_cast<std::size_t>(found.squared[k] <= most);
    }
    auto span = found.spans.begin();
    for (std::size_t n = 0; n < count; ++n) {
      const std::size_t k = found.within[n];
      while (k >= span->end) {
        ++span;
      }
      const std::size_t other = span->first + (k - span->begin);
      if (other != place || found.squared[k] > 0.0) {
        take(Image{{found.x[k] - own[0], found.y[k] - own[1],
                    found.z[k] - own[2]},
                   other,
                   span->times},
             found.squared[k]);
      }
    }
  }

  // The image that cuts a corner of the cell of a site deepest, of those that
  // known(image) is false for. Images of the site itself count too. The power
  // of the corner is |corner|^2 - r^2 for the site, and an image with less of
  // it, whose plane the corner then lies beyond, is nearer to the corner than
  // sqrt(|corner|^2 + r_max^2 - r^2). Of the images of one site the nearest has
  // the least power, and no point is farther than `covering` from it. Throws
  // std::invalid_argument when more than 2^24 periods are in reach.
  template <typename Known>
  bool cutting(std::size_t place, const Vec3 &corner, double covering,
               double slack, const Known &known, Image &found) const {
    const Vec3 own{x_[place], y_[place], z_[place]};
    const double radius = radius_[place];
    const Vec3 at{own[0] + corner[0], own[1] + corner[1], own[2] + corner[2]};
    const double level = dot(corner, corner) + below_[place];
    const double farthest = std::min(std::sqrt(level), covering);
    const double margin = 4.0 * slack * (farthest + slack) +
                          8.0 * std::numeric_limits<double>::epsilon() * level;
    const double most = covering * covering + margin;
    double bound = level + margin;
    double deepest = 0.0;
    const auto left = [&](double least) {
      return std::min(bound - least, most);
    };
    around(at, at, left,
           [&](std::size_t first, std::size_t last,
               const std::array<int, 3> &periods, const Vec3 &moved) {
             const Vec3 from = minus(at, moved);
             for (std::size_t k = first; k < last; ++k) {
               const double dx = x_[k] - from[0];
               const double dy = y_[k] - from[1];
               const double dz = z_[k] - from[2];
               if (!(dx * dx + dy * dy + dz * dz + below_[k] < bound)) {
                 continue;
               }
               const Image image{{x_[k] - own[0] + moved[0],
                                  y_[k] - own[1] + moved[1],
                                  z_[k] - own[2] + moved[2]},
                                 k,
                                 inBox(periods)};
               const double squared = dot(image.vector, image.vector);
               const double depth = dot(image.vector, corner) -
                                    0.5 * (squared + (radius - radius_[k]) *
                                                         (radius + radius_[k]));
               if (depth > deepest && depth * depth > slack * slack * squared &&
                   !known(image)) {
                 deepest = depth;
                 found = image;
                 bound = level - 2.0 * depth + margin;
               }
             }
           });
    return deepest > 0.0;
  }

  // The shift of an image in box vectors, from the site at `place` as it was
  // given. Throws std::invalid_argument for one that no int holds.
  [[nodiscard]] std::array<int, 3> shift(std::size_t place,
                                         const Image &image) const {
    const Multiples &here = given_[place];
    const Multiples &there = given_[image.place];
    std::array<int, 3> shift{};
    for (std::size_t k = 0; k < 3; ++k) {
      const std::int64_t times = image.times[k] - there[k] + here[k];
      shift[k] = static_cast<int>(times);
      if (shift[k] != times) {
        tooFar();
      }
    }
    return shift;
  }

private:
  // A search that meets more periods than this ends without an answer.
  static constexpr std::size_t kMostPeriods = 16777216;

  // A site while the tree is made.
  struct Site {
    Vec3 at{};
    double below = 0.0;
    std::array<int, 3> turns{};
    int number = 0;
  };
  // The smallest box about its sites, and the least of their below_.
  struct alignas(64) Box {
    Vec3 low{};
    Vec3 high{};
    double least = 0.0;

    // Squared distance from the box between two corners.
    [[nodiscard]] double gap(const Vec3 &from, const Vec3 &to) const {
      const double dx =
          std::max(std::max(low[0] - to[0], from[0] - high[0]), 0.0);
      const double dy =
          std::max(std::max(low[1] - to[1], from[1] - high[1]), 0.0);
      const double dz =
          std::max(std::max(low[2] - to[2], from[2] - high[2]), 0.0);
      return dx * dx + dy * dy + dz * dz;
    }
  };
  // A box that a descent passes by, and its gap.
  struct Passed {
    double gap;
    std::size_t box;
  };

  // The first place of box `number` of the `many` boxes that share all the
  // sites.
  static std::size_t firstOf(std::size_t number, std::size_t many,
                             std::size_t sites) {
    return number * sites / many;
  }
  [[noreturn]] static void tooFar();
  [[noreturn]] static void tooThin();
  static Box about(std::span<const Site> sites);
  // How many sites the box with this number holds.
  [[nodiscard]] std::size_t sitesOf(std::size_t box) const;
  // The axis of the longest edge of a box, across which it is halved.
  static std::size_t longest(const Box &box);
  void bound(std::vector<Site> &loose, std::size_t box);
  [[nodiscard]] double spacingIn(std::size_t box, double most) const;
  void turn();

  [[nodiscard]] Vec3 period(const std::array<int, 3> &times) const {
    Vec3 sum{};
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t n = 0; n < 3; ++n) {
        sum[n] += times[k] * axes_[k].vector[n];
      }
    }
    return sum;
  }
  [[nodiscard]] Multiples inBox(const std::array<int, 3> &times) const {
    Multiples sum{};
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t n = 0; n < 3; ++n) {
        sum[n] += times[k] * axes_[k].times[n];
      }
    }
    return sum;
  }

  // Calls visit(first, last) for the spans of the last boxes that hold every
  // site within sqrt(left(b)) of the box between two corners, the nearer half
  // of a box first. No site of the span has less than b in below_.
  template <typename Left, typename Visit>
  void descend(const Vec3 &low, const Vec3 &high, const Left &left,
               const Visit &visit) const {
    std::array<Passed, 64> waiting;
    std::size_t count = 0;
    std::size_t box = 1;
    if (!(boxes_[1].gap(low, high) <= left(boxes_[1].least))) {
      return;
    }
    const std::size_t sites = site_.size();
    for (;;) {
      if (box >= leaves_) {
        const std::size_t number = box - leaves_;
        visit(firstOf(number, leaves_, sites),
              firstOf(number + 1, leaves_, sites));
      } else {
        std::size_t next = 2 * box;
        std::size_t other = next + 1;
        double gap = boxes_[next].gap(low, high);
        double away = boxes_[other].gap(low, high);
        if (away < gap) {
          std::swap(next, other);
          std::swap(gap, away);
        }
        const bool enters = gap <= left(boxes_[next].least);
        const bool waits = away <= left(boxes_[other].least);
        if (enters) {
          waiting[count] = {away, other};
          count += waits ? 1 : 0;
          box = next;
          continue;
        }
        if (waits) {
          box = other;
          continue;
        }
      }
      for (;;) {
        if (count == 0) {
          return;
        }
        --count;
        box = waiting[count].box;
        if (waiting[count].gap <= left(boxes_[box].least)) {
          break;
        }
      }
    }
  }

  // Calls visit(first, last, periods, their sum) for spans of sites that hold
  // every image within sqrt(left(b)) of the box between two corners, the nearer
  // periods first. No site of the span has less than b in below_.
  template <typename Left, typename Visit>
  void around(const Vec3 &low, const Vec3 &high, const Left &left,
              const Visit &visit) const {
    // The middle of that box and half its width along the turned axes.
    Vec3 to{};
    Vec3 half{};
    for (std::size_t k = 0; k < 3; ++k) {
      to[k] = -low_[k];
      for (std::size_t n = 0; n < 3; ++n) {
        to[k] += 0.5 * turned_[k][n] * (low[n] + high[n]);
        half[k] += 0.5 * std::fabs(turned_[k][n]) * (high[n] - low[n]);
      }
    }
    std::size_t met = 0;
    const auto count = [&met] {
      if (++met > kMostPeriods) {
        tooThin();
      }
    };
    const auto layers = [&](std::size_t axis, double at, const auto &within,
                            const auto &enter) {
      outwards(at, lean_[axis][axis], half[axis], more_[axis] + half[axis],
               within, [&](int layer, double squared) {
                 count();
                 enter(layer, squared);
               });
    };
    const auto any = [&] { return left(0.0); };
    layers(2, to[2], any, [&](int third, double above) {
      layers(
          1, to[1] - third * lean_[2][1], [&] { return any() - above; },
          [&](int second, double aside) {
            layers(
                0, to[0] - third * lean_[2][0] - second * lean_[1][0],
                [&] { return any() - above - aside; },
                [&](int first, double) {
                  const std::array<int, 3> periods{first, second, third};
                  const Vec3 moved = period(periods);
                  descend(minus(low, moved), minus(high, moved), left,
                          [&](std::size_t from, std::size_t end) {
                            visit(from, end, periods, moved);
                          });
                });
          });
    });
  }

  std::array<Lattice::Vector, 3> axes_; // of the period
  std::array<Vec3, 3> turned_{};
  std::array<Vec3, 3> lean_{}; // of vector k along turned axis m
  // Along each turned axis the lowest site, and by how much the sites of one
  // period reach farther than from there to the next period.
  Vec3 low_{};
  Vec3 more_{};
  std::size_t leaves_ = 1; // number of the first box that is not halved
  std::vector<Box> boxes_;
  std::vector<double> spacing_; // in each last box
  std::vector<double> x_;
  std::vector<double> y_;
  std::vector<double> z_;
  std::vector<double> below_;
  std::vector<double> radius_;
  std::vector<int> site_;
  std::vector<std::size_t> place_;
  // The box vectors from the site in the period to the site as given.
  std::vector<Multiples> given_;
};

} // namespace seams::sites
