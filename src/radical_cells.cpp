//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <radical_cells.hpp>

#include <generic.hpp>
#include <region_errors.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>
#include <vec3.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#define RGSAFEMATH_LANES_EACH "radical_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

namespace {

using Vec3 = std::array<double, 3>;

std::pair<int, int> splitCorners(const double *x, const double *y, const double *z, int n,
                                 const Vec3 &normal, double offset, double band, double *side,
                                 int *above) {
  RGSAFEMATH_LANES_PICK(seams::radical, splitCorners(x, y, z, n, normal[0], normal[1], normal[2],
                                                     offset, band, side, above))
}

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
// A corner lies on a plane when it is this near, in roundings of the longest
// length of the frame.
constexpr double kPlaneUlps = 32.0;
// A face with this share of the surface or less is a rounding, in units of
// epsilon.
constexpr double kFaceAreaUlps = 32.0;
// A cut whose outline does not close is made again with a slack this many
// times as large, this many times.
constexpr double kSlackGrowth = 64.0;
constexpr int kSlackSteps = 3;
// Distance of the corners that the first search allows for, in mean spacings.
constexpr double kFirstReach = 1.15;
// Up to this many candidates are ranked by comparing each with all others.
constexpr std::ptrdiff_t kFewCandidates = 128;
// Edge of the bins of the sites, in mean spacings.
constexpr double kBinSpacings = 1.7;
// A frame has at most this many bins for each site beside a few.
constexpr std::size_t kSiteBins = 8;
constexpr std::size_t kFewBins = 4096;
// A box vector has at most this many layers of bins, and at most this many lie
// within reach of a cell, so that an int numbers all that a walk meets.
constexpr double kMostLayers = 65536.0;
constexpr double kMostReached = 134217728.0;
// More images of a site than this within reach of its cell are refused.
constexpr double kMostImages = 16777216.0;
// A reduced box vector has at most this many times each box vector.
constexpr double kMostMultiples = 1073741824.0;
// A step of the reduction has to shorten the vectors by more than rounding.
constexpr double kShorter = 1.0 - 1e-12;

constexpr int kOwnImage = -1; // the neighbour is an image of the site itself
constexpr int kCube = -2;     // a face of the cube the lattice's cell is cut from

double dot(const Vec3 &a, const Vec3 &b) { return rgsafemath::geometry::dot3(a.data(), b.data()); }

Vec3 minus(const Vec3 &a, const Vec3 &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

void addCross(Vec3 &sum, const Vec3 &a, const Vec3 &b) {
  const auto n = rgsafemath::geometry::cross3(a[0], a[1], a[2], b[0], b[1], b[2]);
  sum[0] += n.x;
  sum[1] += n.y;
  sum[2] += n.z;
}

// Points x with x.normal <= offset stay.
struct Plane {
  Vec3 normal{};
  double offset = 0.0;
  int neighbour = kOwnImage;
  std::array<int, 3> shift{};
};

// A face of a cell: its plane, the span of its ring of corners, and a bit for each
// of them. Corners whose numbers are equal modulo 64 share a bit.
struct Face {
  std::size_t plane = 0;
  std::size_t begin = 0;
  std::size_t end = 0;
  std::uint64_t corners = 0;
};

std::uint64_t cornerBit(int corner) {
  return std::uint64_t{1} << (static_cast<unsigned>(corner) % 64U);
}

// A convex cell about a site at the origin. Every corner stands once in x, y and
// z. A number that no corner has holds NaN there, which lies on neither side of a
// plane. The ring of a face has its corners counterclockwise from outside. Rings
// and planes that no face uses any more stay where they are.
struct CellShape {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> rings;
  std::vector<Plane> planes;
  std::vector<Face> faces;

  [[nodiscard]] Vec3 corner(int at) const {
    const auto v = static_cast<std::size_t>(at);
    return {x[v], y[v], z[v]};
  }
  // Distance of the farthest corner.
  [[nodiscard]] double reach() const {
    return rgsafemath::sqrt_inline(
        rgsafemath::lanes::farthest(x.data(), y.data(), z.data(), static_cast<int>(x.size())));
  }
};

// The same cell without unused numbers, rings and planes.
CellShape packed(const CellShape &shape) {
  CellShape out;
  std::vector<int> number(shape.x.size(), -1);
  for (const Face &face : shape.faces) {
    Face kept{out.planes.size(), out.rings.size(), 0, 0};
    out.planes.push_back(shape.planes[face.plane]);
    for (std::size_t k = face.begin; k < face.end; ++k) {
      int &corner = number[static_cast<std::size_t>(shape.rings[k])];
      if (corner < 0) {
        corner = static_cast<int>(out.x.size());
        const Vec3 at = shape.corner(shape.rings[k]);
        out.x.push_back(at[0]);
        out.y.push_back(at[1]);
        out.z.push_back(at[2]);
      }
      out.rings.push_back(corner);
      kept.corners |= cornerBit(corner);
    }
    kept.end = out.rings.size();
    out.faces.push_back(kept);
  }
  return out;
}

// Cuts a cell by planes. A cut takes one side for each corner, and every face
// that holds the corner follows it, so the rings of a finished cut always close.
// The outline that the cut leaves on the plane is linked face by face; when it
// is not one loop, rounding has torn it. Only faces with a corner that goes are
// made anew, and they enter the cell once the outline has closed, so a torn cut
// leaves the cell as it was.
class Clipper {
public:
  enum class Cut { none, trimmed, empty, torn };

  // Takes a cell without unused numbers.
  void load(const CellShape &shape) {
    cell_ = shape;
    unused_.clear();
    follow_.assign(cell_.x.size(), kNone);
    crossed_.assign(cell_.x.size(), kNone);
    settled_.assign(cell_.x.size(), 0);
    reach_ = cell_.reach();
  }
  [[nodiscard]] const CellShape &shape() const { return cell_; }
  [[nodiscard]] double reach() const { return reach_; }
  // Corners that belong to the finished cell. A number that a cut gives to a new
  // corner is open again.
  [[nodiscard]] bool settled(std::size_t corner) const { return settled_[corner] != 0; }
  void settle(std::size_t corner) { settled_[corner] = 1; }

  Cut cut(const Plane &plane, double slack) {
    const std::size_t corners = cell_.x.size();
    const std::size_t room = (corners + 7) / 8 * 8;
    if (side_.size() < room) {
      side_.resize(room);
      above_.resize(room);
    }
    const auto [outside, inside] =
        splitCorners(cell_.x.data(), cell_.y.data(), cell_.z.data(), static_cast<int>(corners),
                     plane.normal, plane.offset, slack, side_.data(), above_.data());
    if (outside == 0) {
      return Cut::none;
    }
    if (inside == 0) {
      return Cut::empty;
    }
    gone_ = {above_.data(), static_cast<std::size_t>(outside)};
    std::uint64_t bits = 0;
    for (const int corner : gone_) {
      bits |= cornerBit(corner);
    }
    slack_ = slack;
    rings_.clear();
    trimmed_.clear();
    crossings_.clear();
    linked_.clear();
    bool closed = true;
    for (std::size_t f = 0; closed && f < cell_.faces.size(); ++f) {
      closed = (cell_.faces[f].corners & bits) == 0 || trim(f);
    }
    closed = closed && close();
    for (const int corner : linked_) {
      follow_[static_cast<std::size_t>(corner)] = kNone;
    }
    for (const Crossing &made : crossings_) {
      crossed_[static_cast<std::size_t>(made.stays)] = kNone;
    }
    if (!closed) {
      return Cut::torn;
    }
    finish(plane);
    return Cut::trimmed;
  }

private:
  static constexpr int kNone = -1;

  // A new corner on the edge from a corner that stays to one that goes.
  struct Crossing {
    int stays = kNone;
    int goes = kNone;
    int number = kNone;
    int before = kNone; // the crossing before it on an edge of the same corner
    Vec3 at{};
  };
  // The new ring of a face, as a span of rings_. A face without one is cut away.
  struct Trimmed {
    std::size_t face = 0;
    std::size_t begin = 0;
    std::size_t end = 0;
    std::uint64_t corners = 0;
  };

  [[nodiscard]] double side(int corner) const { return side_[static_cast<std::size_t>(corner)]; }

  // Makes the ring of what stays of a face.
  bool trim(std::size_t number) {
    const Face &face = cell_.faces[number];
    const int *ring = cell_.rings.data() + face.begin;
    const std::size_t size = face.end - face.begin;
    Trimmed made{number, rings_.size(), 0, 0};
    const auto keep = [&](int corner) {
      rings_.push_back(corner);
      made.corners |= cornerBit(corner);
    };
    bool goes = false;
    bool within = false;
    int leaves = 0;
    int out = kNone;
    int back = kNone;
    int from = ring[size - 1];
    double before = side(from);
    for (std::size_t k = 0; k < size; ++k) {
      const int to = ring[k];
      const double after = side(to);
      if (after > slack_) {
        goes = true;
        if (before <= slack_) {
          ++leaves;
          out = from;
          if (before < -slack_) {
            out = crossing(from, to);
            keep(out);
          }
        }
      } else {
        if (before > slack_) {
          back = to;
          if (after < -slack_) {
            back = crossing(to, from);
            keep(back);
          }
        }
        within = within || after < -slack_;
        keep(to);
      }
      from = to;
      before = after;
    }
    if (goes && within) {
      made.end = rings_.size();
      trimmed_.push_back(made);
      // The new face runs along this one in the other direction.
      return leaves == 1 && link(back, out);
    }
    rings_.resize(made.begin);
    if (!goes) {
      return true;
    }
    // The face is cut away. An edge it has on the plane bounds the new face, which
    // lies on the same side of that edge.
    trimmed_.push_back({number, 0, 0, 0});
    for (std::size_t k = 0; k < size; ++k) {
      const int next = ring[k + 1 == size ? 0 : k + 1];
      if (side(ring[k]) <= slack_ && side(next) <= slack_ && !link(ring[k], next)) {
        return false;
      }
    }
    return true;
  }

  // The new corner on an edge. Both faces of the edge ask for it.
  int crossing(int stays, int goes) {
    int &last = crossed_[static_cast<std::size_t>(stays)];
    for (int at = last; at != kNone; at = crossings_[static_cast<std::size_t>(at)].before) {
      const Crossing &known = crossings_[static_cast<std::size_t>(at)];
      if (known.goes == goes) {
        return known.number;
      }
    }
    const Vec3 from = cell_.corner(stays);
    const Vec3 to = cell_.corner(goes);
    const double near = side(stays);
    const double part = near / (near - side(goes));
    const std::size_t at = crossings_.size();
    const int number = at < unused_.size()
                           ? unused_[unused_.size() - 1 - at]
                           : static_cast<int>(cell_.x.size() + at - unused_.size());
    crossings_.push_back({stays, goes, number, last,
                          {from[0] + part * (to[0] - from[0]), from[1] + part * (to[1] - from[1]),
                           from[2] + part * (to[2] - from[2])}});
    last = static_cast<int>(at);
    if (static_cast<std::size_t>(number) >= follow_.size()) {
      follow_.push_back(kNone);
      crossed_.push_back(kNone);
    }
    return number;
  }

  bool link(int from, int to) {
    int &next = follow_[static_cast<std::size_t>(from)];
    if (next != kNone || from == to) {
      return false;
    }
    next = to;
    linked_.push_back(from);
    return true;
  }

  // The ring of the new face, when the links are one loop.
  bool close() {
    if (linked_.size() < 3) {
      return false;
    }
    outline_ = {0, rings_.size(), 0, 0};
    std::size_t steps = 0;
    int at = linked_.front();
    do {
      rings_.push_back(at);
      outline_.corners |= cornerBit(at);
      at = follow_[static_cast<std::size_t>(at)];
      ++steps;
    } while (at != kNone && at != linked_.front() && steps < linked_.size());
    outline_.end = rings_.size();
    return at == linked_.front() && steps == linked_.size();
  }

  void finish(const Plane &plane) {
    const std::size_t first = cell_.rings.size();
    cell_.rings.insert(cell_.rings.end(), rings_.begin(), rings_.end());
    // From the last face on, so that the face that takes the place of one cut away
    // has had its change.
    for (auto made = trimmed_.rbegin(); made != trimmed_.rend(); ++made) {
      if (made->begin == made->end) {
        cell_.faces[made->face] = cell_.faces.back();
        cell_.faces.pop_back();
      } else {
        const std::size_t old = cell_.faces[made->face].plane;
        cell_.faces[made->face] = {old, first + made->begin, first + made->end, made->corners};
      }
    }
    cell_.faces.push_back({cell_.planes.size(), first + outline_.begin, first + outline_.end,
                           outline_.corners});
    cell_.planes.push_back(plane);
    for (const Crossing &corner : crossings_) {
      const auto v = static_cast<std::size_t>(corner.number);
      if (v == cell_.x.size()) {
        cell_.x.push_back(corner.at[0]);
        cell_.y.push_back(corner.at[1]);
        cell_.z.push_back(corner.at[2]);
        settled_.push_back(0);
      } else {
        cell_.x[v] = corner.at[0];
        cell_.y[v] = corner.at[1];
        cell_.z[v] = corner.at[2];
        settled_[v] = 0;
      }
    }
    unused_.resize(unused_.size() - std::min(unused_.size(), crossings_.size()));
    for (const int corner : gone_) {
      const auto v = static_cast<std::size_t>(corner);
      cell_.x[v] = cell_.y[v] = cell_.z[v] = std::numeric_limits<double>::quiet_NaN();
      unused_.push_back(corner);
    }
    reach_ = cell_.reach();
  }

  CellShape cell_;
  std::vector<int> unused_; // numbers without a corner
  std::vector<char> settled_;
  double reach_ = 0.0;
  // The cut in hand.
  double slack_ = 0.0;
  std::vector<double> side_; // of each corner, positive outside
  std::vector<int> above_;   // the corners outside, and room behind them
  std::span<const int> gone_;
  std::vector<int> rings_;
  std::vector<Trimmed> trimmed_;
  std::vector<Crossing> crossings_;
  std::vector<int> crossed_; // the last crossing on an edge of each corner
  std::vector<int> follow_;  // the corner after it on the new face
  std::vector<int> linked_;  // corners that one follows
  Face outline_;            // the new face, as a span of rings_
};

// Cuts with a wider slack where rounding tears the outline.
Clipper::Cut cutClosed(Clipper &clipper, const Plane &plane, double slack) {
  auto made = clipper.cut(plane, slack);
  for (int step = 0; step < kSlackSteps && made == Clipper::Cut::torn; ++step) {
    slack *= kSlackGrowth;
    made = clipper.cut(plane, slack);
  }
  return made;
}

// A lattice vector as whole multiples of the box vectors a = (lx, 0, 0),
// b = (xy, ly, 0) and c = (xz, yz, lz).
using Multiples = std::array<std::int64_t, 3>;

Vec3 latticeVector(const gen::FracBox &box, const Multiples &times) {
  const auto a = static_cast<double>(times[0]);
  const auto b = static_cast<double>(times[1]);
  const auto c = static_cast<double>(times[2]);
  return seams::vec3::fromFractions(box, a, b, c);
}

double squaredLength(const gen::FracBox &box, const Multiples &times) {
  const Vec3 v = latticeVector(box, times);
  return dot(v, v);
}

Multiples plusTimes(const Multiples &a, double factor, const Multiples &b) {
  Multiples sum{};
  for (std::size_t k = 0; k < 3; ++k) {
    const double value = static_cast<double>(a[k]) + factor * static_cast<double>(b[k]);
    if (!(std::fabs(value) <= kMostMultiples)) {
      throw std::invalid_argument("Voronoi cells need a box whose vectors can be reduced");
    }
    sum[k] = static_cast<std::int64_t>(value);
  }
  return sum;
}

// Four vectors that sum to zero, three of them a basis of the lattice, no two at
// an acute angle: whole multiples shorten the box vectors, then Selling's steps
// open the acute angles. The squared lengths fall with every step.
std::array<Multiples, 4> obtuseVectors(const gen::FracBox &box) {
  std::array<Multiples, 4> base{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {}}};
  for (bool shorter = true; shorter;) {
    shorter = false;
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        if (i == j) {
          continue;
        }
        const Vec3 along = latticeVector(box, base[i]);
        const Vec3 other = latticeVector(box, base[j]);
        const double times = rgsafemath::round_inline(dot(along, other) / dot(along, along));
        if (times == 0.0) {
          continue;
        }
        const Multiples moved = plusTimes(base[j], -times, base[i]);
        if (squaredLength(box, moved) < kShorter * dot(other, other)) {
          base[j] = moved;
          shorter = true;
        }
      }
    }
  }
  base[3] = plusTimes(plusTimes(plusTimes({}, -1.0, base[0]), -1.0, base[1]), -1.0, base[2]);
  const auto total = [&](const std::array<Multiples, 4> &vectors) {
    double sum = 0.0;
    for (const Multiples &times : vectors) {
      sum += squaredLength(box, times);
    }
    return sum;
  };
  for (;;) {
    double most = 0.0;
    std::size_t turned = 0;
    std::size_t fixed = 0;
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t j = i + 1; j < 4; ++j) {
        const double product = dot(latticeVector(box, base[i]), latticeVector(box, base[j]));
        if (product > most) {
          most = product;
          turned = i;
          fixed = j;
        }
      }
    }
    if (most == 0.0) {
      return base;
    }
    std::array<Multiples, 4> opened = base;
    for (std::size_t k = 0; k < 4; ++k) {
      if (k == turned) {
        opened[k] = plusTimes({}, -1.0, base[turned]);
      } else if (k != fixed) {
        opened[k] = plusTimes(base[k], 1.0, base[turned]);
      }
    }
    if (!(total(opened) < kShorter * total(base))) {
      return base;
    }
    base = opened;
  }
}

// The Voronoi cell of the lattice itself. Its faces lie halfway to the sums of
// one or two of the obtuse vectors and to their negatives (Conway and Sloane,
// Proc. R. Soc. Lond. A 436, 55, 1992).
CellShape latticeCell(const gen::FracBox &box, const std::array<Multiples, 4> &base,
                      double slack) {
  double half = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    half += rgsafemath::sqrt_inline(squaredLength(box, base[i]));
  }
  // Half the sum of the lengths of a basis bounds the cell.
  half *= 0.75;
  CellShape cube;
  for (int corner = 0; corner < 8; ++corner) {
    cube.x.push_back((corner & 1) != 0 ? half : -half);
    cube.y.push_back((corner & 2) != 0 ? half : -half);
    cube.z.push_back((corner & 4) != 0 ? half : -half);
  }
  cube.rings = {0, 4, 6, 2, 1, 3, 7, 5, 0, 1, 5, 4, 2, 6, 7, 3, 0, 2, 3, 1, 4, 5, 7, 6};
  for (std::size_t side = 0; side < 6; ++side) {
    Plane plane;
    plane.normal[side / 2] = side % 2 == 0 ? -1.0 : 1.0;
    plane.offset = half;
    plane.neighbour = kCube;
    cube.planes.push_back(plane);
    Face face{side, 4 * side, 4 * side + 4, 0};
    for (std::size_t k = face.begin; k < face.end; ++k) {
      face.corners |= cornerBit(cube.rings[k]);
    }
    cube.faces.push_back(face);
  }
  Clipper clipper;
  clipper.load(cube);
  std::array<Multiples, 7> sums{base[0], base[1], base[2], base[3]};
  for (std::size_t i = 1; i < 4; ++i) {
    sums[3 + i] = plusTimes(base[0], 1.0, base[i]);
  }
  for (const Multiples &sum : sums) {
    for (const double sign : {1.0, -1.0}) {
      const Multiples times = plusTimes({}, sign, sum);
      const Vec3 v = latticeVector(box, times);
      const double length = rgsafemath::sqrt_inline(dot(v, v));
      Plane plane;
      plane.normal = {v[0] / length, v[1] / length, v[2] / length};
      plane.offset = 0.5 * length;
      plane.shift = {static_cast<int>(times[0]), static_cast<int>(times[1]),
                     static_cast<int>(times[2])};
      const auto made = cutClosed(clipper, plane, slack);
      if (made == Clipper::Cut::empty || made == Clipper::Cut::torn) {
        throw std::invalid_argument("the box has no Voronoi cell that can be closed");
      }
    }
  }
  CellShape shape = packed(clipper.shape());
  for (const Plane &plane : shape.planes) {
    if (plane.neighbour == kCube) {
      throw std::invalid_argument("the box has no Voronoi cell that can be closed");
    }
  }
  return shape;
}

// floor() of a number that an int holds; the library's function is a call.
int floorInt(double value) {
  const int towards = static_cast<int>(value);
  return towards - (static_cast<double>(towards) > value ? 1 : 0);
}

// Visits the layers of a stack from the nearest one on, as long as their squared
// distance is within left(), which may fall on the way. Layer n fills
// [n * thick, (n + 1) * thick + more].
template <typename Left, typename Visit>
void outwards(double at, double thick, double more, const Left &left, const Visit &visit) {
  int down = floorInt(at / thick);
  int up = down + 1;
  double below = std::max(0.0, at - up * thick - more);
  double above = up * thick - at;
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
      above = up * thick - at;
    }
  }
}

// An image of a site as the place of the site in the bins and the periods from
// there, with its vector from the site whose cell it may cut.
struct Image {
  Vec3 vector{};
  std::size_t place = 0;
  std::array<int, 3> times{};
};

// The sites of a frame in the order of bins, with their coordinates in one period
// of the lattice. The bins divide the three shortest of its obtuse vectors, and a
// row of them runs along the first, so the images within a ball are a few spans of
// sites, each moved by whole periods. Layers of bins without a site take no room.
class SiteBins {
public:
  // `largest` is the largest of the radii, `covering` the reach of the lattice's cell.
  SiteBins(const gen::FracBox &box, const std::array<Multiples, 4> &obtuse,
           const std::vector<double> &xyz, std::span<const double> radii, double largest,
           double covering)
      : x_(radii.size()), y_(radii.size()), z_(radii.size()), below_(radii.size()),
        radius_(radii.size()), site_(radii.size()), turns_(radii.size()) {
    const std::size_t sites = radii.size();
    // Any three of the four vectors are a basis.
    const auto longer = [&](const Multiples &a, const Multiples &b) {
      return squaredLength(box, a) < squaredLength(box, b);
    };
    const auto longest = std::max_element(obtuse.begin(), obtuse.end(), longer);
    for (auto from = obtuse.begin(); auto &axis : axes_) {
      from += from == longest ? 1 : 0;
      axis.multiples = *from++;
      axis.vector = latticeVector(box, axis.multiples);
      axis.part.resize(sites);
      axis.turns.resize(sites);
    }
    for (std::size_t k = 0; k < 3; ++k) {
      Vec3 across{};
      addCross(across, axes_[(k + 1) % 3].vector, axes_[(k + 2) % 3].vector);
      const double volume = dot(across, axes_[k].vector);
      const double periods =
          covering * rgsafemath::sqrt_inline(dot(across, across)) / std::fabs(volume);
      axes_[k].most = std::fmin(kMostLayers, std::fmax(kMostReached / (periods + 1.0), 1.0));
      for (std::size_t site = 0; site < sites; ++site) {
        const Vec3 at = minus({xyz[3 * site], xyz[3 * site + 1], xyz[3 * site + 2]},
                              {box.ox, box.oy, box.oz});
        const double times = dot(across, at) / volume;
        if (!(std::fabs(times) <= kMostMultiples)) {
          throw std::invalid_argument("a site is too many periods away from the box");
        }
        axes_[k].turns[site] = floorInt(times);
        axes_[k].part[site] = times - axes_[k].turns[site];
      }
    }
    divide(rgsafemath::cbrt_certified(box.lx) * rgsafemath::cbrt_certified(box.ly) *
           rgsafemath::cbrt_certified(box.lz) /
           rgsafemath::cbrt_certified(static_cast<double>(sites)));
    // The walk leaves out an empty slab at the least cost, an empty row at the next.
    std::stable_sort(axes_.begin(), axes_.end(), [](const Axis &a, const Axis &b) {
      return static_cast<double>(a.used.back()) * static_cast<double>(b.layers()) >
             static_cast<double>(b.used.back()) * static_cast<double>(a.layers());
    });
    turn();
    count();
    std::exclusive_scan(begin_.begin(), begin_.end(), begin_.begin(), std::uint32_t{0});
    const std::size_t cellsUsed = axes_[0].used.back();
    least_.assign((begin_.size() - 1) / cellsUsed, std::numeric_limits<double>::infinity());
    for (std::size_t site = 0; site < sites; ++site) {
      const std::size_t bin = binOf(site);
      const std::size_t place = begin_[bin]++;
      turns_[place] = {axes_[0].turns[site], axes_[1].turns[site], axes_[2].turns[site]};
      const Vec3 moved = period(turns_[place]);
      x_[place] = xyz[3 * site] - box.ox - moved[0];
      y_[place] = xyz[3 * site + 1] - box.oy - moved[1];
      z_[place] = xyz[3 * site + 2] - box.oz - moved[2];
      radius_[place] = radii[site];
      below_[place] = (largest - radii[site]) * (largest + radii[site]);
      least_[bin / cellsUsed] = std::min(least_[bin / cellsUsed], below_[place]);
      site_[place] = static_cast<int>(site);
    }
    // Each entry has moved on to the start of the next bin.
    std::copy_backward(begin_.begin(), begin_.end() - 1, begin_.end());
    begin_.front() = 0;
    for (Axis &axis : axes_) {
      axis.part = {};
      axis.turns = {};
    }
  }

  // Edge of the cube that a site has for itself where the sites are.
  [[nodiscard]] double spacing() const { return spacing_; }
  [[nodiscard]] int site(std::size_t place) const { return site_[place]; }
  [[nodiscard]] double radius(std::size_t place) const { return radius_[place]; }
  // By how much the squared radius lies under the largest one.
  [[nodiscard]] double below(std::size_t place) const { return below_[place]; }

  // Images of each site that a ball of this radius can reach.
  [[nodiscard]] double images(double radius) const {
    double count = 1.0;
    for (std::size_t k = 0; k < 3; ++k) {
      count *= 2.0 * radius / lean_[k][k] + 1.0;
    }
    return count;
  }

  // Calls take(image, squared length) for every image of another site within the
  // radius about a site.
  template <typename Take>
  void near(std::size_t place, double radius, const Take &take) const {
    const Vec3 own{x_[place], y_[place], z_[place]};
    const double most = radius * radius;
    around(own, [&](double) { return most; },
           [&](std::size_t first, std::size_t last, const std::array<int, 3> &times) {
             const Vec3 moved = period(times);
             constexpr std::size_t block = 64;
             std::array<int, block> at;
             std::array<double, block> x, y, z, squared;
             for (; first < last; first += block) {
               const int found = rgsafemath::lanes::within(
                   own[0] - moved[0], own[1] - moved[1], own[2] - moved[2], x_.data() + first,
                   y_.data() + first, z_.data() + first,
                   static_cast<int>(std::min(block, last - first)), -1.0, most,
                   {at.data(), x.data(), y.data(), z.data(), squared.data(), block});
               for (std::size_t k = 0; k < static_cast<std::size_t>(found); ++k) {
                 const std::size_t other = first + static_cast<std::size_t>(at[k]);
                 if (other != place) {
                   take(Image{{-x[k], -y[k], -z[k]}, other, times}, squared[k]);
                 }
               }
             }
           });
  }

  // The image that cuts a corner of the cell of a site deepest, of those that
  // known(image) is false for. The power of the corner is |corner|^2 - r^2 for the
  // site, and an image with less of it, whose plane the corner then lies beyond,
  // is nearer to the corner than sqrt(|corner|^2 + r_max^2 - r^2). Of the images of
  // one site the nearest has the least power, and it is no farther than `covering`.
  template <typename Known>
  bool cutting(std::size_t place, const Vec3 &corner, double covering, double slack,
               const Known &known, Image &found) const {
    const Vec3 own{x_[place], y_[place], z_[place]};
    const double radius = radius_[place];
    const Vec3 at{own[0] + corner[0], own[1] + corner[1], own[2] + corner[2]};
    const double level = dot(corner, corner) + below_[place];
    const double farthest = std::min(rgsafemath::sqrt_inline(level), covering);
    const double margin = 4.0 * slack * (farthest + slack) + 8.0 * kEpsilon * level;
    const double most = covering * covering + margin;
    double bound = level + margin;
    double deepest = 0.0;
    around(at, [&](double least) { return std::min(bound - least, most); },
           [&](std::size_t first, std::size_t last, const std::array<int, 3> &times) {
             const Vec3 moved = period(times);
             const Vec3 from = minus(at, moved);
             for (std::size_t k = first; k < last; ++k) {
               const double dx = x_[k] - from[0];
               const double dy = y_[k] - from[1];
               const double dz = z_[k] - from[2];
               if (!(rgsafemath::geometry::squared3(dx, dy, dz) + below_[k] < bound) ||
                   k == place) {
                 continue;
               }
               const Image image{{x_[k] - own[0] + moved[0], y_[k] - own[1] + moved[1],
                                  z_[k] - own[2] + moved[2]},
                                 k,
                                 times};
               const double squared = dot(image.vector, image.vector);
               const double depth =
                   dot(image.vector, corner) -
                   0.5 * (squared + (radius - radius_[k]) * (radius + radius_[k]));
               if (depth > deepest && depth * depth > slack * slack * squared && !known(image)) {
                 deepest = depth;
                 found = image;
                 bound = level - 2.0 * depth + margin;
               }
             }
           });
    return deepest > 0.0;
  }

  // The shift of an image in box vectors, from the site at `place` as it was given.
  [[nodiscard]] std::array<int, 3> shift(std::size_t place, const Image &image) const {
    std::array<std::int64_t, 3> sum{};
    for (std::size_t k = 0; k < 3; ++k) {
      const std::int64_t times =
          std::int64_t{image.times[k]} - turns_[image.place][k] + turns_[place][k];
      for (std::size_t m = 0; m < 3; ++m) {
        sum[m] += times * axes_[k].multiples[m];
      }
    }
    std::array<int, 3> shift{};
    for (std::size_t m = 0; m < 3; ++m) {
      shift[m] = static_cast<int>(sum[m]);
      if (shift[m] != sum[m]) {
        throw std::invalid_argument("a site is too many periods away from the box");
      }
    }
    return shift;
  }

private:
  // One of the vectors that the bins divide into layers.
  struct Axis {
    Multiples multiples{};
    Vec3 vector{};
    std::vector<double> part; // of each site along the vector, from 0 to 1
    std::vector<int> turns;   // whole vectors that each site as given is away
    double most = 1.0;        // layers that it may have
    // Number of layers with a site before each one, and at the end of all.
    std::vector<std::uint32_t> used;

    [[nodiscard]] std::size_t layers() const { return used.size() - 1; }
    [[nodiscard]] std::size_t layerOf(std::size_t site) const {
      const auto at = static_cast<std::size_t>(part[site] * static_cast<double>(layers()));
      return std::min(at, layers() - 1);
    }
    void divide(std::size_t into) {
      used.assign(into + 1, 0);
      for (std::size_t site = 0; site < part.size(); ++site) {
        used[layerOf(site) + 1] = 1;
      }
      std::partial_sum(used.begin(), used.end(), used.begin());
    }
  };

  [[nodiscard]] std::size_t binOf(std::size_t site) const {
    std::size_t bin = 0;
    for (std::size_t k = 3; k-- > 0;) {
      bin = bin * axes_[k].used.back() + axes_[k].used[axes_[k].layerOf(site)];
    }
    return bin;
  }

  // Counts the sites of each bin. Returns the sum of the squared numbers.
  double count() {
    std::size_t bins = 1;
    for (const Axis &axis : axes_) {
      bins *= axis.used.back();
    }
    begin_.assign(bins + 1, 0);
    double squares = 0.0;
    for (std::size_t site = 0; site < site_.size(); ++site) {
      squares += 2.0 * begin_[binOf(site)]++ + 1.0;
    }
    return squares;
  }

  // Divides the vectors into layers. Those that suit the volume of the box, which
  // leaves a site a cube with the edge `whole`, are too wide where vacuum takes a
  // part of it, so they are made thinner until the bins with sites hold as many as
  // they should.
  void divide(double whole) {
    const auto sites = static_cast<double>(site_.size());
    spacing_ = whole;
    for (std::array<std::size_t, 3> last{};;) {
      std::array<std::size_t, 3> layers{};
      double bins = 1.0;
      for (std::size_t k = 0; k < 3; ++k) {
        const double length = rgsafemath::sqrt_inline(dot(axes_[k].vector, axes_[k].vector));
        layers[k] = static_cast<std::size_t>(
            std::fmin(std::fmax(length / (kBinSpacings * spacing_), 1.0), axes_[k].most));
        axes_[k].divide(layers[k]);
        bins *= static_cast<double>(layers[k]);
      }
      const auto room = [&] {
        return axes_[0].used.back() * std::size_t{axes_[1].used.back()} * axes_[2].used.back();
      };
      while (room() > kSiteBins * site_.size() + kFewBins) {
        const auto most = static_cast<std::size_t>(
            std::max_element(axes_.begin(), axes_.end(),
                             [](const Axis &a, const Axis &b) {
                               return a.used.back() < b.used.back();
                             }) -
            axes_.begin());
        bins /= static_cast<double>(layers[most]);
        layers[most] = (layers[most] + 1) / 2;
        axes_[most].divide(layers[most]);
        bins *= static_cast<double>(layers[most]);
      }
      if (layers == last) {
        return;
      }
      last = layers;
      const double mean = sites / bins;
      const double crowd = count() / sites; // sites in the bin of a site
      const double nearer = whole * rgsafemath::cbrt_certified(mean / std::max(mean, crowd - 0.5));
      const bool finer = nearer < 0.8 * spacing_;
      spacing_ = std::min(spacing_, nearer);
      if (!finer) {
        return;
      }
    }
  }

  // Axes in which the vectors are the rows of a lower triangle.
  void turn() {
    for (std::size_t k = 0; k < 3; ++k) {
      Vec3 rest = axes_[k].vector;
      for (std::size_t m = 0; m < k; ++m) {
        lean_[k][m] = dot(turned_[m], rest);
        rgsafemath::geometry::move_along3(rest.data(), -lean_[k][m], turned_[m].data(),
                                          rest.data());
      }
      lean_[k][k] = rgsafemath::sqrt_inline(dot(rest, rest));
      for (std::size_t n = 0; n < 3; ++n) {
        turned_[k][n] = rest[n] / lean_[k][k];
      }
    }
  }

  [[nodiscard]] Vec3 period(const std::array<int, 3> &times) const {
    Vec3 sum{};
    for (std::size_t k = 0; k < 3; ++k) {
      rgsafemath::geometry::move_along3(sum.data(), times[k], axes_[k].vector.data(), sum.data());
    }
    return sum;
  }

  // A layer within its period, and the period.
  struct Layer {
    std::size_t at = 0;
    int times = 0;
  };
  static Layer wrapped(int number, std::size_t layers) {
    const int size = static_cast<int>(layers);
    if (number >= 0 && number < size) {
      return {static_cast<std::size_t>(number), 0};
    }
    const int times = number / size - (number % size < 0 ? 1 : 0);
    return {static_cast<std::size_t>(number - times * size), times};
  }

  // Calls visit(first, last, periods) for spans of sites that hold every image within
  // sqrt(left(b)) of a point, the nearer slabs and rows of bins first. No site of the
  // span has less than b in below_.
  template <typename Left, typename Visit>
  void around(const Vec3 &at, const Left &left, const Visit &visit) const {
    const Vec3 to{dot(turned_[0], at), dot(turned_[1], at), dot(turned_[2], at)};
    const auto share = [&](std::size_t k, std::size_t m) {
      return lean_[k][m] / static_cast<double>(axes_[k].layers());
    };
    const double along = share(0, 0);
    const double rowLean = share(1, 0);
    const double slabLean = share(2, 0);
    const double slabRise = share(2, 1);
    const double wider = std::fabs(rowLean) + std::fabs(slabLean);
    const std::uint32_t *slabs = axes_[2].used.data();
    const std::uint32_t *rows = axes_[1].used.data();
    const std::uint32_t *cells = axes_[0].used.data();
    const std::size_t rowsUsed = axes_[1].used.back();
    const std::size_t cellsUsed = axes_[0].used.back();
    const auto any = [&] { return left(0.0); };
    outwards(to[2], share(2, 2), 0.0, any, [&](int slab, double high) {
      const Layer layer = wrapped(slab, axes_[2].layers());
      if (slabs[layer.at] == slabs[layer.at + 1]) {
        return;
      }
      const std::size_t before = slabs[layer.at] * rowsUsed;
      const double rise = slab * slabRise + std::min(slabRise, 0.0);
      const double start = slab * slabLean + std::min(slabLean, 0.0) + std::min(rowLean, 0.0);
      outwards(to[1] - rise, share(1, 1), std::fabs(slabRise), [&] { return any() - high; },
               [&](int row, double aside) {
                 const Layer line = wrapped(row, axes_[1].layers());
                 if (rows[line.at] == rows[line.at + 1]) {
                   return;
                 }
                 const std::size_t used = before + rows[line.at];
                 const double rest = left(least_[used]) - high - aside;
                 if (!(rest >= 0.0)) {
                   return;
                 }
                 const std::uint32_t *begin = begin_.data() + used * cellsUsed;
                 const double half = rgsafemath::sqrt_inline(rest);
                 const double from = to[0] - start - row * rowLean;
                 const int last = floorInt((from + half) / along);
                 for (int number = floorInt((from - half - wider) / along); number <= last;) {
                   const Layer cell = wrapped(number, axes_[0].layers());
                   const std::size_t end =
                       std::min(cell.at + static_cast<std::size_t>(last - number) + 1,
                                axes_[0].layers());
                   const std::uint32_t first = begin[cells[cell.at]];
                   if (first != begin[cells[end]]) {
                     visit(std::size_t{first}, std::size_t{begin[cells[end]]},
                           std::array<int, 3>{cell.times, line.times, layer.times});
                   }
                   number += static_cast<int>(end - cell.at);
                 }
               });
    });
  }

  std::array<Axis, 3> axes_;
  std::array<Vec3, 3> turned_{};
  std::array<Vec3, 3> lean_{}; // of vector k along turned axis m
  double spacing_ = 0.0;
  std::vector<std::uint32_t> begin_; // first place of each bin
  std::vector<double> least_;        // of below_ in each row of bins, infinite without a site
  std::vector<double> x_;            // of each place
  std::vector<double> y_;
  std::vector<double> z_;
  std::vector<double> below_;
  std::vector<double> radius_;
  std::vector<int> site_;
  std::vector<std::array<int, 3>> turns_; // periods that the site as given is away
};

// Finished cells of one thread, in the order in which it finished them.
struct alignas(64) Pool {
  std::vector<double> areas;
  std::vector<int> neighbours;
  std::vector<int> shifts;
  std::vector<std::size_t> sizes; // corners of each face
  std::vector<double> vertices;
};

// Where the cell of a site stands. A site without a cell has no face.
struct Finished {
  double volume = 0.0;
  double surface = 0.0;
  std::size_t pool = 0;
  std::size_t firstFace = 0;
  std::size_t faces = 0;
  std::size_t firstVertex = 0;
  std::size_t vertices = 0;
};

struct Scratch {
  Clipper clipper;
  std::vector<Image> images;
  std::vector<double> offsets; // of the plane of each image
  std::vector<int> order;
  std::vector<double> areas;
  std::vector<std::size_t> faces;
};

// Puts the planes in the order of their offsets, and those of one offset in the
// order of place and periods.
void sortPlanes(Scratch &scratch) {
  const auto &offsets = scratch.offsets;
  const auto count = static_cast<std::ptrdiff_t>(offsets.size());
  auto &order = scratch.order;
  order.resize(offsets.size());
  const auto offset = [&](int at) { return offsets[static_cast<std::size_t>(at)]; };
  if (count <= kFewCandidates) {
    rgsafemath::lanes::ascending(offsets.data(), static_cast<int>(count), order.data());
  } else {
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return offset(a) < offset(b); });
  }
  for (auto same = order.begin(); same != order.end();) {
    auto end = same + 1;
    while (end != order.end() && offset(*end) == offset(*same)) {
      ++end;
    }
    if (end - same > 1) {
      std::sort(same, end, [&](int a, int b) {
        const Image &p = scratch.images[static_cast<std::size_t>(a)];
        const Image &q = scratch.images[static_cast<std::size_t>(b)];
        return std::pair(p.place, p.times) < std::pair(q.place, q.times);
      });
    }
    same = end;
  }
}

// Measures a cell and adds it to the pool of its thread.
Finished store(const CellShape &shape, int site, std::size_t poolNumber, Pool &pool,
               Scratch &scratch) {
  Vec3 centre{};
  double corners = 0.0;
  for (std::size_t v = 0; v < shape.x.size(); ++v) {
    if (!std::isnan(shape.x[v])) {
      centre[0] += shape.x[v];
      centre[1] += shape.y[v];
      centre[2] += shape.z[v];
      corners += 1.0;
    }
  }
  for (double &value : centre) {
    value /= corners;
  }
  Finished cell;
  scratch.areas.clear();
  double volume = 0.0;
  double surface = 0.0;
  for (const Face &face : shape.faces) {
    const Vec3 origin = shape.corner(shape.rings[face.begin]);
    Vec3 twice{};
    Vec3 last = minus(shape.corner(shape.rings[face.begin + 1]), origin);
    for (std::size_t k = face.begin + 2; k < face.end; ++k) {
      const Vec3 next = minus(shape.corner(shape.rings[k]), origin);
      addCross(twice, last, next);
      last = next;
    }
    volume += dot(minus(origin, centre), twice) / 6.0;
    scratch.areas.push_back(0.5 * rgsafemath::sqrt_inline(dot(twice, twice)));
    surface += scratch.areas.back();
  }
  if (!(volume > 0.0)) {
    return cell;
  }
  scratch.faces.clear();
  for (std::size_t f = 0; f < shape.faces.size(); ++f) {
    if (scratch.areas[f] > kFaceAreaUlps * kEpsilon * surface) {
      scratch.faces.push_back(f);
    }
  }
  const auto planeOf = [&](std::size_t f) -> const Plane & {
    return shape.planes[shape.faces[f].plane];
  };
  const auto neighbourOf = [&](std::size_t f) {
    const int neighbour = planeOf(f).neighbour;
    return neighbour == kOwnImage ? site : neighbour;
  };
  // A cell has few faces, so each goes into place among those before it.
  const auto before = [&](std::size_t a, std::size_t b) {
    const int first = neighbourOf(a);
    const int second = neighbourOf(b);
    return first != second ? first < second : planeOf(a).shift < planeOf(b).shift;
  };
  for (std::size_t k = 1; k < scratch.faces.size(); ++k) {
    const std::size_t face = scratch.faces[k];
    std::size_t to = k;
    for (; to > 0 && before(face, scratch.faces[to - 1]); --to) {
      scratch.faces[to] = scratch.faces[to - 1];
    }
    scratch.faces[to] = face;
  }
  cell.volume = volume;
  cell.pool = poolNumber;
  cell.firstFace = pool.areas.size();
  cell.faces = scratch.faces.size();
  for (const std::size_t f : scratch.faces) {
    cell.vertices += shape.faces[f].end - shape.faces[f].begin;
  }
  std::size_t to = pool.vertices.size();
  cell.firstVertex = to / 3;
  pool.vertices.resize(to + 3 * cell.vertices);
  for (const std::size_t f : scratch.faces) {
    const Face &face = shape.faces[f];
    cell.surface += scratch.areas[f];
    pool.areas.push_back(scratch.areas[f]);
    pool.neighbours.push_back(neighbourOf(f));
    const auto &shift = planeOf(f).shift;
    pool.shifts.insert(pool.shifts.end(), shift.begin(), shift.end());
    pool.sizes.push_back(face.end - face.begin);
    for (std::size_t k = face.begin; k < face.end; ++k) {
      const Vec3 corner = shape.corner(shape.rings[k]);
      std::copy(corner.begin(), corner.end(), pool.vertices.data() + to);
      to += 3;
    }
  }
  return cell;
}

// The pools as one array per column, in the order of the sites.
chill::VoronoiPacked join(const std::vector<Finished> &cells, const std::vector<Pool> &pools,
                          [[maybe_unused]] bool team) {
  chill::VoronoiPacked out;
  const std::size_t sites = cells.size();
  std::vector<std::size_t> firstVertex(sites + 1);
  out.volumes.resize(sites);
  out.surfaceAreas.resize(sites);
  out.siteOffsets.resize(sites + 1);
  for (std::size_t site = 0; site < sites; ++site) {
    out.volumes[site] = cells[site].volume;
    out.surfaceAreas[site] = cells[site].surface;
    out.siteOffsets[site + 1] = out.siteOffsets[site] + cells[site].faces;
    firstVertex[site + 1] = firstVertex[site] + cells[site].vertices;
  }
  const std::size_t faces = out.siteOffsets[sites];
  out.faceAreas.resize(faces);
  out.neighbours.resize(faces);
  out.shifts.resize(3 * faces);
  out.faceOffsets.resize(faces + 1);
  out.vertices.resize(3 * firstVertex[sites]);
  const auto rows = static_cast<std::ptrdiff_t>(sites);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (team)
#endif
  for (std::ptrdiff_t row = 0; row < rows; ++row) {
    const auto site = static_cast<std::size_t>(row);
    const Finished &cell = cells[site];
    const Pool &pool = pools[cell.pool];
    const std::size_t to = out.siteOffsets[site];
    std::size_t vertex = firstVertex[site];
    for (std::size_t f = 0; f < cell.faces; ++f) {
      const std::size_t from = cell.firstFace + f;
      out.faceAreas[to + f] = pool.areas[from];
      out.neighbours[to + f] = pool.neighbours[from];
      for (std::size_t k = 0; k < 3; ++k) {
        out.shifts[3 * (to + f) + k] = pool.shifts[3 * from + k];
      }
      vertex += pool.sizes[from];
      out.faceOffsets[to + f + 1] = vertex;
    }
    std::copy_n(pool.vertices.data() + 3 * cell.firstVertex, 3 * cell.vertices,
                out.vertices.data() + 3 * firstVertex[site]);
  }
  out.complete = true;
  return out;
}

} // namespace

chill::VoronoiPacked chill::radicalCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    std::span<const double> radii, double seedRadius) {
  const auto box = gen::makeFracBox(yCloud);
  if (!box.ok || yCloud.nop <= 0) {
    throw std::invalid_argument("radical cells need a periodic box and a site");
  }
  const auto sites = static_cast<std::size_t>(yCloud.nop);
  if (radii.size() != sites) {
    throw std::invalid_argument("radical cells need one radius for each site");
  }
  if (!(seedRadius >= 0.0) || !std::isfinite(seedRadius)) {
    throw std::invalid_argument("a seed radius has to be finite and not negative");
  }
  double least = radii[0];
  double largest = radii[0];
  for (const double radius : radii) {
    if (!(radius >= 0.0) || !std::isfinite(radius * radius)) {
      throw std::invalid_argument("the radius of a site has to be finite and not negative");
    }
    least = std::min(least, radius);
    largest = std::max(largest, radius);
  }
  double farthest = std::max({std::fabs(box.ox), std::fabs(box.oy), std::fabs(box.oz)});
  std::vector<double> xyz;
  xyz.reserve(3 * sites);
  for (std::size_t i = 0; i < sites; ++i) {
    for (const double value : {yCloud.pts[i].x, yCloud.pts[i].y, yCloud.pts[i].z}) {
      if (!std::isfinite(value)) {
        throw std::invalid_argument("radical cells need finite coordinates");
      }
      farthest = std::max(farthest, std::fabs(value));
      xyz.push_back(value);
    }
  }
  const seams::CallerOnly alone(seams::solo::cells(sites));
  const seams::PinSession placed;
  seams::prepareCompute();
  const double slack = kPlaneUlps * kEpsilon *
                       (farthest + box.lx + rgsafemath::hypot_certified(box.xy, box.ly) +
                        seams::vec3::safeNorm({box.xz, box.yz, box.lz}));
  const auto obtuse = obtuseVectors(box);
  const CellShape start = latticeCell(box, obtuse, slack);
  const double covering = start.reach();
  const SiteBins bins(box, obtuse, xyz, radii, largest, covering);
  if (sites > 1 && !(bins.images(covering) <= kMostImages)) {
    throw std::invalid_argument("the box is too thin for the cells of its sites");
  }
  const double radius =
      2.0 * std::min(seedRadius > 0.0 ? 0.5 * seedRadius : kFirstReach * bins.spacing(), covering);

  std::vector<Finished> cells(sites);
  const int width = std::max(1, seams::teamWidth());
  std::vector<Pool> pools(static_cast<std::size_t>(width));
  std::atomic<bool> torn{false};
  const auto cutCell = [&](std::size_t place, std::size_t poolNumber, Scratch &scratch) {
    const double own = bins.radius(place);
    const double below = bins.below(place);
    auto &clipper = scratch.clipper;
    clipper.load(start);
    // The nearest image of the largest site takes every point when it reaches as
    // far as the points of a cell can be from it.
    bool empty = below > covering * covering;
    const auto offsetOf = [&](const Image &image, double length) {
      const double other = bins.radius(image.place);
      return 0.5 * (length + (own - other) * (own + other) / length);
    };
    const auto cut = [&](const Image &image, double offset) {
      const double length = rgsafemath::sqrt_inline(dot(image.vector, image.vector));
      const Plane plane{{image.vector[0] / length, image.vector[1] / length, image.vector[2] / length},
                        offset,
                        bins.site(image.place),
                        bins.shift(place, image)};
      return cutClosed(clipper, plane, slack);
    };

    // The images near the site, the nearest planes first.
    scratch.images.clear();
    scratch.offsets.clear();
    const double reach = clipper.reach() + slack;
    bins.near(place, radius + 4.0 * slack, [&](const Image &image, double squared) {
      const double length = rgsafemath::sqrt_inline(squared);
      if (length <= slack) {
        const double other = bins.radius(image.place);
        if (own == other) {
          throw std::invalid_argument("Voronoi sites coincide under periodic boundaries");
        }
        empty = empty || own < other;
        return;
      }
      const double offset = offsetOf(image, length);
      if (offset < reach) {
        scratch.offsets.push_back(offset);
        scratch.images.push_back(image);
      }
    });
    if (!empty) {
      sortPlanes(scratch);
    }
    for (std::size_t k = 0; !empty && k < scratch.offsets.size(); ++k) {
      const auto at = static_cast<std::size_t>(scratch.order[k]);
      const double offset = scratch.offsets[at];
      if (offset >= clipper.reach() + slack) {
        break;
      }
      const auto made = cut(scratch.images[at], offset);
      if (made == Clipper::Cut::torn) {
        torn.store(true, std::memory_order_relaxed);
        return;
      }
      empty = made == Clipper::Cut::empty;
    }

    // The search above holds every image that can take a corner this near.
    const double certain =
        std::max((radius * radius - below) / (2.0 * radius), radius - covering);
    const double near = certain > 0.0 ? certain * certain : -1.0;
    const auto known = [&](const Image &image) {
      const int neighbour = bins.site(image.place);
      const auto shift = bins.shift(place, image);
      const auto &planes = clipper.shape().planes;
      return std::any_of(planes.begin(), planes.end(), [&](const Plane &plane) {
        return plane.neighbour == neighbour && plane.shift == shift;
      });
    };
    for (bool open = true; open && !empty;) {
      open = false;
      for (std::size_t corner = 0; !empty && corner < clipper.shape().x.size(); ++corner) {
        const Vec3 at = clipper.shape().corner(static_cast<int>(corner));
        // Numbers without a corner hold NaN.
        if (clipper.settled(corner) || !(dot(at, at) > near)) {
          continue;
        }
        Image image;
        if (!bins.cutting(place, at, covering, slack, known, image)) {
          clipper.settle(corner);
          continue;
        }
        const auto made =
            cut(image, offsetOf(image, rgsafemath::sqrt_inline(dot(image.vector, image.vector))));
        if (made == Clipper::Cut::torn) {
          torn.store(true, std::memory_order_relaxed);
          return;
        }
        if (made == Clipper::Cut::none) {
          clipper.settle(corner);
          continue;
        }
        empty = made == Clipper::Cut::empty;
        open = true;
      }
    }
    if (!empty) {
      const int site = bins.site(place);
      cells[static_cast<std::size_t>(site)] =
          store(clipper.shape(), site, poolNumber, pools[poolNumber], scratch);
    }
  };
  seams::RegionErrors errors;
  const auto rows = static_cast<std::ptrdiff_t>(sites);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (!seams::solo::cells(sites) && width > 1)
#endif
  {
    Scratch scratch;
#ifdef SEAMS_HAS_OPENMP
    const auto poolNumber = static_cast<std::size_t>(omp_get_thread_num());
#pragma omp for schedule(guided)
#else
    const std::size_t poolNumber = 0;
#endif
    for (std::ptrdiff_t row = 0; row < rows; ++row) {
      errors.run([&] { cutCell(static_cast<std::size_t>(row), poolNumber, scratch); });
    }
  }
  errors.rethrow();
  if (torn.load(std::memory_order_relaxed)) {
    return {};
  }
  return join(cells, pools, width > 1);
}

std::vector<chill::VoronoiWeights> chill::facetWeights(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, const VoronoiPacked &cells) {
  const auto box = gen::makeFracBox(yCloud);
  if (!box.ok || !cells.complete ||
      cells.volumes.size() != static_cast<std::size_t>(yCloud.nop)) {
    throw std::invalid_argument("facet weights need the finished cells of a periodic frame");
  }
  std::vector<VoronoiWeights> weights(cells.volumes.size());
  for (std::size_t site = 0; site < weights.size(); ++site) {
    VoronoiWeights &row = weights[site];
    row.certified = true;
    const auto &here = yCloud.pts[site];
    for (std::size_t f = cells.siteOffsets[site]; f < cells.siteOffsets[site + 1]; ++f) {
      const int *shift = cells.shifts.data() + 3 * f;
      const Vec3 moved = latticeVector(box, {shift[0], shift[1], shift[2]});
      const auto &there = yCloud.pts[static_cast<std::size_t>(cells.neighbours[f])];
      row.neighbours.push_back(cells.neighbours[f]);
      row.weights.push_back(cells.faceAreas[f] / cells.surfaceAreas[site]);
      row.displacements.push_back({here.x - (there.x + moved[0]), here.y - (there.y + moved[1]),
                                   here.z - (there.z + moved[2])});
    }
  }
  return weights;
}
