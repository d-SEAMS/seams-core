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
#include <site_tree.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>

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
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

using seams::sites::addCross;
using seams::sites::dot;
using seams::sites::Gathered;
using seams::sites::Image;
using seams::sites::Lattice;
using seams::sites::latticeVector;
using seams::sites::minus;
using seams::sites::SiteTree;
using seams::sites::Vec3;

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
// Distance of the corners that the first search allows for, in spacings of the
// sites about its own.
constexpr double kFirstReach = 1.15;
// A caller's radius is taken up to this many times that of the search.
constexpr double kWidestReach = 2.0;
// Up to this many candidates are spread over buckets before they are sorted.
constexpr std::size_t kFewCandidates = 96;
constexpr std::size_t kBuckets = 64;

constexpr int kOwnImage = -1; // the neighbour is an image of the site itself
constexpr int kCube = -2;     // a face of the cube the lattice's cell is cut from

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
    const std::size_t corners = x.size();
    const auto squared = [&](std::size_t v) { return x[v] * x[v] + y[v] * y[v] + z[v] * z[v]; };
    std::array<double, 4> most{};
    std::size_t v = 0;
    for (; v + most.size() <= corners; v += most.size()) {
      for (std::size_t k = 0; k < most.size(); ++k) {
        const double value = squared(v + k);
        most[k] = value > most[k] ? value : most[k];
      }
    }
    double farthest = std::max({most[0], most[1], most[2], most[3]});
    for (; v < corners; ++v) {
      farthest = std::max(farthest, squared(v));
    }
    return std::sqrt(farthest);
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
    side_.resize(corners);
    std::size_t outside = 0;
    std::size_t inside = 0;
    for (std::size_t v = 0; v < corners; ++v) {
      const double height = plane.normal[0] * cell_.x[v] + plane.normal[1] * cell_.y[v] +
                            plane.normal[2] * cell_.z[v] - plane.offset;
      side_[v] = height;
      outside += static_cast<std::size_t>(height > slack);
      inside += static_cast<std::size_t>(height < -slack);
    }
    if (outside == 0) {
      return Cut::none;
    }
    if (inside == 0) {
      return Cut::empty;
    }
    gone_.resize(corners);
    std::size_t found = 0;
    for (std::size_t v = 0; v < corners; ++v) {
      gone_[found] = static_cast<int>(v);
      found += static_cast<std::size_t>(side_[v] > slack);
    }
    gone_.resize(found);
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
  std::vector<int> gone_;    // the corners outside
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

// The Voronoi cell of the lattice itself.
CellShape latticeCell(const Lattice &lattice, double slack) {
  const double half = 1.5 * lattice.covering;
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
  for (const auto &face : lattice.faces) {
    const double length = std::sqrt(dot(face.vector, face.vector));
    for (const int sign : {1, -1}) {
      Plane plane;
      plane.offset = 0.5 * length;
      for (std::size_t k = 0; k < 3; ++k) {
        plane.normal[k] = sign * face.vector[k] / length;
        plane.shift[k] = sign * static_cast<int>(face.times[k]);
      }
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
  Gathered gathered;
  std::vector<Image> images;
  std::vector<std::pair<double, std::size_t>> order; // offset and image of a plane
  std::vector<std::pair<double, std::size_t>> spread;
  std::vector<double> areas;
  std::vector<std::size_t> faces;
};

// Puts the planes in the order of their offsets, and those of one offset in the
// order of place and periods.
void sortPlanes(Scratch &scratch) {
  auto &order = scratch.order;
  const auto first = [&](const auto &a, const auto &b) {
    if (a.first != b.first) {
      return a.first < b.first;
    }
    const Image &p = scratch.images[a.second];
    const Image &q = scratch.images[b.second];
    return std::pair(p.place, p.times) < std::pair(q.place, q.times);
  };
  double low = std::numeric_limits<double>::infinity();
  double high = -low;
  for (const auto &entry : order) {
    low = std::min(low, entry.first);
    high = std::max(high, entry.first);
  }
  const double scale = static_cast<double>(kBuckets - 1) / (high - low);
  if (order.size() > kFewCandidates || !std::isnormal(scale)) {
    std::sort(order.begin(), order.end(), first);
    return;
  }
  // Buckets of equal width leave few entries out of place.
  const auto bucketOf = [&](double offset) {
    return static_cast<std::size_t>((offset - low) * scale);
  };
  std::array<std::size_t, kBuckets + 1> begin{};
  for (const auto &entry : order) {
    ++begin[bucketOf(entry.first) + 1];
  }
  std::partial_sum(begin.begin(), begin.end(), begin.begin());
  scratch.spread.resize(order.size());
  for (const auto &entry : order) {
    scratch.spread[begin[bucketOf(entry.first)]++] = entry;
  }
  order.swap(scratch.spread);
  for (std::size_t k = 1; k < order.size(); ++k) {
    const auto entry = order[k];
    std::size_t to = k;
    for (; to > 0 && first(entry, order[to - 1]); --to) {
      order[to] = order[to - 1];
    }
    order[to] = entry;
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
    scratch.areas.push_back(0.5 * std::sqrt(dot(twice, twice)));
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
  std::sort(scratch.faces.begin(), scratch.faces.end(), [&](std::size_t a, std::size_t b) {
    const int first = neighbourOf(a);
    const int second = neighbourOf(b);
    return first != second ? first < second : planeOf(a).shift < planeOf(b).shift;
  });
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
                       (farthest + box.lx + std::hypot(box.xy, box.ly) +
                        std::hypot(box.xz, box.yz, box.lz));
  const Lattice lattice = seams::sites::latticeOf(box);
  const CellShape start = latticeCell(lattice, slack);
  const double covering = start.reach();
  const SiteTree tree(box, lattice, xyz, radii, largest);

  std::vector<Finished> cells(sites);
  const int width = std::max(1, seams::teamWidth());
  std::vector<Pool> pools(static_cast<std::size_t>(width));
  std::atomic<bool> torn{false};
  // Cuts the cell of a site from the images gathered with the radius about its box.
  const auto cutCell = [&](std::size_t place, double radius, std::size_t poolNumber,
                           Scratch &scratch) {
    const double own = tree.radius(place);
    const double below = tree.below(place);
    const double *here = xyz.data() + 3 * static_cast<std::size_t>(tree.site(place));
    auto &clipper = scratch.clipper;
    clipper.load(start);
    // The nearest image of the largest site takes every point when it reaches as
    // far as the points of a cell can be from it.
    bool empty = below > covering * covering;
    const auto offsetOf = [&](const Image &image, double length) {
      const double other = tree.radius(image.place);
      return 0.5 * (length + (own - other) * (own + other) / length);
    };
    // The plane comes from the coordinates as given. The vector of an image holds
    // the rounding of the sites that the tree has moved.
    const auto cut = [&](const Image &image) {
      const int neighbour = tree.site(image.place);
      const auto shift = tree.shift(place, image);
      const double *there = xyz.data() + 3 * static_cast<std::size_t>(neighbour);
      Vec3 to = latticeVector(box, {shift[0], shift[1], shift[2]});
      for (std::size_t k = 0; k < 3; ++k) {
        to[k] += there[k] - here[k];
      }
      const double length = std::sqrt(dot(to, to));
      const Plane plane{{to[0] / length, to[1] / length, to[2] / length},
                        offsetOf(image, length),
                        neighbour,
                        shift};
      return cutClosed(clipper, plane, slack);
    };

    // The images near the site, the nearest planes first.
    scratch.images.clear();
    scratch.order.clear();
    const double reach = clipper.reach() + slack;
    const auto take = [&](const Image &image, double squared) {
      // The cell starts as that of the lattice, which every image of the site
      // itself has cut.
      if (image.place == place) {
        return;
      }
      const double length = std::sqrt(squared);
      if (length <= slack) {
        const double other = tree.radius(image.place);
        if (own == other) {
          throw std::invalid_argument("Voronoi sites coincide under periodic boundaries");
        }
        empty = empty || own < other;
        return;
      }
      const double offset = offsetOf(image, length);
      if (offset < reach) {
        scratch.order.emplace_back(offset, scratch.images.size());
        scratch.images.push_back(image);
      }
    };
    tree.near(place, radius + 4.0 * slack, scratch.gathered, take);
    if (!empty) {
      sortPlanes(scratch);
    }
    for (const auto &[offset, at] : scratch.order) {
      if (empty || offset >= clipper.reach() + slack) {
        break;
      }
      const auto made = cut(scratch.images[at]);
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
      if (image.place == place) {
        return true;
      }
      const int neighbour = tree.site(image.place);
      const auto shift = tree.shift(place, image);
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
        if (!tree.cutting(place, at, covering, slack, known, image)) {
          clipper.settle(corner);
          continue;
        }
        const auto made = cut(image);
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
      const int site = tree.site(place);
      cells[static_cast<std::size_t>(site)] =
          store(clipper.shape(), site, poolNumber, pools[poolNumber], scratch);
    }
  };
  const auto cutBox = [&](std::size_t leaf, std::size_t poolNumber, Scratch &scratch) {
    if (sites == 1) {
      cells[0] = store(start, 0, poolNumber, pools[poolNumber], scratch);
      return;
    }
    const double own = kFirstReach * tree.spacing(leaf);
    const double corners =
        seedRadius > 0.0 ? std::min(0.5 * seedRadius, kWidestReach * own) : own;
    const double radius = 2.0 * std::min(corners, covering);
    tree.gather(leaf, radius + 4.0 * slack, scratch.gathered);
    const auto [first, last] = tree.places(leaf);
    for (std::size_t place = first; place < last; ++place) {
      cutCell(place, radius, poolNumber, scratch);
    }
  };
  seams::RegionErrors errors;
  const auto rows = static_cast<std::ptrdiff_t>(tree.leaves());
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
      errors.run([&] { cutBox(static_cast<std::size_t>(row), poolNumber, scratch); });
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
