#pragma once

#include <mol_sys.hpp>

#include <algorithm>
#include <array>
#include <cmath>

// A lattice has many cells. The edges of one are whole-number sums of the
// edges of another, and an analysis has to answer the same for both.

namespace dseams_test {

using RewrittenCloud = molSys::PointCloud<molSys::Point<double>, double>;

// Each row holds a new edge as multiples of the old edges x, y and z. The
// determinant is one.
using CellRows = std::array<std::array<int, 3>, 3>;

// @p from, whose cell has right angles, in the cell of @p rows. The result has
// the form of a LAMMPS dump: the first edge along x, the second in the plane of
// x and y, bound spans and tilts in `box`. Its lower corner is the origin, and
// every atom is moved into it.
inline RewrittenCloud rewrittenCell(const RewrittenCloud &from, const CellRows &rows) {
  using Vector = std::array<double, 3>;
  const auto dot = [](const Vector &a, const Vector &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  };
  std::array<Vector, 3> edge{};
  for (std::size_t r = 0; r < 3; ++r) {
    for (std::size_t d = 0; d < 3; ++d) {
      edge[r][d] = rows[r][d] * from.box[d];
    }
  }
  const double lx = std::sqrt(dot(edge[0], edge[0]));
  Vector ex{};
  Vector ey{};
  for (std::size_t d = 0; d < 3; ++d) {
    ex[d] = edge[0][d] / lx;
  }
  const double xy = dot(edge[1], ex);
  const double ly = std::sqrt(dot(edge[1], edge[1]) - xy * xy);
  for (std::size_t d = 0; d < 3; ++d) {
    ey[d] = (edge[1][d] - xy * ex[d]) / ly;
  }
  const Vector ez{ex[1] * ey[2] - ex[2] * ey[1], ex[2] * ey[0] - ex[0] * ey[2],
                  ex[0] * ey[1] - ex[1] * ey[0]};
  const double xz = dot(edge[2], ex);
  const double yz = dot(edge[2], ey);
  const double lz = dot(edge[2], ez);

  RewrittenCloud cloud = from;
  const double xmin = std::min({0.0, xy, xz, xy + xz});
  const double xmax = std::max({0.0, xy, xz, xy + xz});
  cloud.box = {lx + xmax - xmin, ly + std::max(0.0, yz) - std::min(0.0, yz), lz, xy, xz, yz};
  cloud.boxLow = {xmin, std::min(0.0, yz), 0.0};
  for (auto &p : cloud.pts) {
    const Vector r{p.x - from.boxLow[0], p.y - from.boxLow[1], p.z - from.boxLow[2]};
    double c = dot(r, ez) / lz;
    double b = (dot(r, ey) - yz * c) / ly;
    double a = (dot(r, ex) - xy * b - xz * c) / lx;
    a -= std::floor(a);
    b -= std::floor(b);
    c -= std::floor(c);
    p.x = lx * a + xy * b + xz * c;
    p.y = ly * b + yz * c;
    p.z = lz * c;
  }
  return cloud;
}

// Cells in which the planes across the old z are the faces across x or y.
struct LeaningCell {
  const char *name;
  CellRows rows;
  int axis; // whose faces they are
};

inline constexpr LeaningCell kLeaningCells[] = {
    {"x leans in the plane of y", {{{1, 0, 1}, {1, 0, 0}, {0, 1, 0}}}, 0},
    {"x leans both ways", {{{1, 1, 1}, {1, 0, 0}, {1, 1, 0}}}, 0},
    {"y leans, x stands", {{{0, 1, 0}, {1, 0, 1}, {1, 0, 0}}}, 1},
    {"y leans in a cell with three tilts", {{{0, 1, 0}, {1, 1, 1}, {1, 1, 0}}}, 1},
};

// Cells that keep the old axes: each tilt alone, all three, and one that leans
// over five edges, whose faces across x are close together.
struct ShearedCell {
  const char *name;
  CellRows rows;
};

inline constexpr ShearedCell kShearedCells[] = {
    {"xy", {{{1, 0, 0}, {1, 1, 0}, {0, 0, 1}}}},
    {"xz", {{{1, 0, 0}, {0, 1, 0}, {1, 0, 1}}}},
    {"yz", {{{1, 0, 0}, {0, 1, 0}, {0, 1, 1}}}},
    {"xy, xz and yz", {{{1, 0, 0}, {1, 1, 0}, {1, 1, 1}}}},
    {"xy over five edges", {{{1, 0, 0}, {5, 1, 0}, {0, 0, 1}}}},
};

} // namespace dseams_test
