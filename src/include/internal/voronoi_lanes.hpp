// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Loops over the vertices and the neighbours of a Voronoi cell on the lanes of
// rgsafemath. voronoi_qlm.cpp compiles this file once for each set of lanes,
// and every set gives the same bits.

namespace seams::voronoi {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// Writes n . v - offset for each vertex to `side`. Returns the first vertex
// whose side is above `band`, or -1. `near` turns true when a side is within
// the band. The arrays hold n rounded up to a multiple of eight, and the last
// places are read and written too.
static inline int vertexSides(const double *x, const double *y, const double *z, int n, double nx,
                              double ny, double nz, double offset, double band, double *side,
                              bool &near) {
  const Pack ax(nx), ay(ny), az(nz), shift(offset), high(band), low(-band);
  int first = -1;
  unsigned close = 0;
  for (int i = 0; i < n; i += Pack::width) {
    const Pack s = ax * Pack::load(x + i) + ay * Pack::load(y + i) + az * Pack::load(z + i) - shift;
    s.store(side + i);
    const unsigned on = live(n - i);
    const unsigned out = bits(s > high) & on;
    close |= bits(both(s >= low, s <= high)) & on;
    if (out != 0 && first < 0) {
      first = i + lowest(out);
    }
  }
  near = near || close != 0;
  return first;
}

// Sets each side within `band` to zero, and `near` to whether there was one.
// Returns the first vertex whose side is above `band`, or -1. The array is
// padded as for vertexSides.
static inline int snapSides(double *side, int n, double band, bool &near) {
  const Pack high(band), low(-band), zero(0.0);
  int first = -1;
  unsigned close = 0;
  for (int i = 0; i < n; i += Pack::width) {
    const Pack s = Pack::load(side + i);
    const Mask in = both(s >= low, s <= high);
    const unsigned on = live(n - i);
    const unsigned out = bits(s > high) & on;
    close |= bits(in) & on;
    select(in, zero, s).store(side + i);
    if (out != 0 && first < 0) {
      first = i + lowest(out);
    }
  }
  near = close != 0;
  return first;
}

// Lists the vertices that lie beyond the plane or have fewer than `least`
// edges. Returns their number. The list has room for n.
static inline int goneVertices(const double *side, const std::uint8_t *degree, int least, int n,
                               int *list) {
  const Pack zero(0.0);
  int found = 0;
  int i = 0;
  for (; i + Pack::width <= n; i += Pack::width) {
    unsigned set = bits(Pack::load(side + i) > zero) | bytes_below(degree + i, least);
    for (; set != 0; set &= set - 1) {
      list[found++] = i + lowest(set);
    }
  }
  for (; i < n; ++i) {
    if (degree[i] < least || side[i] > 0.0) {
      list[found++] = i;
    }
  }
  return found;
}

// The sites of rgsafemath::lanes::within whose bisecting plane reaches the hull
// of the cell, seen from the point. The hull lies in the box from `lower` to
// `upper`. A plane misses it when the support of the box along the difference is
// below half the square by more than `slack` times the size of the terms.
static inline int withinHull(double px, double py, double pz, const double *x, const double *y,
                             const double *z, int n, double inner2, double outer2,
                             const double *lower, const double *upper, double slack,
                             const rgsafemath::lanes::Kept &kept) {
  const Pack ax(px), ay(py), az(pz), inner(inner2), outer(outer2), zero(0.0), half(0.5);
  const Pack margin(slack);
  const Pack lx(lower[0]), ly(lower[1]), lz(lower[2]);
  const Pack ux(upper[0]), uy(upper[1]), uz(upper[2]);
  int found = 0;
  for (int i = 0; i < n; i += Pack::width) {
    const Pack dx = ax - load_first(x + i, n - i, px);
    const Pack dy = ay - load_first(y + i, n - i, py);
    const Pack dz = az - load_first(z + i, n - i, pz);
    const Pack square = length2(dx, dy, dz);
    unsigned set = bits(both(square > inner, square <= outer)) & live(n - i);
    if (set == 0) {
      continue;
    }
    const Pack tx = dx * select(dx >= zero, ux, lx);
    const Pack ty = dy * select(dy >= zero, uy, ly);
    const Pack tz = dz * select(dz >= zero, uz, lz);
    const Pack offset = half * square;
    const Pack scale = offset + abs(tx) + abs(ty) + abs(tz);
    set &= ~bits(tx + ty + tz < offset - margin * scale);
    if (set == 0) {
      continue;
    }
    double lane[4][Pack::width];
    dx.store(lane[0]);
    dy.store(lane[1]);
    dz.store(lane[2]);
    square.store(lane[3]);
    for (; set != 0; set &= set - 1) {
      if (found >= kept.room) {
        return found;
      }
      const int k = lowest(set);
      kept.index[found] = i + k;
      kept.x[found] = lane[0][k];
      kept.y[found] = lane[1][k];
      kept.z[found] = lane[2][k];
      kept.square[found] = lane[3][k];
      ++found;
    }
  }
  return found;
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::voronoi
