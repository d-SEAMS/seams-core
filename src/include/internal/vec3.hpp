// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#ifndef SEAMS_VEC3_HPP_
#define SEAMS_VEC3_HPP_

#include <array>

#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

/*! \file vec3.hpp
    \brief Products and lengths of three-dimensional displacements on the
    inline kernels of rgsafemath.
*/

// The sum runs left to right in binary64 without a check of its range. A
// displacement in a simulation cell is far inside that range. A vector that
// may leave it takes rgsafemath::blue_norm2.
namespace seams::vec3 {

inline double dot(const double *a, const double *b) {
  return rgsafemath::dot_plain_unguarded3(a, b);
}

inline double dot(const std::array<double, 3> &a, const std::array<double, 3> &b) {
  return dot(a.data(), b.data());
}

inline double squared(const double *a) { return dot(a, a); }

inline double squared(const std::array<double, 3> &a) { return dot(a, a); }

inline double squared(double x, double y, double z) {
  return squared(std::array<double, 3>{x, y, z});
}

inline double norm(const double *a) { return rgsafemath::norm2_plain_unguarded3(a); }

inline double norm(const std::array<double, 3> &a) { return norm(a.data()); }

inline double norm(double x, double y, double z) { return norm(std::array<double, 3>{x, y, z}); }

//! A length without overflow or underflow, for the edges of a cell.
inline double safeNorm(const std::array<double, 3> &a) { return rgsafemath::blue_norm2(a.data(), 3); }

inline std::array<double, 3> cross(const std::array<double, 3> &a, const std::array<double, 3> &b) {
  const auto n = rgsafemath::geometry::cross3(a[0], a[1], a[2], b[0], b[1], b[2]);
  return {n.x, n.y, n.z};
}

//! The edges and tilts of any cell with these names.
template <class Cell> rgsafemath::geometry::LowerCell lowerCell(const Cell &c) {
  return {c.lx, c.ly, c.lz, c.xy, c.xz, c.yz};
}

//! Coordinates of a displacement along the edges of a cell.
template <class Cell> std::array<double, 3> fractions(const Cell &c, double x, double y, double z) {
  const auto s = lowerCell(c).fractions(x, y, z);
  return {s.x, s.y, s.z};
}

//! Coordinates of a point along the edges of a cell from its origin.
template <class Cell>
std::array<double, 3> fractionsOf(const Cell &c, double x, double y, double z) {
  return fractions(c, x - c.ox, y - c.oy, z - c.oz);
}

//! The displacement with these coordinates along the edges of a cell.
template <class Cell>
std::array<double, 3> fromFractions(const Cell &c, double a, double b, double w) {
  const auto r = lowerCell(c).cartesian(a, b, w);
  return {r.x, r.y, r.z};
}

} // namespace seams::vec3

#endif // SEAMS_VEC3_HPP_
