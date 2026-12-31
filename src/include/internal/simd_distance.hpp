#ifndef SEAMS_SIMD_DISTANCE_H_
#define SEAMS_SIMD_DISTANCE_H_

#include <algorithm>
#include <cstddef>
#include <span>

#include <rgsafemath_lanes.hpp>

namespace seams {

/**
 * @brief Squared minimum-image distances of n coordinate differences.
 * @details Orthorhombic lengths only: each axis wraps on its own.
 *  A LAMMPS dump with tilt (PointCloud.box.size() >= 6) stores bound
 *  spans in box[0..2], not lx, ly, lz. Call gen::periodicDistSq or
 *  gen::batchPeriodicDistSq for those clouds.
 * @param[in] dx,dy,dz Coordinate differences, n of each.
 * @param[in] bx,by,bz Periodic box dimensions.
 * @param[out] out n squared distances.
 */
inline void BatchPeriodicDistSq(const double *dx, const double *dy, const double *dz, double bx,
                                double by, double bz, double *out, std::size_t n) {
  const rgsafemath::lanes::Cell cell{bx, by, bz, false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  constexpr std::size_t block = 256;
  double x[block], y[block], z[block];
  for (std::size_t at = 0; at < n; at += block) {
    rgsafemath::lanes::wrap(cell, 0.0, 0.0, 0.0, dx + at, dy + at, dz + at, std::min(block, n - at),
                            x, y, z, out + at);
  }
}

/**
 * @brief The same with the extents carried alongside the data.
 * @details The ranges must agree in length; the shortest one bounds the work,
 *  so a mismatched call computes fewer results rather than running off the end
 *  of an array.
 */
inline void BatchPeriodicDistSq(std::span<const double> dx, std::span<const double> dy,
                                std::span<const double> dz, double bx, double by, double bz,
                                std::span<double> out) {
  BatchPeriodicDistSq(dx.data(), dy.data(), dz.data(), bx, by, bz, out.data(),
                      std::min({dx.size(), dy.size(), dz.size(), out.size()}));
}

} // namespace seams

#endif // SEAMS_SIMD_DISTANCE_H_
