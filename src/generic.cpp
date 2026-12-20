//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <generic.hpp>
#include <ozaki.hpp>

#ifdef SEAMS_HAS_RGSAFEMATH
#include <citations_registry.hpp>
#include <rgsafemath.hpp>
#endif
#include <algorithm>
#include <iostream>
#include <stdexcept>

/**
 * @details Function for printing out
 *  info in a PointCloud object.
 * @param[in] yCloud The input PointCloud to be printed.
 * @param[in] outFile The name of the output file to which the information will
 *  be printed.
 */
int gen::prettyPrintYoda(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    std::string outFile) {
  std::ofstream outputFile;
  // Create a new file in the output directory
  outputFile.open(outFile);

  if (outputFile.is_open()) {
    // First line
    outputFile << "# Frame\tAtomID\tx\ty\tz\tcij\ticeType\n";
    // Write out all the information out line by line
    for (int i = 0; i < yCloud.nop; i++) {
      outputFile << yCloud.currentFrame << "\t" << yCloud.pts[static_cast<std::size_t>(i)].atomID
                 << "\t" << yCloud.pts[static_cast<std::size_t>(i)].x << "\t" << yCloud.pts[static_cast<std::size_t>(i)].y << "\t"
                 << yCloud.pts[static_cast<std::size_t>(i)].z << "\t";
      // Print out cij
      // for(int c=0; c<yCloud.pts[i].c_ij.size(); c++){outputFile <<
      // yCloud.pts[i].c_ij[c]<<"\t";} Print out the classifier
      // TODO: Should print string representation
      outputFile << static_cast<int>(yCloud.pts[static_cast<std::size_t>(i)].iceType) << "\n";
    }
  }
  // Close the file
  outputFile.close();
  return 0;
}

/**
 *  @details Function for getting the unwrapped coordinates
 *   of a pair of atoms.
 *  @param[in] yCloud The input PointCloud to be printed.
 *  @param[in] iatomIndex Index of the \f$ i^{th} \f$ atom.
 *  @param[in] jatomIndex Index of the \f$ j^{th} \f$ atom.
 *  @param[in, out] x_i X Coordinate of the \f$ i^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 *  @param[in, out] y_i Y Coordinate of the \f$ i^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 *  @param[in, out] z_i Z Coordinate of the \f$ i^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 *  @param[in, out] x_j X Coordinate of the \f$ j^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 *  @param[in, out] y_j Y Coordinate of the \f$ j^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 *  @param[in, out] z_j Z Coordinate of the \f$ j^{th} \f$ atom corresponding to
 *   the unwrapped distance.
 */
int gen::unwrappedCoordShift(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int iatomIndex,
    int jatomIndex, double *x_i, double *y_i, double *z_i, double *x_j,
    double *y_j, double *z_j) {
  //
  const double x_iatom = yCloud.pts[static_cast<std::size_t>(iatomIndex)].x;
  const double y_iatom = yCloud.pts[static_cast<std::size_t>(iatomIndex)].y;
  const double z_iatom = yCloud.pts[static_cast<std::size_t>(iatomIndex)].z;
  const auto dr = gen::relDist(yCloud, iatomIndex, jatomIndex);
  *x_i = x_iatom;
  *y_i = y_iatom;
  *z_i = z_iatom;
  *x_j = x_iatom - dr[0];
  *y_j = y_iatom - dr[1];
  *z_j = z_iatom - dr[2];

  return 0;
}

namespace {
using Direction = std::array<double, 3>;

double largestComponent(const Direction &v) {
  return std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
}

Direction scaledDirection(const Direction &v, double scale) {
  return {v[0] / scale, v[1] / scale, v[2] / scale};
}
} // namespace

double gen::angle3(const Direction &a, const Direction &b) {
  const double x = largestComponent(a);
  const double y = largestComponent(b);
  if (!(x > 0.0 && y > 0.0) || !std::isfinite(x) || !std::isfinite(y)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
#ifdef SEAMS_HAS_RGSAFEMATH
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  // Keep both norms representable even when the components approach DBL_MAX.
  if (std::max(x, y) > std::numeric_limits<double>::max() / 2.0 ||
      std::min(x, y) < std::numeric_limits<double>::min()) {
    const auto u = scaledDirection(a, x);
    const auto v = scaledDirection(b, y);
    return rgsafemath_angle_rad(u.data(), v.data(), 3);
  }
  return rgsafemath_angle_rad(a.data(), b.data(), 3);
#else
  const auto unit = [](const Direction &v, double scale) {
    const auto w = scaledDirection(v, scale);
    return scaledDirection(w, std::hypot(w[0], w[1], w[2]));
  };
  const auto u = unit(a, x);
  const auto v = unit(b, y);
  const double diff = std::hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]);
  const double sum = std::hypot(u[0] + v[0], u[1] + v[1], u[2] + v[2]);
  return 2.0 * std::atan2(diff, sum);
#endif
}

double gen::eigenVecAngle(std::vector<double> OO, std::vector<double> OH) {
  if (OO.size() != 3 || OH.size() != 3) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return angle3({OO[0], OO[1], OO[2]}, {OH[0], OH[1], OH[2]});
}

/**
 * @param[in] values Prism measurements, sorted in place.
 * @return The mean within the inclusive 1.5 IQR fences, or zero for an empty sample.
 */
double gen::getAverageWithoutOutliers(std::vector<double> values) {
  const std::size_t n = values.size();
  if (n == 0) {
    return 0.0;
  }
  if (std::any_of(values.begin(), values.end(), [](double x) { return !std::isfinite(x); })) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  std::sort(values.begin(), values.end());
  constexpr double limit = std::numeric_limits<double>::max();
  auto first = values.begin();
  auto last = values.end();
  if (n >= 4) {
    // Each half excludes the middle observation when n is odd.
    const std::size_t half = n / 2;
    const double q1 = sortedMedian(values.data(), half);
    const double q3 = sortedMedian(values.data() + (n - half), half);
    if (q1 == q3) {
      return q1;
    }
    // Scale only the fence calculation. A large outlier must not erase
    // subnormal measurements that lie inside the fences.
    const double scale = std::max(std::abs(q1), std::abs(q3)) > limit / 4.0 ? 0.125 : 1.0;
    const double fence = 1.5 * (scale * q3 - scale * q1);
    const double lo = std::max(-limit * scale, scale * q1 - fence) / scale;
    const double hi = std::min(limit * scale, scale * q3 + fence) / scale;
    first = std::lower_bound(first, last, lo);
    last = std::upper_bound(first, last, hi);
  }
  if (*first == *(last - 1)) {
    return *first;
  }
  if (last - first > std::numeric_limits<int>::max()) {
    throw std::length_error("too many retained prism measurements");
  }
  const auto count = static_cast<int>(last - first);
  const double span = std::max(std::abs(*first), std::abs(*(last - 1)));
  int shift = 0;
  if (span > limit / count) {
    std::frexp(static_cast<double>(count), &shift);
    for (auto it = first; it != last; ++it) {
      *it = std::ldexp(*it, -shift);
    }
  }
  const double sum = seams::product::reduce(&*first, count, seams::product::reduction());
  const double mean = std::clamp(sum / count, *first, *(last - 1));
  return shift == 0 ? mean : std::ldexp(mean, shift);
}

/**
 * @details Function for getting the angular distance between two quaternions.
 * Returns the result in degrees.
 * @param[in] quat1 The first quaternion
 * @param[in] quat2 The second quaternion
 * @return The output angle between the input quaternions, in degrees
 */
double gen::angDistDegQuaternions(std::vector<double> quat1,
                                  std::vector<double> quat2) {
  // Scaling each input independently keeps both norms representable.
  const auto scale = [](std::vector<double> &q) {
    if (q.size() != 4) {
      return false;
    }
    double largest = 0.0;
    for (double v : q) {
      if (!std::isfinite(v)) {
        return false;
      }
      largest = std::max(largest, std::abs(v));
    }
    if (largest == 0.0) {
      return false;
    }
    for (double &v : q) {
      v /= largest;
    }
    return true;
  };
  if (!scale(quat1) || !scale(quat2)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  // q and -q represent the same rotation. The physical angle is twice
  // the acute angle between the quaternion axes.
#ifdef SEAMS_HAS_RGSAFEMATH
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  const double acute = rgsafemath_acute_angle_rad(quat1.data(), quat2.data(), 4);
  if (acute >= 0x1p-500) {
    return acute * (360.0 / gen::pi);
  }
  // A chord can be representable even when squaring its components
  // underflows. Use scaled norms on both normalized chords in that case.
  const auto norm = [](const std::vector<double> &q) {
    return rgsafemath_blue_norm2(q.data(), q.size());
  };
#else
  const auto norm = [](const std::vector<double> &q) {
    return std::hypot(std::hypot(q[0], q[1]), std::hypot(q[2], q[3]));
  };
#endif
  const double a = norm(quat1);
  const double b = norm(quat2);
  for (std::size_t i = 0; i < 4; ++i) {
    const double u = quat1[i] / a;
    const double v = quat2[i] / b;
    quat1[i] = u - v;
    quat2[i] = u + v;
  }
  const double diff = norm(quat1);
  const double sum = norm(quat2);
  const double chord = std::min(diff, sum);
  const double angle = chord < 0x1p-500 ? chord : 2.0 * std::atan2(chord, std::max(diff, sum));
  return angle * (360.0 / gen::pi);
}
