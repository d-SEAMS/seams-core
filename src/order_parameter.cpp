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

#include <order_parameter.hpp>
#include <generic.hpp>
#include <linkcell.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <thread_team.hpp>

#ifdef SEAMS_HAS_RGSAFEMATH
#include <citations_registry.hpp>
#include <rgsafemath.h>
#endif

#include <algorithm>
#include <array>
#include <vector>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace {

struct RadialPartner {
  double distance;
  std::array<double, 3> direction;
};

std::vector<int> selectedAtoms(const std::vector<int> &selection, int n,
                               const char *name) {
  if (selection.empty()) {
    std::vector<int> all(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      all[static_cast<std::size_t>(i)] = i;
    }
    return all;
  }
  std::vector<int> checked = selection;
  for (const int atom : checked) {
    if (atom < 0 || atom >= n) {
      throw std::invalid_argument(std::string(name) +
                                  " selection is outside the cloud");
    }
  }
  return checked;
}

template <class Visit>
void visitPartners(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const gen::FracBox &box, int centre, const std::vector<int> &partners,
    Visit visit) {
  const auto &origin = cloud.pts[static_cast<std::size_t>(centre)];
  for (const int partner : partners) {
    if (partner == centre) {
      continue;
    }
    const auto &point = cloud.pts[static_cast<std::size_t>(partner)];
    const auto dr = gen::fracDelta(box, point.x, point.y, point.z, origin.x,
                                   origin.y, origin.z);
    const double r2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
    double r;
    if (std::isnormal(r2)) {
      r = std::sqrt(r2);
    } else {
      // A representable separation can have a zero or infinite square.
#ifdef SEAMS_HAS_RGSAFEMATH
      seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
      r = rgsafemath_blue_norm2(dr.data(), dr.size());
#else
      r = std::hypot(dr[0], dr[1], dr[2]);
#endif
      if (!(r > 0.0) || !std::isfinite(r)) {
        throw std::invalid_argument(
            "a selected centre and partner need a finite nonzero separation");
      }
    }
    visit(r, dr);
  }
}

// Variance is invariant under translation. Subtract the first gap so a
// nearly uniform sequence retains differences below one ulp of its mean.
double gapVariance(std::vector<double> &radii, double outside) {
  const std::size_t n = radii.size();
  if (n == 1) {
    return 0.0;
  }
  const double first = radii[1] - radii[0];
  double largest = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double next = i + 1 < n ? radii[i + 1] : outside;
    radii[i] = (next - radii[i]) - first;
    largest = std::max(largest, std::abs(radii[i]));
  }
  // Bound the sum of squared deviations even for INT_MAX partners.
  int exponent = 0;
  if (largest > 0x1p490 || (largest > 0.0 && largest < 0x1p-490)) {
    std::frexp(largest, &exponent);
    for (double &d : radii) {
      d = std::ldexp(d, -exponent);
    }
  }
  double mean = 0.0, variance = 0.0;
#ifdef SEAMS_HAS_RGSAFEMATH
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  if (rgsafemath_welford_variance_pop(radii.data(), n, &mean, &variance) != RGSAFEMATH_OK) {
    throw std::runtime_error("cannot compute the LSI gap variance");
  }
#else
  for (const double d : radii) {
    mean += d;
  }
  mean /= static_cast<double>(n);
  for (const double d : radii) {
    variance += (d - mean) * (d - mean);
  }
  variance /= static_cast<double>(n);
#endif
  return exponent == 0 ? variance : std::ldexp(variance, 2 * exponent);
}

double angularTerm(const RadialPartner &a, const RadialPartner &b,
                   seams::product::Mode product) {
  const auto &u = a.direction;
  const auto &v = b.direction;
  const double cosine =
      product == seams::product::Mode::Fp64
          ? u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
          : seams::product::realDotValue(u.data(), v.data(), 3, product);
  const double shifted = cosine + 1.0 / 3.0;
  return shifted * shifted;
}

// Four unit directions have six distinct pairs in the same order as
// the upper triangle of the variable-size shell.
double tetrahedron(const RadialPartner *shell, seams::product::Mode product,
                   seams::product::Reduction reduction) {
  std::array<double, 6> terms;
  std::size_t index = 0;
  for (std::size_t j = 0; j < 3; ++j) {
    for (std::size_t k = j + 1; k < 4; ++k) {
      terms[index++] = angularTerm(shell[j], shell[k], product);
    }
  }
  return 1.0 - (3.0 / 8.0) * seams::product::reduce(terms.data(), 6, reduction);
}

void selectNearestFour(std::vector<RadialPartner> &shell) {
  const auto closer = [](const RadialPartner &a, const RadialPartner &b) {
    return a.distance < b.distance;
  };
  if (shell.size() > 4) {
    // The fifth radius detects a tie across the selection boundary. Keep
    // the input order intact for the full sort when equal radii occur.
    std::array<RadialPartner, 5> first;
    std::partial_sort_copy(shell.begin(), shell.end(), first.begin(), first.end(), closer);
    if (first[0].distance < first[1].distance &&
        first[1].distance < first[2].distance &&
        first[2].distance < first[3].distance &&
        first[3].distance < first[4].distance) {
      std::copy_n(first.begin(), 4, shell.begin());
    } else {
      std::sort(shell.begin(), shell.end(), closer);
    }
    shell.resize(4);
  } else {
    std::sort(shell.begin(), shell.end(), closer);
  }
}

} // namespace

void topoparam::localWaterOrder(std::span<const double> xyz,
                                const std::array<double, 9> &cell,
                                WaterOrder measure, double cutoff,
                                std::span<double> result) {
  const std::size_t n = result.size();
  const bool angles = measure == WaterOrder::Tetrahedral;
  if (xyz.size() % 3 != 0 || xyz.size() / 3 != n ||
      n > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("local water order needs three coordinates per site");
  }
  if (!(cutoff > 0.0) || (!angles && !std::isfinite(cutoff))) {
    throw std::invalid_argument("invalid local water order cutoff");
  }
  molSys::PointCloud<molSys::Point<double>, double> geometry;
  const auto &[ox, oy, oz, lx, ly, lz, xy, xz, yz] = cell;
  if (!nneigh::setBoxFromLammpsEdges(geometry.box, geometry.boxLow,
                                     ox, oy, oz, lx, ly, lz, xy, xz, yz)) {
    throw std::invalid_argument("local water order requires a periodic cell");
  }
  std::fill(result.begin(), result.end(), std::numeric_limits<double>::quiet_NaN());
  if (n < (angles ? 5U : 3U)) {
    return;
  }
  const auto box = gen::makeFracBox(geometry);
  const auto lattice = nneigh::lammpsBoxToLinkcell(geometry.box, geometry.boxLow);
  const auto displacement = [&](std::size_t i, std::size_t j) {
    return gen::exactDelta(box, xyz[3 * j], xyz[3 * j + 1], xyz[3 * j + 2],
                           xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]);
  };

  // Keep a bounded set of candidates per centre. For a dense shell only
  // the rows lacking an exterior partner need a scan of the full frame.
  const std::size_t k = angles ? 4 : std::min<std::size_t>(n - 1, 12);
  if (n > std::vector<double>().max_size() / k) {
    throw std::length_error("local water order exceeds the neighbour buffer");
  }
  std::vector<int> indices(n * k);
  std::vector<double> squared(n * k);
  const seams::PinSession placed;
  seams::prepareCompute();
  lc_set_threads(seams::poolFor(static_cast<int>(n)));
  seams::withTeamAsleep(seams::teamWidth(), [&] {
    linkcell::knearest_into(xyz.data(), n, lattice, k, indices.data(),
                            indices.size(), nullptr, 0.0, squared.data());
  });

  if (angles) {
    const auto product = seams::product::mode();
    const auto reduction = seams::product::reduction();
    for (std::size_t i = 0; i < n; ++i) {
      std::array<RadialPartner, 4> shell;
      std::size_t j = 0;
      for (; j < shell.size(); ++j) {
        const auto slot = i * k + j;
        if (indices[slot] < 0 || !(squared[slot] > 0.0) ||
            squared[slot] > cutoff * cutoff) {
          break;
        }
        const auto dr = displacement(i, static_cast<std::size_t>(indices[slot]));
        const double r = std::sqrt(dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]);
        if (!(r > 0.0) || !std::isfinite(r)) {
          break;
        }
        shell[j] = {r, {dr[0] / r, dr[1] / r, dr[2] / r}};
      }
      if (j == shell.size()) {
        result[i] = tetrahedron(shell.data(), product, reduction);
      }
    }
    return;
  }

  std::vector<double> radii;
  for (std::size_t i = 0; i < n; ++i) {
    radii.clear();
    double outside = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < k; ++j) {
      const double r = std::sqrt(squared[i * k + j]);
      if (!(r < cutoff)) {
        outside = r;
        break;
      }
      radii.push_back(r);
    }
    if (radii.size() == k && k < n - 1) {
      radii.clear();
      for (std::size_t j = 0; j < n; ++j) {
        if (i == j) {
          continue;
        }
        const auto dr = displacement(i, j);
        const double r = std::sqrt(dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]);
        if (r < cutoff) {
          radii.push_back(r);
        } else {
          outside = std::min(outside, r);
        }
      }
      std::sort(radii.begin(), radii.end());
    }
    if (!radii.empty() && std::isfinite(outside)) {
      result[i] = gapVariance(radii, outside);
    }
  }
}

std::vector<double> topoparam::tetrahedralOrder(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<int> &centres, const std::vector<int> &partners,
    TetrahedralNeighbours convention, double cutoff) {
  const auto box = gen::makeFracBox(cloud);
  if (!box.ok) {
    throw std::invalid_argument("tetrahedral order requires a valid cell");
  }
  if (convention == TetrahedralNeighbours::WithinCutoff &&
      (!(cutoff > 0.0) || !std::isfinite(cutoff))) {
    throw std::invalid_argument("tetrahedral cutoff must be positive");
  }
  const int n = static_cast<int>(cloud.pts.size());
  const auto centreAtoms = selectedAtoms(centres, n, "centre");
  const auto partnerAtoms = selectedAtoms(partners, n, "partner");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> result(centreAtoms.size(), nan);
  const bool nearest = convention == TetrahedralNeighbours::NearestFour;
  const auto product = seams::product::mode();
  const auto reduction = seams::product::reduction();
  const bool fold = reduction == seams::product::Reduction::Left;
  std::vector<double> terms;
  std::vector<double> rows;
  std::vector<RadialPartner> shell;
  if (nearest) {
    shell.reserve(partnerAtoms.size());
  }
  for (std::size_t row = 0; row < centreAtoms.size(); ++row) {
    shell.clear();
    visitPartners(cloud, box, centreAtoms[row], partnerAtoms,
                  [&](double r, const auto &dr) {
                    if (nearest || r <= cutoff) {
                      shell.push_back({r, dr});
                    }
                  });
    if (shell.size() < 4) {
      continue;
    }
    if (nearest) {
      selectNearestFour(shell);
    } else {
      std::sort(shell.begin(), shell.end(),
                [](const RadialPartner &a, const RadialPartner &b) {
                  return a.distance < b.distance;
                });
    }
    const std::size_t neighbours = shell.size();
    for (auto &partner : shell) {
      for (double &component : partner.direction) {
        component /= partner.distance;
      }
    }
    if (neighbours == 4) {
      result[row] = tetrahedron(shell.data(), product, reduction);
      continue;
    }
    double angular = 0.0;
    terms.clear();
    rows.clear();
    // A local shell fits in a single reduction. For dense selections
    // reduce each row of the pair triangle to keep storage linear.
    const bool split = !fold && neighbours > 64;
#ifdef SEAMS_HAS_RGSAFEMATH
    const bool stream = split && reduction == seams::product::Reduction::Repro;
    rgsafemath_repro_acc_t accumulator;
    if (stream) {
      seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
      seams::cite::please_cite(seams::cite::CiteKey::DemmelNguyen2015);
      accumulator = rgsafemath_repro_acc_init();
    }
#endif
    for (std::size_t j = 0; j + 1 < neighbours; ++j) {
      for (std::size_t k = j + 1; k < neighbours; ++k) {
        const double term = angularTerm(shell[j], shell[k], product);
        if (fold) {
          angular += term;
        } else {
          terms.push_back(term);
        }
      }
      if (split) {
#ifdef SEAMS_HAS_RGSAFEMATH
        // Row boundaries must not round partial reproducible sums.
        if (stream) {
          rgsafemath_repro_acc_add_slice(&accumulator, terms.data(), terms.size());
          terms.clear();
          continue;
        }
#endif
        rows.push_back(seams::product::reduce(
            terms.data(), static_cast<int>(terms.size()), reduction));
        terms.clear();
      }
    }
#ifdef SEAMS_HAS_RGSAFEMATH
    if (stream) {
      angular = rgsafemath_repro_acc_finalize(&accumulator);
    }
#endif
    if (!fold && (!split || !rows.empty())) {
      const auto &values = split ? rows : terms;
      angular = seams::product::reduce(
          values.data(), static_cast<int>(values.size()), reduction);
    }
    // An isotropic pair has <(cos psi + 1/3)^2> = 4/9, so this factor puts
    // the ideal-gas mean at zero for every N; it is 3/8 at N = 4.
    const double norm =
        9.0 / (2.0 * static_cast<double>(neighbours) *
               static_cast<double>(neighbours - 1));
    result[row] = 1.0 - norm * angular;
  }
  return result;
}

std::vector<double> topoparam::localStructureIndex(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<int> &centres, const std::vector<int> &partners,
    double cutoff) {
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    throw std::invalid_argument("LSI cutoff must be positive");
  }
  const auto box = gen::makeFracBox(cloud);
  if (!box.ok) {
    throw std::invalid_argument("LSI requires a valid cell");
  }
  const int n = static_cast<int>(cloud.pts.size());
  const auto centreAtoms = selectedAtoms(centres, n, "centre");
  const auto partnerAtoms = selectedAtoms(partners, n, "partner");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> result(centreAtoms.size(), nan);
  std::vector<double> radii;
  for (std::size_t row = 0; row < centreAtoms.size(); ++row) {
    radii.clear();
    double outside = std::numeric_limits<double>::infinity();
    // Shiratani-Sasai includes the gap to the closest partner beyond
    // the cutoff. Other exterior distances cannot enter the variance.
    visitPartners(cloud, box, centreAtoms[row], partnerAtoms,
                  [&](double r, const auto &) {
                    if (r <= cutoff) {
                      radii.push_back(r);
                    } else {
                      outside = std::min(outside, r);
                    }
                  });
    if (radii.empty() || !std::isfinite(outside)) {
      continue;
    }
    std::sort(radii.begin(), radii.end());
    result[row] = gapVariance(radii, outside);
  }
  return result;
}

/**
 * @details The average height of prism blocks remains relatively constant. We
 * have observed a average prism heights of 2.7-2.85 Angstrom for prisms
 * irrespective of the number of nodes. The equation is given by:
 *
 *  @f[
 *  Height_{n}% = \frac{N_n}{N_{max}} \times 100
 *  @f]
 *
 * Here, @f$N_{max} = H_{SWCT}/h_{avg}f$ and @f$N_{n}$ is the
 * number of prism blocks for n-sided prismatic phase.
 *
 * This means that the normalization factor, is the same for
 * every node number @f$n@f$.
 */
double topoparam::normHeightPercent(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int nPrisms,
    double avgPrismHeight) {
  //
  double hPercent;       // Normalized height percent
  double nanoTubeHeight; // Height of the SWCT
  double numberMax; // Maximum number possible, given the average prism height

  // ---------------------------------------
  // Calculate the height of the SWCT
  // This is the longest recovered cell length
  double lengths[3];
  nneigh::dumpCellLengths(yCloud.box, yCloud.boxLow, lengths);
  nanoTubeHeight = std::max(lengths[0], std::max(lengths[1], lengths[2]));
  // ---------------------------------------
  // Calculate the maximum possible height, given the average prism height
  // and the height of the nanotube
  numberMax = nanoTubeHeight / avgPrismHeight;
  // ---------------------------------------
  // Calculate the normalized height percentage
  hPercent = nPrisms / numberMax * 100.0;

  return hPercent;
}

/**
 * @details The average height of prism blocks remains relatively constant. We
 * have observed a average prism heights of 2.7-2.85 Angstrom for prisms
 * irrespective of the number of nodes. The equation is given by:
 *
 *  @f[
 *  Height_{n}% = \frac{N_n}{N_{max}} \times 100
 *  @f]
 *
 * Here, \f$N_{max} = H_{SWCT}/h_{avg}f$ and \f$N_{n}$ is the
 * number of prism blocks for n-sided prismatic phase.
 *
 * This means that the normalization factor, is the same for
 * every node number \f$n\f$.
 */
std::vector<double> topoparam::calcCoverageArea(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &rings, double sheetArea) {
  //
  double areaXY, areaXZ, areaYZ;   // Total coverage area
  std::vector<double> singleAreas; // Area of single rings

  // ---------------------------------------
  // Initialization
  areaXY = 0.0;
  areaXZ = 0.0;
  areaYZ = 0.0;
  // ---------------------------------------
  // Loop through all the rings
  for (int iring = 0; iring < rings.size(); iring++) {
    // Get the coverage area for the current ring
    singleAreas = topoparam::projAreaSingleRing(yCloud, rings[static_cast<std::size_t>(iring)]);
    // Add these to the total coverage area
    areaXY += singleAreas[0];
    areaXZ += singleAreas[1];
    areaYZ += singleAreas[2];
  } // end of loop through all the rings
  // ---------------------------------------
  // Normalize the coverage area by the sheet area
  areaXY = areaXY / sheetArea * 100.0;
  areaXZ = areaXZ / sheetArea * 100.0;
  areaYZ = areaYZ / sheetArea * 100.0;

  return {areaXY, areaXZ, areaYZ};
}

/**
 * @details Calculates the coverage area/ projected area of a single ring
 *  given the ring and the PointCloud.
 */
std::vector<double> topoparam::projAreaSingleRing(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &ring) {
  //
  const int ringSize = static_cast<int>(ring.size());
  if (ringSize < 3) {
    return {0.0, 0.0, 0.0};
  }
  double areaXY = 0.0;
  double areaXZ = 0.0;
  double areaYZ = 0.0;
  double x_iatom, y_iatom, z_iatom;
  double x_jatom, y_jatom, z_jatom;

  // Unwrap every vertex against ring[0]. Pairwise MIC per edge is not a
  // ring unwrap: shoelace needs one origin.
  std::vector<double> xs(static_cast<std::size_t>(ringSize));
  std::vector<double> ys(static_cast<std::size_t>(ringSize));
  std::vector<double> zs(static_cast<std::size_t>(ringSize));
  const int origin = ring[0];
  const auto &p0 = yCloud.pts[static_cast<std::size_t>(origin)];
  xs[0] = p0.x;
  ys[0] = p0.y;
  zs[0] = p0.z;
  for (int k = 1; k < ringSize; k++) {
    const auto dr = gen::relDist(yCloud, origin, ring[static_cast<std::size_t>(k)]);
    xs[static_cast<std::size_t>(k)] = p0.x - dr[0];
    ys[static_cast<std::size_t>(k)] = p0.y - dr[1];
    zs[static_cast<std::size_t>(k)] = p0.z - dr[2];
  }

  for (int k = 0; k < ringSize; k++) {
    const int kn = (k + 1) % ringSize;
    x_iatom = xs[static_cast<std::size_t>(k)];
    y_iatom = ys[static_cast<std::size_t>(k)];
    z_iatom = zs[static_cast<std::size_t>(k)];
    x_jatom = xs[static_cast<std::size_t>(kn)];
    y_jatom = ys[static_cast<std::size_t>(kn)];
    z_jatom = zs[static_cast<std::size_t>(kn)];
    areaXY += (x_jatom + x_iatom) * (y_jatom - y_iatom);
    areaXZ += (x_jatom + x_iatom) * (z_jatom - z_iatom);
    areaYZ += (y_jatom + y_iatom) * (z_jatom - z_iatom);
  }
  areaXY *= 0.5;
  areaXZ *= 0.5;
  areaYZ *= 0.5;

  // Absolute area
  areaXY = std::abs(areaXY);
  areaXZ = std::abs(areaXZ);
  areaYZ = std::abs(areaYZ);

  return {areaXY, areaXZ, areaYZ};
}

namespace {

std::array<double, 3> cross3(const std::array<double, 3> &a,
                             const std::array<double, 3> &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

double dot3(const std::array<double, 3> &a, const std::array<double, 3> &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

double norm2(const std::array<double, 3> &a) { return dot3(a, a); }

// Dihedral of H1-O1-O2-H2 from MIC displacements O1-H1, O2-O1, H2-O2.
bool dihedralCos3(const std::array<double, 3> &b1, const std::array<double, 3> &b2,
                  const std::array<double, 3> &b3, double &out) {
  const auto n1 = cross3(b1, b2);
  const auto n2 = cross3(b2, b3);
  const double n1s = norm2(n1);
  const double n2s = norm2(n2);
  const double b2s = norm2(b2);
  if (n1s == 0.0 || n2s == 0.0 || b2s == 0.0) {
    return false;
  }
  const auto n1xn2 = cross3(n1, n2);
  const double phi = std::atan2(dot3(n1xn2, b2) / std::sqrt(b2s), dot3(n1, n2));
  out = std::cos(3.0 * phi);
  return true;
}

int outerHydrogen(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                  const std::vector<int> &hs, int otherO) {
  int best = -1;
  double bestD2 = -1.0;
  for (int h : hs) {
    const auto dr = gen::relDist(yCloud, h, otherO);
    const double d2 = norm2(dr);
    if (d2 > bestD2) {
      bestD2 = d2;
      best = h;
    }
  }
  return best;
}

} // namespace

std::vector<double>
topoparam::rodgerF4(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    const std::vector<std::vector<int>> &nList, int oxygenType,
                    int hydrogenType) {
  std::vector<double> out(static_cast<std::size_t>(yCloud.nop),
                          std::numeric_limits<double>::quiet_NaN());
  if (yCloud.nop <= 0) {
    return out;
  }
  std::unordered_map<int, std::vector<int>> hydrogens;
  for (int i = 0; i < yCloud.nop; i++) {
    if (yCloud.pts[static_cast<std::size_t>(i)].type == hydrogenType) {
      hydrogens[yCloud.pts[static_cast<std::size_t>(i)].molID].push_back(i);
    }
  }
  for (int i = 0; i < yCloud.nop; i++) {
    const auto &pi = yCloud.pts[static_cast<std::size_t>(i)];
    if (pi.type != oxygenType) {
      continue;
    }
    const auto hit = hydrogens.find(pi.molID);
    if (hit == hydrogens.end() || hit->second.empty()) {
      continue;
    }
    if (static_cast<std::size_t>(i) >= nList.size() ||
        nList[static_cast<std::size_t>(i)].size() < 2) {
      continue;
    }
    double acc = 0.0;
    int nPair = 0;
    const bool fold =
        seams::product::reduction() == seams::product::Reduction::Left;
    std::vector<double> terms;
    for (std::size_t m = 1; m < nList[static_cast<std::size_t>(i)].size(); m++) {
      const int jid = nList[static_cast<std::size_t>(i)][m];
      const auto it = yCloud.idIndexMap.find(jid);
      if (it == yCloud.idIndexMap.end()) {
        continue;
      }
      const int j = it->second;
      if (j < 0 || j >= yCloud.nop || j == i) {
        continue;
      }
      const auto &pj = yCloud.pts[static_cast<std::size_t>(j)];
      if (pj.type != oxygenType) {
        continue;
      }
      const auto hjt = hydrogens.find(pj.molID);
      if (hjt == hydrogens.end() || hjt->second.empty()) {
        continue;
      }
      const int h1 = outerHydrogen(yCloud, hit->second, j);
      const int h2 = outerHydrogen(yCloud, hjt->second, i);
      if (h1 < 0 || h2 < 0) {
        continue;
      }
      const auto o1h1 = gen::relDist(yCloud, i, h1);
      const auto o2o1 = gen::relDist(yCloud, j, i);
      const auto h2o2 = gen::relDist(yCloud, h2, j);
      double c3 = 0.0;
      if (dihedralCos3(o1h1, o2o1, h2o2, c3)) {
        if (fold) {
          acc += c3;
        } else {
          terms.push_back(c3);
        }
        ++nPair;
      }
    }
    if (nPair > 0) {
      const double sum =
          fold ? acc
               : seams::product::reduce(terms.data(), static_cast<int>(terms.size()),
                                        seams::product::reduction());
      out[static_cast<std::size_t>(i)] = sum / static_cast<double>(nPair);
    }
  }
  return out;
}

double topoparam::meanFinite(const std::vector<double> &values) {
  if (seams::product::reduction() != seams::product::Reduction::Left) {
    return seams::product::meanOfFinite(values.data(), static_cast<int>(values.size()),
                                        seams::product::reduction());
  }
  double acc = 0.0;
  int n = 0;
  for (double v : values) {
    if (std::isfinite(v)) {
      acc += v;
      ++n;
    }
  }
  if (n == 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return acc / static_cast<double>(n);
}

namespace {

std::unordered_map<int, std::array<double, 3>>
hhAxes(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
       int oxygenType, int hydrogenType) {
  std::unordered_map<int, std::vector<int>> hs;
  std::unordered_map<int, std::array<double, 3>> out;
  for (int i = 0; i < cloud.nop; i++) {
    if (cloud.pts[static_cast<std::size_t>(i)].type != hydrogenType) {
      continue;
    }
    hs[cloud.pts[static_cast<std::size_t>(i)].molID].push_back(i);
  }
  for (const auto &p : cloud.pts) {
    if (p.type != oxygenType) {
      continue;
    }
    const auto it = hs.find(p.molID);
    if (it == hs.end() || it->second.size() < 2) {
      continue;
    }
    const auto dr = gen::relDist(cloud, it->second[0], it->second[1]);
    std::array<double, 3> v = {dr[0], dr[1], dr[2]};
    const double n =
        std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    if (n <= 0.0) {
      continue;
    }
    out[p.molID] = {v[0] / n, v[1] / n, v[2] / n};
  }
  return out;
}

} // namespace

double topoparam::jumpRotorTau90(
    const molSys::PointCloud<molSys::Point<double>, double> &frame0,
    const molSys::PointCloud<molSys::Point<double>, double> &frame1, double dt,
    int oxygenType, int hydrogenType) {
  if (!(dt > 0.0)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const auto a0 = hhAxes(frame0, oxygenType, hydrogenType);
  const auto a1 = hhAxes(frame1, oxygenType, hydrogenType);
  for (const auto &kv : a0) {
    const auto it = a1.find(kv.first);
    if (it == a1.end()) {
      continue;
    }
    const double dot = kv.second[0] * it->second[0] +
                       kv.second[1] * it->second[1] +
                       kv.second[2] * it->second[2];
    if (dot <= 0.0) {
      return dt;
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

topoparam::LayerStack
topoparam::layerCubicity(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int axis,
    double layerWidth) {
  LayerStack out;
  if (yCloud.nop <= 0 || axis < 0 || axis > 2 || yCloud.box.size() < 3) {
    return out;
  }
  const double L = yCloud.box[static_cast<std::size_t>(axis)];
  if (!(L > 0.0) || !(layerWidth > 0.0)) {
    return out;
  }
  const int nLayers = std::max(1, static_cast<int>(std::lround(L / layerWidth)));
  const double w = L / static_cast<double>(nLayers);
  out.cubicPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  out.hexPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  int nC = 0;
  int nH = 0;
  const double lo = yCloud.boxLow.size() > static_cast<std::size_t>(axis)
                        ? yCloud.boxLow[static_cast<std::size_t>(axis)]
                        : 0.0;
  for (int i = 0; i < yCloud.nop; i++) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
    const bool cubic = p.iceType == molSys::atom_state_type::cubic ||
                       p.iceType == molSys::atom_state_type::reCubic;
    const bool hex = p.iceType == molSys::atom_state_type::hexagonal ||
                     p.iceType == molSys::atom_state_type::reHex;
    if (!cubic && !hex) {
      continue;
    }
    const double coord = axis == 0 ? p.x : (axis == 1 ? p.y : p.z);
    double u = coord - lo;
    u -= L * std::floor(u / L);
    if (u < 0.0) {
      u += L;
    }
    if (u >= L) {
      u = 0.0;
    }
    int layer = static_cast<int>(std::floor(u / w));
    if (layer < 0) {
      layer = 0;
    }
    if (layer >= nLayers) {
      layer = nLayers - 1;
    }
    if (cubic) {
      ++out.cubicPerLayer[static_cast<std::size_t>(layer)];
      ++nC;
    } else {
      ++out.hexPerLayer[static_cast<std::size_t>(layer)];
      ++nH;
    }
  }
  out.phiC = (nC + nH) > 0
                 ? static_cast<double>(nC) / static_cast<double>(nC + nH)
                 : 0.0;
  out.sequence.resize(static_cast<std::size_t>(nLayers), '.');
  for (int k = 0; k < nLayers; k++) {
    const int c = out.cubicPerLayer[static_cast<std::size_t>(k)];
    const int h = out.hexPerLayer[static_cast<std::size_t>(k)];
    if (c == 0 && h == 0) {
      out.sequence[static_cast<std::size_t>(k)] = '.';
    } else if (c > h) {
      out.sequence[static_cast<std::size_t>(k)] = 'C';
    } else if (h > c) {
      out.sequence[static_cast<std::size_t>(k)] = 'H';
    } else {
      out.sequence[static_cast<std::size_t>(k)] = 'M';
    }
  }
  return out;
}

topoparam::LayerStack
topoparam::tumLayerStack(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &rings, const std::vector<bool> &basal,
    const std::vector<bool> &equatorial, int axis, double layerWidth) {
  LayerStack out;
  if (yCloud.nop <= 0 || axis < 0 || axis > 2 || yCloud.box.size() < 3) {
    return out;
  }
  const double L = yCloud.box[static_cast<std::size_t>(axis)];
  if (!(L > 0.0) || !(layerWidth > 0.0)) {
    return out;
  }
  const int nLayers = std::max(1, static_cast<int>(std::lround(L / layerWidth)));
  const double w = L / static_cast<double>(nLayers);
  out.cubicPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  out.hexPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  const double lo = yCloud.boxLow.size() > static_cast<std::size_t>(axis)
                        ? yCloud.boxLow[static_cast<std::size_t>(axis)]
                        : 0.0;
  int nBasal = 0;
  int nEq = 0;
  const std::size_t nR = rings.size();
  for (std::size_t r = 0; r < nR; r++) {
    if (rings[r].size() != 6) {
      continue;
    }
    const bool h = r < basal.size() && basal[r];
    const bool c = r < equatorial.size() && equatorial[r];
    if (!h && !c) {
      continue;
    }
    const int a0 = rings[r][0];
    if (a0 < 0 || a0 >= yCloud.nop) {
      continue;
    }
    // Centroid is z0 + mean MIC displacement. Averaging unwrapped
    // z0+dr values does not preserve a planar ring at k * w.
    const double z0 = axis == 0 ? yCloud.pts[static_cast<std::size_t>(a0)].x
                                : (axis == 1 ? yCloud.pts[static_cast<std::size_t>(a0)].y
                                             : yCloud.pts[static_cast<std::size_t>(a0)].z);
    double disp = 0.0;
    for (std::size_t k = 1; k < rings[r].size(); k++) {
      const int a = rings[r][k];
      if (a < 0 || a >= yCloud.nop) {
        continue;
      }
      const auto dr = gen::relDist(yCloud, a, a0);
      disp += axis == 0 ? dr[0] : (axis == 1 ? dr[1] : dr[2]);
    }
    const double acc =
        z0 + disp / static_cast<double>(rings[r].size());
    double u = acc - lo;
    u -= L * std::floor(u / L);
    if (u < 0.0) {
      u += L;
    }
    if (u >= L) {
      u = 0.0;
    }
    int layer = static_cast<int>(std::floor(u / w));
    if (layer < 0) {
      layer = 0;
    }
    if (layer >= nLayers) {
      layer = nLayers - 1;
    }
    if (c) {
      ++out.cubicPerLayer[static_cast<std::size_t>(layer)];
      ++nEq;
    } else {
      ++out.hexPerLayer[static_cast<std::size_t>(layer)];
      ++nBasal;
    }
  }
  out.phiC = (nBasal + nEq) > 0
                 ? static_cast<double>(nEq) / static_cast<double>(nBasal + nEq)
                 : 0.0;
  out.sequence.resize(static_cast<std::size_t>(nLayers), '.');
  for (int k = 0; k < nLayers; k++) {
    const int c = out.cubicPerLayer[static_cast<std::size_t>(k)];
    const int h = out.hexPerLayer[static_cast<std::size_t>(k)];
    if (c == 0 && h == 0) {
      out.sequence[static_cast<std::size_t>(k)] = '.';
    } else if (c > h) {
      out.sequence[static_cast<std::size_t>(k)] = 'C';
    } else if (h > c) {
      out.sequence[static_cast<std::size_t>(k)] = 'H';
    } else {
      out.sequence[static_cast<std::size_t>(k)] = 'M';
    }
  }
  return out;
}
