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
#include <cell_axis.hpp>
#include <generic.hpp>
#include <hydrogen_owner.hpp>
#include <image_row.hpp>
#include <linkcell.hpp>
#include <near_rows.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>
#include <team_run.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>

#include <citations_registry.hpp>
#include <rgsafemath.h>
#include <vec3.hpp>

#include <algorithm>
#include <array>
#include <vector>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <unordered_map>

namespace vec3 = seams::vec3;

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

// Calls visit(distance, displacement) for each partner but the centre itself, at its
// nearest image or with `wraps` at its fractional wrap.
template <class Visit>
void visitPartners(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const gen::FracBox &box, int centre, const std::vector<int> &partners,
    bool wraps, Visit visit) {
  const auto &origin = cloud.pts[static_cast<std::size_t>(centre)];
  for (const int partner : partners) {
    if (partner == centre) {
      continue;
    }
    const auto &point = cloud.pts[static_cast<std::size_t>(partner)];
    const auto dr = wraps ? gen::fracDelta(box, point.x, point.y, point.z, origin.x,
                                           origin.y, origin.z)
                          : gen::exactDelta(box, point.x, point.y, point.z, origin.x,
                                            origin.y, origin.z);
    const double r2 = vec3::squared(dr);
    double r;
    if (std::isnormal(r2)) {
      r = rgsafemath::sqrt_inline(r2);
    } else {
      // A representable separation can have a zero or infinite square.
      seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
      r = rgsafemath_blue_norm2(dr.data(), dr.size());
      if (!(r > 0.0) || !std::isfinite(r)) {
        throw std::invalid_argument(
            "a selected centre and partner need a finite nonzero separation");
      }
    }
    visit(r, dr);
  }
}

// The fifth smallest square of a row, so a tie at the fourth place stays in reach.
double fifthSquare(std::span<const double> squares) {
  std::array<double, 5> least;
  least.fill(std::numeric_limits<double>::infinity());
  for (const double d2 : squares) {
    if (d2 < least[4]) {
      std::size_t hole = 4;
      for (; hole > 0 && d2 < least[hole - 1]; --hole) {
        least[hole] = least[hole - 1];
      }
      least[hole] = d2;
    }
  }
  return least[4];
}

// The partners in a row with a square of at most reach, and the least square past it.
double partnersWithin(const nneigh::NearRows::Row &row, double reach, std::vector<int> &near) {
  near.resize(row.size());
  double outside = std::numeric_limits<double>::infinity();
  std::size_t found = 0;
  for (std::size_t k = 0; k < row.size(); ++k) {
    const double d2 = row.squares[k];
    const bool inside = d2 <= reach;
    near[found] = row.atoms[k];
    found += inside ? 1 : 0;
    outside = !inside && d2 < outside ? d2 : outside;
  }
  near.resize(found);
  return outside;
}

// The batch kernel and exactDelta round apart by a few ulps, so a reach passes
// the bound it stands for and the visitor decides on its own distance.
constexpr double kReachGuard = 1.0 + 0x1p-40;

// Calls settle(place, row, memory, wraps) for every centre as NearRows::eachWith does.
// The search for the nearest image refuses a cell with an edge of 2^510 or more. A
// centre then gets one row without a partner, and `wraps` is true.
template <class Memory, class Settle>
void settleCentres(const nneigh::NearRows &rows, std::size_t centres, const Settle &settle) {
  using Row = nneigh::NearRows::Row;
  try {
    rows.eachWith<Memory>([&](std::size_t place, const Row &row, Memory &memory) {
      return settle(place, row, memory, false);
    });
  } catch (const gen::mic::RangeError &) {
    Memory memory;
    const Row none{{}, {}, {}, std::numeric_limits<double>::infinity(), true};
    for (std::size_t place = 0; place < centres; ++place) {
      settle(place, none, memory, true);
    }
  }
}

// Variance is invariant under translation. Subtract the first gap so a
// nearly uniform sequence retains differences below one ulp of its mean. The caller
// cites rgsafemath, once for all of its centres.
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
    exponent = rgsafemath::frexp_exponent_inline(largest);
    for (double &d : radii) {
      d = rgsafemath::ldexp_inline(d, -exponent);
    }
  }
  double mean = 0.0, variance = 0.0;
  if (rgsafemath_welford_variance_pop(radii.data(), n, &mean, &variance) != RGSAFEMATH_OK) {
    throw std::runtime_error("cannot compute the LSI gap variance");
  }
  return rgsafemath::ldexp_inline(variance, 2 * exponent);
}

double angularTerm(const RadialPartner &a, const RadialPartner &b,
                   seams::product::Mode product) {
  const auto &u = a.direction;
  const auto &v = b.direction;
  const double cosine = product == seams::product::Mode::Fp64
                            ? vec3::dot(u, v)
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

// The order of the partners of one centre, four or more, from the angles between
// each two of them.
double shellOrder(std::vector<RadialPartner> &shell, bool nearest, seams::product::Mode product,
                  seams::product::Reduction reduction) {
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
    return tetrahedron(shell.data(), product, reduction);
  }
  double angular = 0.0;
  std::vector<double> terms;
  std::vector<double> rows;
  const bool fold = reduction == seams::product::Reduction::Left;
  // A local shell fits in a single reduction. For dense selections
  // reduce each row of the pair triangle to keep storage linear.
  const bool split = !fold && neighbours > 64;
  const bool stream = split && reduction == seams::product::Reduction::Repro;
  rgsafemath_repro_acc_t accumulator;
  if (stream) {
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
    seams::cite::please_cite(seams::cite::CiteKey::DemmelNguyen2015);
    accumulator = rgsafemath_repro_acc_init();
  }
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
      // Row boundaries must not round partial reproducible sums.
      if (stream) {
        rgsafemath_repro_acc_add_slice(&accumulator, terms.data(), terms.size());
        terms.clear();
        continue;
      }
      rows.push_back(seams::product::reduce(
          terms.data(), static_cast<int>(terms.size()), reduction));
      terms.clear();
    }
  }
  if (stream) {
    angular = rgsafemath_repro_acc_finalize(&accumulator);
  }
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
  return 1.0 - norm * angular;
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
  if (!nneigh::setBoxFromLammpsEdges(geometry, ox, oy, oz, lx, ly, lz, xy, xz, yz)) {
    throw std::invalid_argument("local water order requires a periodic cell");
  }
  std::fill(result.begin(), result.end(), std::numeric_limits<double>::quiet_NaN());
  if (n < (angles ? 5U : 3U)) {
    return;
  }
  const auto box = gen::makeFracBox(geometry);
  const auto lattice = nneigh::lammpsBoxToLinkcell(geometry);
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
  const seams::CallerOnly alone(
      n < static_cast<std::size_t>(seams::solo::nearestAtoms(static_cast<int>(k))));
  const seams::team::Session placed;
  seams::prepareCompute();
  lc_set_threads(seams::poolFor(static_cast<int>(n)));
  seams::team::search([&] {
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
        const double r = vec3::norm(dr);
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

  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  std::vector<double> radii;
  for (std::size_t i = 0; i < n; ++i) {
    radii.clear();
    double outside = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < k; ++j) {
      const double r = rgsafemath::sqrt_inline(squared[i * k + j]);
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
        const double r = vec3::norm(dr);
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
  // The fifth partner tells whether the fourth place has a tie.
  const nneigh::NearRows rows(cloud, centreAtoms, partnerAtoms,
                              nearest ? nneigh::NearRows::reachFor(cloud, partnerAtoms.size(), 5)
                                      : cutoff * (1.0 + 0x1p-20),
                              200.0);
  struct Memory {
    std::vector<RadialPartner> shell;
    std::vector<int> near;
  };
  settleCentres<Memory>(rows, centreAtoms.size(), [&](std::size_t place,
                                                      const nneigh::NearRows::Row &row,
                                                      Memory &memory, bool wraps) {
    const double bound = nearest ? fifthSquare(row.squares) : cutoff * cutoff;
    if (!row.last && !(bound * kReachGuard < row.sure)) {
      return false;
    }
    // A square that left the range of a normal number ranks no partner.
    const bool ranked = !wraps && std::isnormal(bound);
    if (ranked) {
      partnersWithin(row, bound * kReachGuard, memory.near);
    }
    auto &shell = memory.shell;
    shell.clear();
    visitPartners(cloud, box, centreAtoms[place], ranked ? memory.near : partnerAtoms, wraps,
                  [&](double r, const auto &dr) {
                    if (nearest || r <= cutoff) {
                      shell.push_back({r, dr});
                    }
                  });
    result[place] = shell.size() < 4 ? nan : shellOrder(shell, nearest, product, reduction);
    return true;
  });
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
  // The closest partner beyond the cutoff is among the first 18 of a liquid.
  const nneigh::NearRows rows(
      cloud, centreAtoms, partnerAtoms,
      std::max(1.25 * cutoff, nneigh::NearRows::reachFor(cloud, partnerAtoms.size(), 5)), 150.0);
  struct Memory {
    std::vector<double> radii;
    std::vector<int> near;
  };
  settleCentres<Memory>(rows, centreAtoms.size(), [&](std::size_t place,
                                                      const nneigh::NearRows::Row &row,
                                                      Memory &memory, bool wraps) {
    const double past = partnersWithin(row, cutoff * cutoff * kReachGuard, memory.near);
    if (!row.last && !(past < row.sure)) {
      return false;
    }
    // A square that left the range of a normal number gives no distance.
    const bool ranked = !wraps && std::isnormal(past);
    double outside = ranked ? rgsafemath::sqrt_inline(past)
                            : std::numeric_limits<double>::infinity();
    auto &radii = memory.radii;
    radii.clear();
    // Shiratani-Sasai includes the gap to the closest partner beyond
    // the cutoff. Other exterior distances cannot enter the variance.
    visitPartners(cloud, box, centreAtoms[place], ranked ? memory.near : partnerAtoms, wraps,
                  [&](double r, const auto &) {
                    if (r <= cutoff) {
                      radii.push_back(r);
                    } else {
                      outside = std::min(outside, r);
                    }
                  });
    std::sort(radii.begin(), radii.end());
    result[place] =
        radii.empty() || !std::isfinite(outside) ? nan : gapVariance(radii, outside);
    return true;
  });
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
  nneigh::dumpCellLengths(yCloud, lengths);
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
  const gen::FracBox box = gen::makeFracBox(yCloud);
  const auto &p0 = yCloud.pts[static_cast<std::size_t>(origin)];
  xs[0] = p0.x;
  ys[0] = p0.y;
  zs[0] = p0.z;
  for (int k = 1; k < ringSize; k++) {
    const auto dr = gen::relDist(box, yCloud, origin, ring[static_cast<std::size_t>(k)]);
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

// cos(3 phi) for the dihedral phi of H1-O1-O2-H2, from MIC displacements
// O1-H1, O2-O1, H2-O2. With n1 = b1 x b2 and n2 = b2 x b3 the cosine and the
// sine of phi are in the ratio of x = n1.n2 and y = (n1.b3) |b2|, since
// n1 x n2 = (n1.b3) b2. Then cos(3 phi) is cos(phi) (1 - 4 sin(phi)^2), which
// takes one square root and no angle.
bool dihedralCos3(const std::array<double, 3> &b1, const std::array<double, 3> &b2,
                  const std::array<double, 3> &b3, double &out) {
  const auto n1 = vec3::cross(b1, b2);
  const auto n2 = vec3::cross(b2, b3);
  const double b2s = vec3::squared(b2);
  if (vec3::squared(n1) == 0.0 || vec3::squared(n2) == 0.0 || b2s == 0.0) {
    return false;
  }
  const double x = vec3::dot(n1, n2);
  const double triple = vec3::dot(n1, b3);
  const double y2 = triple * triple * b2s;
  const double r2 = x * x + y2;
  out = x / rgsafemath::sqrt_inline(r2) * (1.0 - 4.0 * (y2 / r2));
  return true;
}

int outerHydrogen(const gen::FracBox &box,
                  const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                  const std::vector<int> &hs, int otherO) {
  int best = -1;
  double bestD2 = -1.0;
  for (int h : hs) {
    const double d2 = vec3::squared(gen::relDist(box, yCloud, h, otherO));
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
  const auto [molecule, hydrogens] =
      bond::hydrogensByMolecule(yCloud, oxygenType, hydrogenType);
  const gen::FracBox box = gen::makeFracBox(yCloud);
  const auto reduction = seams::product::reduction();
  const bool fold = reduction == seams::product::Reduction::Left;
  for (int i = 0; i < yCloud.nop; i++) {
    const auto &pi = yCloud.pts[static_cast<std::size_t>(i)];
    if (pi.type != oxygenType) {
      continue;
    }
    const auto hit = hydrogens.find(molecule[static_cast<std::size_t>(i)]);
    if (hit == hydrogens.end()) {
      continue;
    }
    if (static_cast<std::size_t>(i) >= nList.size() ||
        nList[static_cast<std::size_t>(i)].size() < 2) {
      continue;
    }
    double acc = 0.0;
    int nPair = 0;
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
      const auto hjt = hydrogens.find(molecule[static_cast<std::size_t>(j)]);
      if (hjt == hydrogens.end()) {
        continue;
      }
      const int h1 = outerHydrogen(box, yCloud, hit->second, j);
      const int h2 = outerHydrogen(box, yCloud, hjt->second, i);
      if (h1 < 0 || h2 < 0) {
        continue;
      }
      const auto o1h1 = gen::relDist(box, yCloud, i, h1);
      const auto o2o1 = gen::relDist(box, yCloud, j, i);
      const auto h2o2 = gen::relDist(box, yCloud, h2, j);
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
      out[static_cast<std::size_t>(i)] =
          fold ? acc / nPair : seams::product::mean(terms.data(), nPair, reduction);
    }
  }
  return out;
}

double topoparam::meanFinite(const std::vector<double> &values) {
  return seams::product::meanOfFinite(values.data(), static_cast<int>(values.size()),
                                      seams::product::reduction());
}

namespace {

// The unit vector between two hydrogens of a water, and the atom IDs of these
// two, the lower one first.
struct HydrogenAxis {
  std::array<int, 2> atoms;
  std::array<double, 3> along;
};

std::unordered_map<int, HydrogenAxis>
hhAxes(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
       int oxygenType, int hydrogenType) {
  const auto [molecule, hydrogens] =
      bond::hydrogensByMolecule(cloud, oxygenType, hydrogenType);
  const auto id = [&](int i) { return cloud.pts[static_cast<std::size_t>(i)].atomID; };
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::unordered_map<int, HydrogenAxis> out;
  for (int i = 0; i < cloud.nop; i++) {
    if (cloud.pts[static_cast<std::size_t>(i)].type != oxygenType) {
      continue;
    }
    const int number = molecule[static_cast<std::size_t>(i)];
    const auto it = hydrogens.find(number);
    if (it == hydrogens.end() || it->second.size() < 2) {
      continue;
    }
    const int first = it->second[0];
    const int second = it->second[1];
    const auto dr = gen::relDist(box, cloud, first, second);
    const double n = vec3::norm(dr);
    if (n <= 0.0) {
      continue;
    }
    out[number] = {{id(first), id(second)}, {dr[0] / n, dr[1] / n, dr[2] / n}};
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
    // A water that took another hydrogen has a different pair, and no angle.
    if (it == a1.end() || it->second.atoms != kv.second.atoms) {
      continue;
    }
    if (vec3::dot(kv.second.along, it->second.along) <= 0.0) {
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
  const seams::CellAxis across = seams::cellAxis(yCloud, axis);
  const double L = across.length;
  if (!(L > 0.0) || !(layerWidth > 0.0)) {
    return out;
  }
  const int nLayers = std::max(1, static_cast<int>(rgsafemath::round_inline(L / layerWidth)));
  const double w = L / static_cast<double>(nLayers);
  out.cubicPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  out.hexPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  // Hexagonal sites first, then cubic ones, for each layer. The labelled sites
  // are gathered without a branch on the label.
  constexpr int block = 256;
  std::array<double, block> along;
  std::array<int, block> cubic;
  std::array<int, block> layer;
  std::vector<std::array<int, 2>> sites(static_cast<std::size_t>(nLayers));
  const auto label = [](molSys::atom_state_type type) { return 1U << static_cast<unsigned>(type); };
  const unsigned cubicLabels =
      label(molSys::atom_state_type::cubic) | label(molSys::atom_state_type::reCubic);
  const unsigned hexLabels =
      label(molSys::atom_state_type::hexagonal) | label(molSys::atom_state_type::reHex);
  const double molSys::Point<double>::*const coordinate = axis == 0   ? &molSys::Point<double>::x
                                                          : axis == 1 ? &molSys::Point<double>::y
                                                                      : &molSys::Point<double>::z;
  for (int from = 0; from < yCloud.nop; from += block) {
    const int to = std::min(from + block, yCloud.nop);
    const std::span<const molSys::Point<double>> points(yCloud.pts.data() + from,
                                                        static_cast<std::size_t>(to - from));
    // A liquid has no labelled site in most blocks.
    unsigned met = 0;
    for (const auto &p : points) {
      met |= label(p.iceType);
    }
    if ((met & (cubicLabels | hexLabels)) == 0) {
      continue;
    }
    std::size_t labelled = 0;
    const auto gather = [&](const auto &place) {
      for (const auto &p : points) {
        const unsigned own = label(p.iceType);
        along[labelled] = place(p);
        cubic[labelled] = static_cast<int>((own & cubicLabels) != 0);
        labelled += static_cast<std::size_t>((own & (cubicLabels | hexLabels)) != 0);
      }
    };
    if (across.leans) {
      gather([&](const auto &p) { return across.along(p); });
    } else {
      gather([&](const auto &p) { return p.*coordinate; });
    }
    rgsafemath::lanes::periodic_bins(along.data(), static_cast<int>(labelled), across.origin, L, w,
                                     nLayers, layer.data());
    for (std::size_t k = 0; k < labelled; k++) {
      ++sites[static_cast<std::size_t>(layer[k])][static_cast<std::size_t>(cubic[k])];
    }
  }
  int nC = 0;
  int nH = 0;
  for (std::size_t k = 0; k < sites.size(); k++) {
    out.hexPerLayer[k] = sites[k][0];
    out.cubicPerLayer[k] = sites[k][1];
    nH += sites[k][0];
    nC += sites[k][1];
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
  const seams::CellAxis across = seams::cellAxis(yCloud, axis);
  const double L = across.length;
  if (!(L > 0.0) || !(layerWidth > 0.0)) {
    return out;
  }
  const int nLayers = std::max(1, static_cast<int>(rgsafemath::round_inline(L / layerWidth)));
  const double w = L / static_cast<double>(nLayers);
  out.cubicPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  out.hexPerLayer.assign(static_cast<std::size_t>(nLayers), 0);
  int nBasal = 0;
  int nEq = 0;
  const std::size_t nR = rings.size();
  const gen::FracBox box = gen::makeFracBox(yCloud);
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
    const double z0 = across.along(yCloud.pts[static_cast<std::size_t>(a0)]);
    double disp = 0.0;
    for (std::size_t k = 1; k < rings[r].size(); k++) {
      const int a = rings[r][k];
      if (a < 0 || a >= yCloud.nop) {
        continue;
      }
      const auto dr = gen::relDist(box, yCloud, a, a0);
      disp += across.along(dr[0], dr[1], dr[2]);
    }
    const double acc =
        z0 + disp / static_cast<double>(rings[r].size());
    std::array<int, 8> at{};
    rgsafemath::lanes::periodic_bins(&acc, 1, across.origin, L, w, nLayers, at.data());
    const int layer = at[0];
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
