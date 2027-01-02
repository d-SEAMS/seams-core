#include "crystal_lattice.hpp"
#include "fresh_temp.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bop.hpp>
#include <cpu_features.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <ozaki.hpp>
#include <seams_input.hpp>
#include <steinhardt_device.hpp>
#include <ylm_batch.hpp>

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

TEST_CASE("radialCoord converts Cartesian to spherical angles", "[bop]") {
  // Point along the z-axis: (0, 0, 1)
  // Polar angle (theta) should be 0, azimuth (phi) should be 0
  std::array<double, 3> zAxis = {0.0, 0.0, 1.0};
  auto angles = sph::radialCoord(zAxis);

  // angles[1] is the polar angle (theta from z-axis)
  REQUIRE_THAT(angles[1], Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("polar angles retain transverse motion near a pole and at extreme scales", "[bop]") {
  const auto near = sph::radialCoord({1e-12, 0.0, 1.0});
  REQUIRE_THAT(near[1], Catch::Matchers::WithinRel(1e-12, 1e-14));
  const auto south = sph::radialCoord({0.0, 0.0, -1.0});
  REQUIRE_THAT(south[1], Catch::Matchers::WithinAbs(M_PI, 1e-15));
  for (double scale : {1e-200, 1.0, 1e200, std::numeric_limits<double>::max()}) {
    CAPTURE(scale);
    std::feclearexcept(FE_OVERFLOW);
    const auto a = sph::radialCoord({scale, -scale, scale});
    REQUIRE(std::fetestexcept(FE_OVERFLOW) == 0);
    REQUIRE_THAT(a[0], Catch::Matchers::WithinAbs(3.0 * M_PI / 4.0, 1e-15));
    REQUIRE_THAT(a[1], Catch::Matchers::WithinAbs(std::atan2(std::sqrt(2.0), 1.0), 1e-15));
  }
}

TEST_CASE("radialCoord for point along x-axis", "[bop]") {
  std::array<double, 3> xAxis = {1.0, 0.0, 0.0};
  auto angles = sph::radialCoord(xAxis);

  // Polar angle should be pi/2 (perpendicular to z)
  REQUIRE_THAT(angles[1], Catch::Matchers::WithinAbs(M_PI / 2.0, 1e-10));
}

TEST_CASE("spheriHarmo returns correct vector length for l=3", "[bop]") {
  std::array<double, 2> angles = {0.5, 1.0}; // phi, theta
  auto result = sph::spheriHarmo(3, angles);

  // 2*3+1 = 7 components
  REQUIRE(result.size() == 7);
}

TEST_CASE("spheriHarmo returns correct vector length for l=6", "[bop]") {
  std::array<double, 2> angles = {0.5, 1.0};
  auto result = sph::spheriHarmo(6, angles);

  // 2*6+1 = 13 components
  REQUIRE(result.size() == 13);
}

TEST_CASE("spheriHarmo Y_l0 at theta=0 is real and matches known value",
          "[bop]") {
  // At theta=0 (along z-axis), Y_lm for m!=0 should vanish
  // Y_30(0,phi) = sqrt(7/(4*pi)) for theta=0
  std::array<double, 2> angles = {0.0, 0.0}; // phi=0, theta=0
  auto result = sph::spheriHarmo(3, angles);

  // m ranges from -3 to 3; index 3 corresponds to m=0
  // For m!=0, values should be zero at theta=0
  for (std::size_t k = 0; k < 7; k++) {
    if (k == 3)
      continue; // skip m=0
    REQUIRE_THAT(std::abs(result[k]), Catch::Matchers::WithinAbs(0.0, 1e-10));
  }

  // m=0 component should be nonzero
  double y30_expected = 0.5 * std::sqrt(7.0 / M_PI);
  REQUIRE_THAT(result[3].real(),
               Catch::Matchers::WithinAbs(y30_expected, 1e-10));
  REQUIRE_THAT(result[3].imag(), Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("lookupTableQ3Vec matches spheriHarmo for l=3", "[bop]") {
  std::array<double, 2> angles = {0.7, 1.2}; // arbitrary phi, theta
  auto boostResult = sph::spheriHarmo(3, angles);
  auto lookupResult = sph::lookupTableQ3Vec(angles);

  REQUIRE(boostResult.size() == lookupResult.size());

  for (size_t i = 0; i < boostResult.size(); i++) {
    REQUIRE_THAT(boostResult[i].real(),
                 Catch::Matchers::WithinAbs(lookupResult[i].real(), 1e-8));
    REQUIRE_THAT(boostResult[i].imag(),
                 Catch::Matchers::WithinAbs(lookupResult[i].imag(), 1e-8));
  }
}

TEST_CASE("lookupTableQ6Vec matches spheriHarmo for l=6", "[bop]") {
  std::array<double, 2> angles = {0.3, 0.8};
  auto boostResult = sph::spheriHarmo(6, angles);
  auto lookupResult = sph::lookupTableQ6Vec(angles);

  REQUIRE(boostResult.size() == lookupResult.size());

  for (size_t i = 0; i < boostResult.size(); i++) {
    REQUIRE_THAT(boostResult[i].real(),
                 Catch::Matchers::WithinAbs(lookupResult[i].real(), 1e-8));
    REQUIRE_THAT(boostResult[i].imag(),
                 Catch::Matchers::WithinAbs(lookupResult[i].imag(), 1e-8));
  }
}

TEST_CASE("getCorrel populates c_ij for a simple tetrahedral system", "[bop]") {
  // Build a 5-atom system: central atom + 4 tetrahedral neighbours
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  // Central atom at origin
  double coords[5][3] = {
      {10.0, 10.0, 10.0},                       // center
      {11.0, 11.0, 11.0},                        // vertex 1
      {11.0, 9.0, 9.0},                          // vertex 2
      {9.0, 11.0, 9.0},                          // vertex 3
      {9.0, 9.0, 11.0}                           // vertex 4
  };

  for (int i = 0; i < 5; i++) {
    molSys::Point<double> pt;
    pt.type = 1;
    pt.atomID = i;
    pt.molID = i;
    pt.x = coords[i][0];
    pt.y = coords[i][1];
    pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = 5;

  // Build neighbour list
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  // Get correlations
  chill::getCorrel(cloud, nList, false);

  // The central atom (index 0) should now have c_ij entries
  REQUIRE_FALSE(cloud.pts[0].c_ij.empty());

  // Each c_ij entry should have a real c_value in [-1, 1]
  for (const auto &cij : cloud.pts[0].c_ij) {
    REQUIRE(cij.c_value >= -1.0);
    REQUIRE(cij.c_value <= 1.0);
  }
}

// Helper: build a tetrahedral cloud for ice-like testing
static molSys::PointCloud<molSys::Point<double>, double>
makeTetraCloud() {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  double coords[5][3] = {
      {10.0, 10.0, 10.0},
      {11.0, 11.0, 11.0},
      {11.0, 9.0, 9.0},
      {9.0, 11.0, 9.0},
      {9.0, 9.0, 11.0}};

  for (int i = 0; i < 5; i++) {
    molSys::Point<double> pt;
    pt.type = 1;
    pt.atomID = i;
    pt.molID = i;
    pt.x = coords[i][0];
    pt.y = coords[i][1];
    pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = 5;
  return cloud;
}

TEST_CASE("getIceTypeNoPrint classifies atoms after correlation", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  // First get correlations, then classify
  chill::getCorrel(cloud, nList, false);
  chill::getIceTypeNoPrint(cloud, nList, false);

  // Every atom should have an ice type assigned (could be any type)
  for (int i = 0; i < cloud.nop; i++) {
    // Just check that it's a valid enum value (not undefined)
    auto t = cloud.pts[static_cast<std::size_t>(i)].iceType;
    bool validType =
        (t == molSys::atom_state_type::cubic ||
         t == molSys::atom_state_type::hexagonal ||
         t == molSys::atom_state_type::water ||
         t == molSys::atom_state_type::interfacial ||
         t == molSys::atom_state_type::clathrate ||
         t == molSys::atom_state_type::interClathrate ||
         t == molSys::atom_state_type::unclassified ||
         t == molSys::atom_state_type::reCubic ||
         t == molSys::atom_state_type::reHex);
    REQUIRE(validType);
  }
}

TEST_CASE("getq6 computes Q6 order parameter for each atom", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  auto q6 = chill::getq6(cloud, nList, false);

  REQUIRE(q6.size() == static_cast<size_t>(cloud.nop));
  for (const auto &val : q6) {
    REQUIRE_FALSE(std::isnan(val));
    REQUIRE_FALSE(std::isinf(val));
  }
}

TEST_CASE("getq6 preserves tetrahedral correlations across arithmetic modes", "[bop][ozaki]") {
  using namespace seams::product;
  struct Restore {
    Mode m = mode();
    Reduction r = reduction();
    ~Restore() {
      setMode(m);
      setReduction(r);
    }
  } restore;
  auto cloud = makeTetraCloud();
  auto rows = nneigh::neighListO(3.0, cloud, 1);
  setMode(Mode::Fp64);
  setReduction(Reduction::Left);
  const auto reference = chill::getq6(cloud, rows, false);
  for (const auto r : {Reduction::Pairwise, Reduction::Neumaier, Reduction::Repro}) {
    setReduction(r);
    setMode(r == Reduction::Repro ? Mode::Repro : Mode::Dot2);
    const auto actual = chill::getq6(cloud, rows, false);
    REQUIRE(actual.size() == reference.size());
    for (std::size_t i = 0; i < actual.size(); ++i) {
      REQUIRE_THAT(actual[i], Catch::Matchers::WithinAbs(reference[i], 1e-13));
    }
    REQUIRE(chill::getq6(cloud, {}, false) == std::vector<double>(actual.size(), 0.0));
  }
}

TEST_CASE("getq6 is the mean correlation with the four nearest neighbours", "[bop]") {
  // Atoms at random, with fewer than four neighbours and with many.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {17.0, 18.0, 19.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  std::mt19937 rng(77017);
  std::uniform_real_distribution<double> part(0.0, 1.0);
  constexpr int atoms = 211;
  for (int i = 0; i < atoms; ++i) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    p.x = 17.0 * part(rng);
    p.y = 18.0 * part(rng);
    p.z = 19.0 * part(rng);
    cloud.idIndexMap[p.atomID] = i;
    cloud.pts.push_back(p);
  }
  cloud.nop = atoms;
  const auto rows = nneigh::neighListO(3.6, cloud, 1);

  const gen::FracBox frame = gen::makeFracBox(cloud);
  std::vector<std::vector<int>> nearest;
  std::vector<std::array<double, 26>> q;
  std::size_t fewest = atoms, most = 0;
  for (int i = 0; i < atoms; ++i) {
    std::vector<std::pair<double, int>> shell;
    for (std::size_t k = 1; k < rows[static_cast<std::size_t>(i)].size(); ++k) {
      const int j = rows[static_cast<std::size_t>(i)][k] - 1;
      shell.emplace_back(gen::periodicDistSq(frame, cloud, i, j), j);
    }
    fewest = std::min(fewest, shell.size());
    most = std::max(most, shell.size());
    std::sort(shell.begin(), shell.end());
    shell.resize(std::min<std::size_t>(shell.size(), 4));
    std::array<double, 26> mean{};
    nearest.emplace_back();
    for (const auto &[distance, j] : shell) {
      double re[13], im[13];
      const auto d = gen::relDist(frame, cloud, i, j);
      REQUIRE(seams::ylm::ylmReal(6, d[0], d[1], d[2], re, im));
      for (std::size_t m = 0; m < 13; ++m) {
        mean[2 * m] += re[m] / static_cast<double>(shell.size());
        mean[2 * m + 1] += im[m] / static_cast<double>(shell.size());
      }
      nearest.back().push_back(j);
    }
    q.push_back(mean);
  }
  REQUIRE(fewest < 4);
  REQUIRE(most > 4);

  const auto found = chill::getq6(cloud, rows);
  REQUIRE(found.size() == q.size());
  for (std::size_t i = 0; i < q.size(); ++i) {
    const auto product = [](const auto &a, const auto &b) {
      return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
    };
    double sum = 0.0;
    for (const int j : nearest[i]) {
      const auto &other = q[static_cast<std::size_t>(j)];
      sum += product(q[i], other) / std::sqrt(product(q[i], q[i]) * product(other, other));
    }
    const double expected = nearest[i].empty() ? 0.0 : sum / static_cast<double>(nearest[i].size());
    INFO("atom " << i << " with " << nearest[i].size() << " neighbours");
    REQUIRE_THAT(found[i], Catch::Matchers::WithinAbs(expected, 1e-13));
  }

  // Narrow lanes give the same bits.
  seams::cpu::allowSimdKernels(false);
  const auto narrow = chill::getq6(cloud, rows);
  seams::cpu::allowSimdKernels(true);
  REQUIRE(narrow == found);
}

TEST_CASE("getq6 uses the four nearest neighbours, not the cutoff list",
          "[bop]") {
  auto cloud = makeTetraCloud();
  molSys::Point<double> extra;
  extra.type = 1;
  extra.atomID = 5;
  extra.molID = 5;
  extra.x = 10.0;
  extra.y = 10.0;
  extra.z = 12.8;
  cloud.pts.push_back(extra);
  cloud.idIndexMap[5] = cloud.nop;
  cloud.nop += 1;

  auto full = nneigh::neighListO(3.0, cloud, 1);
  REQUIRE(full[0].size() > 5);

  std::vector<std::vector<int>> fourOnly(full.size());
  for (int iatom = 0; iatom < cloud.nop; iatom++) {
    const auto &row = full[static_cast<std::size_t>(iatom)];
    auto &fourRow = fourOnly[static_cast<std::size_t>(iatom)];
    std::vector<std::pair<double, int>> cand;
    for (size_t j = 1; j < row.size(); j++) {
      const auto it = cloud.idIndexMap.find(row[j]);
      REQUIRE(it != cloud.idIndexMap.end());
      cand.emplace_back(gen::periodicDistSq(cloud, iatom, it->second),
                        row[j]);
    }
    const size_t keep = std::min<size_t>(4, cand.size());
    std::partial_sort(cand.begin(),
                      cand.begin() + static_cast<std::ptrdiff_t>(keep),
                      cand.end());
    fourRow.push_back(row[0]);
    for (size_t k = 0; k < keep; k++) {
      fourRow.push_back(cand[k].second);
    }
  }
  REQUIRE(fourOnly[0].size() < full[0].size());

  const auto qFull = chill::getq6(cloud, full, false);
  const auto qFour = chill::getq6(cloud, fourOnly, false);
  REQUIRE(qFull.size() == qFour.size());
  for (size_t i = 0; i < qFull.size(); i++) {
    REQUIRE_THAT(qFull[i], Catch::Matchers::WithinAbs(qFour[i], 1e-12));
  }
}

TEST_CASE("reclassifyWater uses Q6 to reclassify water atoms", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  chill::getCorrel(cloud, nList, false);
  chill::getIceTypeNoPrint(cloud, nList, false);
  auto q6 = chill::getq6(cloud, nList, false);
  chill::reclassifyWater(cloud, q6);

  // Should not crash and all types should still be valid
  for (int i = 0; i < cloud.nop; i++) {
    auto t = cloud.pts[static_cast<std::size_t>(i)].iceType;
    REQUIRE(static_cast<int>(t) >= 0);
  }
}

TEST_CASE("getIceType writes output and classifies atoms", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  std::string tmpPath = dseams_test::freshDir().string() + "/";

  chill::getCorrel(cloud, nList, false);
  chill::getIceType(cloud, nList, tmpPath, 1, false);

  // Check output file was written (getIceType writes to path + "bop/chill.txt")
  REQUIRE(std::filesystem::exists(tmpPath + "bop/chill.txt"));
}

TEST_CASE("2.13 CHILL+ signatures still link", "[bop][abi]") {
  using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
  using Rows = std::vector<std::vector<int>>;
  auto *correl = static_cast<void (*)(Cloud &, const Rows &, bool, int)>(
      &chill::getCorrelPlus);
  auto *printed = static_cast<void (*)(Cloud &, const Rows &, std::string, int,
                                       bool, std::string)>(&chill::getIceTypePlus);
  auto *silent = static_cast<void (*)(Cloud &, const Rows &, bool)>(
      &chill::getIceTypePlusNoPrint);

  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);
  correl(cloud, nList, false, 4);
  REQUIRE_FALSE(cloud.pts[0].c_ij.empty());
  silent(cloud, nList, false);
  REQUIRE(cloud.pts[0].iceType != molSys::atom_state_type::unclassified);

  const auto dir = dseams_test::freshDir();
  const auto path = (dir / "").string();
  printed(cloud, nList, path, 1, false, "chillPlus.txt");
  REQUIRE(std::filesystem::exists(dir / "bop" / "chillPlus.txt"));
}

TEST_CASE("getCorrelPlus uses CHILL+ algorithm", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  chill::getCorrelPlus(cloud, nList, false);

  // Central atom should have c_ij entries
  REQUIRE_FALSE(cloud.pts[0].c_ij.empty());
  for (const auto &cij : cloud.pts[0].c_ij) {
    REQUIRE(cij.c_value >= -1.0);
    REQUIRE(cij.c_value <= 1.0);
  }
}

TEST_CASE("bond classification replaces the active rule state", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  chill::getCorrel(cloud, nList, false);
  std::vector<std::size_t> chillSizes;
  chillSizes.reserve(cloud.pts.size());
  for (const auto &point : cloud.pts) {
    chillSizes.push_back(point.c_ij.size());
  }

  chill::getCorrelPlus(cloud, nList, false);
  for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
    REQUIRE(cloud.pts[i].c_ij.size() == chillSizes[i]);
  }
}

TEST_CASE("printIceType writes super chill classification", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  chill::getCorrel(cloud, nList, false);
  chill::getIceTypeNoPrint(cloud, nList, false);

  std::string tmpPath = dseams_test::freshDir().string() + "/";
  int ret = chill::printIceType(cloud, tmpPath, 1, false);
  REQUIRE(ret == 0);
}

TEST_CASE("numStaggered counts staggered bonds for an atom", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);
  chill::getCorrel(cloud, nList, false);

  int nStag = chill::numStaggered(cloud, nList, 0);
  REQUIRE(nStag >= 0);
  REQUIRE(nStag <= 4);
}

TEST_CASE("CHILL+ on the mixed TIP4P example keeps the four-neighbour shell",
          "[bop][fixture]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, cloud, 2);
  REQUIRE(cloud.nop == 250);
  auto nList = nneigh::neighListO(3.5, cloud, 2);
  chill::getCorrelPlus(cloud, nList, false);
  chill::getIceTypePlusNoPrint(cloud, nList, false);
  int interClath = 0;
  int water = 0;
  int other = 0;
  for (const auto &pt : cloud.pts) {
    if (pt.iceType == molSys::atom_state_type::interClathrate) {
      interClath++;
    } else if (pt.iceType == molSys::atom_state_type::water) {
      water++;
    } else {
      other++;
    }
  }
  REQUIRE(interClath == 9);
  REQUIRE(water == 241);
  REQUIRE(other == 0);
}

TEST_CASE("a fifth neighbour inside the cutoff is not cubic ice", "[bop]") {
  // Ideal ice Ic, then one extra atom 3.3 Å from molecule 0, opposite a
  // lattice neighbour. The four nearest stay at 2.75 Å. The cutoff shell
  // grows to five. The old bond count, taken after the list was cut to
  // four, labeled molecule 0 cubic. OVITO 3.17.2 labels that shell other.
  const double bond = 2.75;
  const double cell = bond * 4.0 / std::sqrt(3.0);
  const int nrep = 2;
  const double basis[2][3] = {{0, 0, 0}, {0.25, 0.25, 0.25}};
  const double fcc[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {nrep * cell, nrep * cell, nrep * cell};
  cloud.boxLow = {0.0, 0.0, 0.0};
  for (int i = 0; i < nrep; ++i) {
    for (int j = 0; j < nrep; ++j) {
      for (int k = 0; k < nrep; ++k) {
        for (const auto &shift : fcc) {
          for (const auto &site : basis) {
            molSys::Point<double> p;
            p.x = (i + shift[0] + site[0]) * cell;
            p.y = (j + shift[1] + site[1]) * cell;
            p.z = (k + shift[2] + site[2]) * cell;
            p.type = 1;
            p.atomID = cloud.nop + 1;
            p.molID = p.atomID;
            cloud.idIndexMap[p.atomID] = cloud.nop;
            cloud.pts.push_back(p);
            cloud.nop += 1;
          }
        }
      }
    }
  }
  const double nx = 0.25 * cell;
  const double ny = 0.25 * cell;
  const double nz = 0.25 * cell;
  const double norm = std::sqrt(nx * nx + ny * ny + nz * nz);
  const double length = cloud.box[0];
  auto wrap = [length](double v) {
    while (v < 0.0) {
      v += length;
    }
    while (v >= length) {
      v -= length;
    }
    return v;
  };
  molSys::Point<double> guest;
  guest.x = wrap(-3.3 * nx / norm);
  guest.y = wrap(-3.3 * ny / norm);
  guest.z = wrap(-3.3 * nz / norm);
  guest.type = 1;
  guest.atomID = cloud.nop + 1;
  guest.molID = guest.atomID;
  cloud.idIndexMap[guest.atomID] = cloud.nop;
  cloud.pts.push_back(guest);
  cloud.nop += 1;

  auto rows = nneigh::neighListO(3.5, cloud, 1);
  int shell = 0;
  for (std::size_t j = 1; j < rows[0].size(); ++j) {
    if (cloud.idIndexMap.find(rows[0][j]) != cloud.idIndexMap.end()) {
      shell += 1;
    }
  }
  REQUIRE(shell == 5);
  chill::getCorrelPlus(cloud, rows, false);
  REQUIRE(cloud.pts[0].c_ij.size() == 4);
  chill::getIceTypePlusNoPrint(cloud, rows, false);
  REQUIRE(cloud.pts[0].iceType == molSys::atom_state_type::water);
  REQUIRE(cloud.pts[0].iceType != molSys::atom_state_type::cubic);
}

TEST_CASE("masked 4-NN never scores Ag as ice", "[bop][neighbours]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  const double coords[6][3] = {{0, 0, 0},
                               {3, 0, 0},
                               {-3, 0, 0},
                               {0, 3, 0},
                               {0, -3, 0},
                               {1.0, 0, 0}};
  const int types[6] = {1, 1, 1, 1, 1, 3};
  for (int i = 0; i < 6; i++) {
    molSys::Point<double> pt;
    pt.type = types[i];
    pt.atomID = i + 1;
    pt.molID = i + 1;
    pt.x = coords[i][0];
    pt.y = coords[i][1];
    pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i + 1] = i;
  }
  cloud.nop = 6;
  const auto nList =
      nneigh::kNearestNeighbourList(cloud, 4, 6.0, std::vector<int>{1}, true);
  chill::getCorrelPlus(cloud, nList, false);
  chill::getIceTypePlusNoPrint(cloud, nList, false);
  const auto &ag = cloud.pts[5];
  REQUIRE(ag.type == 3);
  REQUIRE(nList[5].size() <= 1);
  REQUIRE(ag.iceType != molSys::atom_state_type::cubic);
  REQUIRE(ag.iceType != molSys::atom_state_type::hexagonal);
  REQUIRE(ag.iceType != molSys::atom_state_type::interfacial);
  REQUIRE(ag.iceType != molSys::atom_state_type::clathrate);
  REQUIRE(ag.iceType != molSys::atom_state_type::interClathrate);
  chill::clearIceTypesExcept(cloud, std::vector<int>{1});
  REQUIRE(cloud.pts[5].iceType == molSys::atom_state_type::unclassified);
}

TEST_CASE("mixed AgI+water dump scores ice on OW only", "[bop][neighbours]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj("traj/agi_water_tiny.lammpstrj", 1, cloud);
  REQUIRE(cloud.nop == 7);
  const auto nList =
      nneigh::kNearestNeighbourList(cloud, 4, 6.0, std::vector<int>{1}, true);
  chill::getCorrelPlus(cloud, nList, false);
  chill::getIceTypePlusNoPrint(cloud, nList, false);
  chill::clearIceTypesExcept(cloud, std::vector<int>{1});
  for (int i = 0; i < cloud.nop; i++) {
    const auto &pt = cloud.pts[static_cast<std::size_t>(i)];
    if (pt.type == 1) {
      continue;
    }
    REQUIRE(pt.iceType == molSys::atom_state_type::unclassified);
    REQUIRE(nList[static_cast<std::size_t>(i)].size() <= 1);
  }
}

TEST_CASE("getIceTypePlusNoPrint classifies without writing", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);
  chill::getCorrelPlus(cloud, nList, false);
  chill::getIceTypePlusNoPrint(cloud, nList, false);
  REQUIRE(cloud.pts[0].iceType != molSys::atom_state_type::unclassified);
}

TEST_CASE("getIceTypePlus classifies with CHILL+ and writes output", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);

  std::string tmpPath = dseams_test::freshDir().string() + "/";

  chill::getCorrelPlus(cloud, nList, false);
  chill::getIceTypePlus(cloud, nList, tmpPath, 1, false);

  // Check output file was written
  REQUIRE(std::filesystem::exists(tmpPath + "bop/chillPlus.txt"));
}

TEST_CASE("isInterfacial checks interfacial criteria", "[bop]") {
  auto cloud = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, cloud, 1);
  chill::getCorrel(cloud, nList, false);

  bool result = chill::isInterfacial(cloud, nList, 0, 2, 1);
  REQUIRE((result == true || result == false));
}

TEST_CASE("CHILL+ interfacial accepts a neighbour with three staggered bonds",
          "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  cloud.currentFrame = 1;
  for (int i = 0; i < 2; i++) {
    molSys::Point<double> pt;
    pt.type = 1;
    pt.atomID = i + 1;
    pt.x = static_cast<double>(i);
    pt.y = 0.0;
    pt.z = 0.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[pt.atomID] = i;
  }
  std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  molSys::Result stag;
  stag.classifier = molSys::bond_type::staggered;
  stag.c_value = -0.9;
  cloud.pts[1].c_ij = {stag, stag, stag};

  const bool moore =
      chill::isInterfacial(cloud, nList, 0, 3, 0, false);
  const bool nguyen =
      chill::isInterfacial(cloud, nList, 0, 3, 0, true);
  REQUIRE_FALSE(moore);
  REQUIRE(nguyen);
}

// ---------------------------------------------------------------------------
// Independent verification of the l=3 and l=6 spherical harmonics.
//
// The reference values below were produced with mpmath's spherharm at 30
// decimal digits, which shares the Condon-Shortley convention used here.  The
// "matches spheriHarmo" cases above cannot serve this purpose: spheriHarmo
// dispatches to the same lookup tables, so it compares the implementation with
// itself.
// ---------------------------------------------------------------------------

namespace {

/// Reference Y_{3m}(theta, phi) for m = -3 .. 3.
struct HarmonicReference {
  double theta;
  double phi;
  std::vector<std::complex<double>> values;
};

const std::vector<HarmonicReference> &referenceQ3() {
  static const std::vector<HarmonicReference> refs = {
      {0.7, 1.2,
       {{-1.00032815672438657e-01, +4.93628664410609153e-02},
        {-2.39211073242928146e-01, -2.19120761338635062e-01},
        {+1.45220233090458700e-01, -3.73528458109185446e-01},
        {-2.14300204504549903e-02, +0.00000000000000000e+00},
        {-1.45220233090458700e-01, -3.73528458109185446e-01},
        {-2.39211073242928146e-01, +2.19120761338635062e-01},
        {+1.00032815672438657e-01, +4.93628664410609153e-02}}},
      {2.31, 5.02,
       {{-1.34258415477968879e-01, -1.01633027317392696e-01},
        {+3.07071559111461612e-01, -2.17013718940049311e-01},
        {+9.17923958435597764e-02, +2.88932088592419922e-01},
        {+1.83690302770999236e-01, +0.00000000000000000e+00},
        {-9.17923958435597764e-02, +2.88932088592419922e-01},
        {+3.07071559111461612e-01, +2.17013718940049311e-01},
        {+1.34258415477968879e-01, -1.01633027317392696e-01}}}};
  return refs;
}

const std::vector<HarmonicReference> &referenceQ6() {
  static const std::vector<HarmonicReference> refs = {
      {0.3, 0.8,
       {{+2.81545670960087548e-05, +3.20536104714261793e-04},
        {-2.35530243398039772e-03, +2.72701928443226617e-03},
        {-2.45553748690631526e-02, +1.43584741629399393e-03},
        {-8.33664022251006664e-02, -7.63648157168533986e-02},
        {-1.00161212420759645e-02, -3.42877198302676434e-01},
        {+4.13897504353533674e-01, -4.26164829149319191e-01},
        {+2.57919389430428581e-01, +0.00000000000000000e+00},
        {-4.13897504353533674e-01, -4.26164829149319191e-01},
        {-1.00161212420759645e-02, +3.42877198302676434e-01},
        {+8.33664022251006664e-02, -7.63648157168533986e-02},
        {-2.45553748690631526e-02, -1.43584741629399393e-03},
        {+2.35530243398039772e-03, +2.72701928443226617e-03},
        {+2.81545670960087548e-05, -3.20536104714261793e-04}}},
      {1.77, 3.41,
       {{-1.69855955987211517e-02, -4.28188076653546246e-01},
        {+6.79590313290316522e-02, -2.91875937921525719e-01},
        {-8.94254456210246268e-02, +1.64800164515641279e-01},
        {-2.16145708595750607e-01, +2.24889888997438808e-01},
        {+9.29737859183197707e-02, -5.53294457857134367e-02},
        {+2.98637874216372556e-01, -8.21386292029009507e-02},
        {-8.62877939979529995e-02, +0.00000000000000000e+00},
        {-2.98637874216372556e-01, -8.21386292029009507e-02},
        {+9.29737859183197707e-02, +5.53294457857134367e-02},
        {+2.16145708595750607e-01, +2.24889888997438808e-01},
        {-8.94254456210246268e-02, -1.64800164515641279e-01},
        {-6.79590313290316522e-02, -2.91875937921525719e-01},
        {-1.69855955987211517e-02, +4.28188076653546246e-01}}}};
  return refs;
}

} // namespace

TEST_CASE("spherical harmonics satisfy the addition theorem", "[bop]") {
  // sum_m |Y_lm(theta, phi)|^2 = (2l+1) / (4 pi), for every direction
  const std::vector<std::pair<double, double>> directions = {
      {0.7, 1.2}, {0.3, 0.8}, {2.31, 5.02}, {1.77, 3.41}, {0.05, 0.0},
      {M_PI - 0.05, 6.1}};

  for (const auto &[theta, phi] : directions) {
    double sumQ3 = 0.0;
    for (const auto &y : sph::lookupTableQ3Vec({phi, theta})) {
      sumQ3 += std::norm(y);
    }
    REQUIRE_THAT(sumQ3, Catch::Matchers::WithinAbs(7.0 / (4.0 * M_PI), 1e-13));

    double sumQ6 = 0.0;
    for (const auto &y : sph::lookupTableQ6Vec({phi, theta})) {
      sumQ6 += std::norm(y);
    }
    REQUIRE_THAT(sumQ6, Catch::Matchers::WithinAbs(13.0 / (4.0 * M_PI), 1e-13));
  }
}

TEST_CASE("spherical harmonics obey the Condon-Shortley relation", "[bop]") {
  // Y_{l,m} = (-1)^m conj(Y_{l,-m})
  const std::vector<std::pair<double, double>> directions = {
      {0.7, 1.2}, {0.3, 0.8}, {2.31, 5.02}, {1.77, 3.41}};

  for (const auto &[theta, phi] : directions) {
    auto q3 = sph::lookupTableQ3Vec({phi, theta});
    for (std::size_t m = 1; m <= 3; m++) {
      const std::complex<double> expected =
          ((m % 2 == 0) ? 1.0 : -1.0) * std::conj(q3[3 - m]);
      REQUIRE_THAT(q3[3 + m].real(),
                   Catch::Matchers::WithinAbs(expected.real(), 1e-15));
      REQUIRE_THAT(q3[3 + m].imag(),
                   Catch::Matchers::WithinAbs(expected.imag(), 1e-15));
    }

    auto q6 = sph::lookupTableQ6Vec({phi, theta});
    for (std::size_t m = 1; m <= 6; m++) {
      const std::complex<double> expected =
          ((m % 2 == 0) ? 1.0 : -1.0) * std::conj(q6[6 - m]);
      REQUIRE_THAT(q6[6 + m].real(),
                   Catch::Matchers::WithinAbs(expected.real(), 1e-15));
      REQUIRE_THAT(q6[6 + m].imag(),
                   Catch::Matchers::WithinAbs(expected.imag(), 1e-15));
    }
  }
}

TEST_CASE("an index outside a lookup table is zero", "[bop]") {
  const std::array<double, 2> angles = {0.4, 1.1};
  for (const int m : {-1, 7}) {
    const auto y = sph::lookupTableQ3(m, angles);
    REQUIRE(y.real() == 0.0);
    REQUIRE(y.imag() == 0.0);
  }
  for (const int m : {-1, 9}) {
    const auto y = sph::lookupTableQ4(m, angles);
    REQUIRE(y.real() == 0.0);
    REQUIRE(y.imag() == 0.0);
  }
  for (const int m : {-1, 13}) {
    const auto y = sph::lookupTableQ6(m, angles);
    REQUIRE(y.real() == 0.0);
    REQUIRE(y.imag() == 0.0);
  }
  for (const int m : {-1, 17}) {
    const auto y = sph::lookupTableQ8(m, angles);
    REQUIRE(y.real() == 0.0);
    REQUIRE(y.imag() == 0.0);
  }
}

TEST_CASE("per-order lookup agrees with the vector form", "[bop]") {
  const std::vector<std::pair<double, double>> directions = {
      {0.7, 1.2}, {2.31, 5.02}};

  for (const auto &[theta, phi] : directions) {
    const std::array<double, 2> angles = {phi, theta};

    auto q3 = sph::lookupTableQ3Vec(angles);
    for (int m = 0; m < 7; m++) {
      const auto single = sph::lookupTableQ3(m, angles);
      REQUIRE_THAT(single.real(),
                   Catch::Matchers::WithinAbs(q3[static_cast<std::size_t>(m)].real(), 1e-15));
      REQUIRE_THAT(single.imag(),
                   Catch::Matchers::WithinAbs(q3[static_cast<std::size_t>(m)].imag(), 1e-15));
    }

    auto q6 = sph::lookupTableQ6Vec(angles);
    for (int m = 0; m < 13; m++) {
      const auto single = sph::lookupTableQ6(m, angles);
      REQUIRE_THAT(single.real(),
                   Catch::Matchers::WithinAbs(q6[static_cast<std::size_t>(m)].real(), 1e-15));
      REQUIRE_THAT(single.imag(),
                   Catch::Matchers::WithinAbs(q6[static_cast<std::size_t>(m)].imag(), 1e-15));
    }
  }
}

namespace {

const std::vector<HarmonicReference> &referenceQ4() {
  static const std::vector<HarmonicReference> refs = {
      {0.7, 1.2,
       {{+6.66927990676342581e-03, +7.59288890954429030e-02},
        {-2.29527952617402109e-01, +1.13264408218239299e-01},
        {-3.16836766612184129e-01, -2.90227005710680053e-01},
        {+9.24808639851284198e-02, -2.37874804314991500e-01},
        {-2.72112678899294469e-01, +0.00000000000000000e+00},
        {-9.24808639851284198e-02, -2.37874804314991500e-01},
        {-3.16836766612184129e-01, +2.90227005710680053e-01},
        {+2.29527952617402109e-01, +1.13264408218239299e-01},
        {+6.66927990676342581e-03, -7.59288890954429030e-02}}},
      {2.31, 5.02,
       {{+4.40602314860978964e-02, -1.24417097718791364e-01},
        {+2.71349536749032338e-01, +2.05410400404298560e-01},
        {-3.24812661828660476e-01, +2.29551717216077311e-01},
        {-1.26299260956492816e-02, -3.97548281864557596e-02},
        {-3.60323417242993271e-01, +0.00000000000000000e+00},
        {+1.26299260956492816e-02, -3.97548281864557596e-02},
        {-3.24812661828660476e-01, -2.29551717216077311e-01},
        {-2.71349536749032338e-01, +2.05410400404298560e-01},
        {+4.40602314860978964e-02, +1.24417097718791364e-01}}}};
  return refs;
}

/// Builds a perfect FCC cell of `reps` repeats, which has a known Steinhardt
/// signature and so pins the absolute scale of the parameters.
molSys::PointCloud<molSys::Point<double>, double> fccCloud(int reps,
                                                           double lattice) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const std::array<std::array<double, 3>, 4> basis = {
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}};

  int id = 1;
  for (int i = 0; i < reps; i++) {
    for (int j = 0; j < reps; j++) {
      for (int k = 0; k < reps; k++) {
        for (const auto &b : basis) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          p.x = (i + b[0]) * lattice;
          p.y = (j + b[1]) * lattice;
          p.z = (k + b[2]) * lattice;
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id - 1;
          id++;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  const double L = reps * lattice;
  cloud.box = {L, L, L};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

} // namespace

TEST_CASE("Q4 satisfies the addition theorem and Condon-Shortley", "[bop]") {
  const std::vector<std::pair<double, double>> directions = {
      {0.7, 1.2}, {0.3, 0.8}, {2.31, 5.02}, {1.77, 3.41}};

  for (const auto &[theta, phi] : directions) {
    auto q4 = sph::lookupTableQ4Vec({phi, theta});

    double sum = 0.0;
    for (const auto &y : q4) {
      sum += std::norm(y);
    }
    REQUIRE_THAT(sum, Catch::Matchers::WithinAbs(9.0 / (4.0 * M_PI), 1e-13));

    for (std::size_t m = 1; m <= 4; m++) {
      const std::complex<double> expected =
          ((m % 2 == 0) ? 1.0 : -1.0) * std::conj(q4[4 - m]);
      REQUIRE_THAT(q4[4 + m].real(),
                   Catch::Matchers::WithinAbs(expected.real(), 1e-15));
      REQUIRE_THAT(q4[4 + m].imag(),
                   Catch::Matchers::WithinAbs(expected.imag(), 1e-15));
    }

    for (int m = 0; m < 9; m++) {
      const auto single = sph::lookupTableQ4(m, {phi, theta});
      REQUIRE_THAT(single.real(),
                   Catch::Matchers::WithinAbs(q4[static_cast<std::size_t>(m)].real(), 1e-15));
      REQUIRE_THAT(single.imag(),
                   Catch::Matchers::WithinAbs(q4[static_cast<std::size_t>(m)].imag(), 1e-15));
    }
  }
}

TEST_CASE("device Ylm matches spheriHarmo for l=3,4,6", "[bop]") {
  const std::array<double, 2> angles = {0.7, 1.2};
  for (int l : {3, 4, 6, 8}) {
    auto host = sph::spheriHarmo(l, angles);
    double dev[34];
    seams::steinhardt::ylmAll(l, angles[1], angles[0], dev);
    const int nComp = 2 * l + 1;
    for (int m = 0; m < nComp; m++) {
      REQUIRE_THAT(dev[2 * m],
                   Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].real(), 1e-12));
      REQUIRE_THAT(dev[2 * m + 1],
                   Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].imag(), 1e-12));
    }
  }
}

TEST_CASE("Cartesian Ylm matches spheriHarmo for l=3 and l=6", "[bop]") {
  const std::vector<std::array<double, 3>> dirs = {
      {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0},
      {0.0, 0.0, -1.0}, {0.2, -0.4, 0.7}, {-0.9, 0.1, 0.3},
      {0.3, 0.4, 0.0}, {0.05, -0.02, 0.9}};
  for (int orderL : {3, 6}) {
    for (const auto &d : dirs) {
      const std::array<double, 2> angles = sph::radialCoord(d);
      const auto host = sph::spheriHarmo(orderL, angles);
      double re[13];
      double im[13];
      REQUIRE(seams::ylm::ylmReal(orderL, d[0], d[1], d[2], re, im));
      const int nComp = 2 * orderL + 1;
      for (int m = 0; m < nComp; m++) {
        REQUIRE_THAT(re[m], Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].real(), 1e-12));
        REQUIRE_THAT(im[m], Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].imag(), 1e-12));
      }
    }
  }
}

TEST_CASE("a centrosymmetric shell stores a cancelled l=3 correlation as zero",
          "[bop]") {
  // Six neighbours in exact opposite pairs. The odd l=3 sum is zero, so
  // the correlation quotient is 0/0. Without a finite stand-in the value
  // is NaN and this assertion fails.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const double coords[7][3] = {
      {5, 5, 5}, {6, 5, 5}, {4, 5, 5}, {5, 6, 5},
      {5, 4, 5}, {5, 5, 6}, {5, 5, 4}};
  for (int i = 0; i < 7; i++) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    p.x = coords[i][0];
    p.y = coords[i][1];
    p.z = coords[i][2];
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  cloud.nop = 7;
  std::vector<std::vector<int>> nList = {
      {1, 2, 3, 4, 5, 6, 7},
      {2, 1}, {3, 1}, {4, 1}, {5, 1}, {6, 1}, {7, 1}};
  chill::getCorrel(cloud, nList, false, 6);
  REQUIRE(cloud.pts[0].c_ij.size() == 6);
  for (const auto &cij : cloud.pts[0].c_ij) {
    REQUIRE(std::isfinite(cij.c_value));
    REQUIRE(cij.c_value == 0.0);
  }
}

TEST_CASE("steinhardtQl l=3 vanishes on an inversion-symmetric FCC lattice",
          "[bop]") {
  const double lattice = 4.0;
  auto cloud = fccCloud(4, lattice);
  const double cutoff = 0.85 * lattice;
  auto nList = nneigh::neighListO(cutoff, cloud, 1);
  auto q3 = chill::steinhardtQl(cloud, nList, 3);

  REQUIRE(q3.ql.size() == static_cast<size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; i++) {
    REQUIRE_THAT(q3.ql[static_cast<std::size_t>(i)],
                 Catch::Matchers::WithinAbs(0.0, 1e-5));
    REQUIRE_THAT(q3.qlBar[static_cast<std::size_t>(i)],
                 Catch::Matchers::WithinAbs(0.0, 1e-5));
  }
}

TEST_CASE("getCorrel coordination number generalizes beyond four", "[bop]") {
  // The FCC first shell holds twelve neighbours. The tetrahedral default
  // keeps the four nearest, a coordination of twelve keeps the shell, and a
  // non-positive coordination keeps each atom's whole neighbour-list row.
  const double lattice = 4.0;
  const double cutoff = 0.85 * lattice; // first shell at a/sqrt(2)

  auto cloudDefault = fccCloud(3, lattice);
  auto nList = nneigh::neighListO(cutoff, cloudDefault, 1);
  chill::getCorrel(cloudDefault, nList, false);
  for (int i = 0; i < cloudDefault.nop; i++) {
    REQUIRE(cloudDefault.pts[static_cast<std::size_t>(i)].c_ij.size() == 4);
  }

  auto cloudTwelve = fccCloud(3, lattice);
  chill::getCorrel(cloudTwelve, nList, false, 12);
  for (int i = 0; i < cloudTwelve.nop; i++) {
    const auto &pt = cloudTwelve.pts[static_cast<std::size_t>(i)];
    REQUIRE(pt.c_ij.size() == 12);
    for (const auto &cij : pt.c_ij) {
      REQUIRE(cij.c_value >= -1.0);
      REQUIRE(cij.c_value <= 1.0);
    }
  }

  auto cloudRow = fccCloud(3, lattice);
  chill::getCorrel(cloudRow, nList, false, 0);
  for (int i = 0; i < cloudRow.nop; i++) {
    // Row layout: the first entry is the atom's own ID
    const auto ui = static_cast<std::size_t>(i);
    REQUIRE(cloudRow.pts[ui].c_ij.size() == nList[ui].size() - 1);
  }

  auto cloudPlus = fccCloud(3, lattice);
  chill::getCorrelPlus(cloudPlus, nList, false, 12);
  for (int i = 0; i < cloudPlus.nop; i++) {
    REQUIRE(cloudPlus.pts[static_cast<std::size_t>(i)].c_ij.size() == 12);
  }
}

TEST_CASE("classifyBonds under registered rules reproduces CHILL/CHILL+",
          "[bop]") {
  // The named rule sets and the water entry points are the same engine
  auto reference = makeTetraCloud();
  auto nList = nneigh::neighListO(3.0, reference, 1);
  chill::getCorrelPlus(reference, nList, false);

  auto viaRule = makeTetraCloud();
  chill::classifyBonds(viaRule, nList, chill::bondClassifier("CHILL+"));
  REQUIRE(viaRule.pts[0].c_ij.size() == reference.pts[0].c_ij.size());
  for (size_t j = 0; j < reference.pts[0].c_ij.size(); j++) {
    REQUIRE_THAT(viaRule.pts[0].c_ij[j].c_value,
                 Catch::Matchers::WithinAbs(
                     reference.pts[0].c_ij[j].c_value, 1e-12));
    REQUIRE(viaRule.pts[0].c_ij[j].classifier ==
            reference.pts[0].c_ij[j].classifier);
  }

  // A registered custom rule set with an all-covering eclipsed band makes
  // every bond eclipsed or staggered; nothing lands out of range
  chill::registerBondClassifier("everything-eclipsed",
                                {-2.0, -1.0, 1.0, 4});
  auto names = chill::bondClassifierNames();
  REQUIRE(std::find(names.begin(), names.end(), "everything-eclipsed") !=
          names.end());
  REQUIRE(std::find(names.begin(), names.end(), "CHILL") != names.end());
  REQUIRE(std::find(names.begin(), names.end(), "CHILL+") != names.end());
  chill::registerBondClassifier("CHILL", {0.0, 0.0, 0.0, 8});
  REQUIRE(chill::bondClassifier("CHILL").coordinationNumber == 8);
  auto replaced = chill::bondClassifierNames();
  REQUIRE(std::count(replaced.begin(), replaced.end(), "CHILL") == 1);
  chill::registerBondClassifier("CHILL", chill::chillRule());
  REQUIRE(chill::bondClassifier("CHILL").coordinationNumber == 4);

  auto custom = makeTetraCloud();
  chill::classifyBonds(custom, nList,
                       chill::bondClassifier("everything-eclipsed"));
  for (const auto &cij : custom.pts[0].c_ij) {
    REQUIRE(cij.classifier == molSys::bond_type::eclipsed);
  }
}

TEST_CASE("Steinhardt parameters reproduce the FCC reference values", "[bop]") {
  // A perfect FCC lattice has q4 = 0.190941, q6 = 0.574524 for the twelve
  // nearest neighbours (Steinhardt, Nelson and Ronchetti 1983, Table I).
  // With every environment identical, the averaged parameters must coincide
  // with the local ones.
  const double lattice = 4.0;
  auto cloud = fccCloud(4, lattice);

  // First shell of FCC sits at a/sqrt(2); cut between that and the second
  // shell at a
  const double cutoff = 0.85 * lattice;
  auto nList = nneigh::neighListO(cutoff, cloud, 1);

  auto q4 = chill::steinhardtQl(cloud, nList, 4);
  auto q6 = chill::steinhardtQl(cloud, nList, 6);

  REQUIRE(q4.ql.size() == static_cast<size_t>(cloud.nop));

  for (int i = 0; i < cloud.nop; i++) {
    const auto ui = static_cast<std::size_t>(i);
    REQUIRE_THAT(q4.ql[ui], Catch::Matchers::WithinAbs(0.190941, 1e-5));
    REQUIRE_THAT(q6.ql[ui], Catch::Matchers::WithinAbs(0.574524, 1e-5));
    // Uniform environment: averaging changes nothing
    REQUIRE_THAT(q4.qlBar[ui], Catch::Matchers::WithinAbs(q4.ql[ui], 1e-9));
    REQUIRE_THAT(q6.qlBar[ui], Catch::Matchers::WithinAbs(q6.ql[ui], 1e-9));
  }
}

TEST_CASE("steinhardtQl averages only the bonds that resolve", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  for (int i = 0; i < 2; i++) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    p.x = static_cast<double>(i);
    p.y = 0.0;
    p.z = 0.0;
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  cloud.nop = 2;

  std::vector<std::vector<int>> clean = {{1, 2}, {2, 1}};
  std::vector<std::vector<int>> padded = {{1, 2, 99}, {2, 1}};
  const auto qClean = chill::steinhardtQl(cloud, clean, 6);
  const auto qPadded = chill::steinhardtQl(cloud, padded, 6);
  REQUIRE_THAT(qPadded.ql[0], Catch::Matchers::WithinAbs(qClean.ql[0], 1e-15));
  REQUIRE_THAT(qPadded.qlBar[0],
               Catch::Matchers::WithinAbs(qClean.qlBar[0], 1e-15));

  std::vector<std::vector<int>> doubled = {{1, 2, 2}, {2, 1, 1}};
  const auto qDoubled = chill::steinhardtQl(cloud, doubled, 6);
  REQUIRE_THAT(qDoubled.ql[0], Catch::Matchers::WithinAbs(qClean.ql[0], 1e-15));
}

TEST_CASE("steinhardtQl skips neighbour indices outside the cloud", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  molSys::Point<double> p;
  p.type = 1;
  p.atomID = 1;
  p.x = 0.0;
  p.y = 0.0;
  p.z = 0.0;
  cloud.pts.push_back(p);
  cloud.idIndexMap[1] = 0;
  cloud.idIndexMap[2] = 99;
  cloud.nop = 1;

  std::vector<std::vector<int>> nList = {{1, 2}};
  const auto q = chill::steinhardtQl(cloud, nList, 6);
  REQUIRE(q.ql.size() == 1);
  REQUIRE(q.ql[0] == 0.0);
  REQUIRE(q.qlBar[0] == 0.0);
}

TEST_CASE("steinhardtQl rejects unsupported degrees", "[bop]") {
  auto cloud = fccCloud(2, 4.0);
  auto nList = nneigh::neighListO(3.4, cloud, 1);
  auto q5 = chill::steinhardtQl(cloud, nList, 5);
  REQUIRE(q5.ql.size() == static_cast<size_t>(cloud.nop));
  for (double v : q5.ql) {
    REQUIRE(v == 0.0);
  }
}

TEST_CASE("steinhardtQl is independent of the OpenMP thread count", "[bop]") {
  // The chain is far above the size at which steinhardtQl starts threads. A
  // chain of nearest neighbours is enough to exercise every parallel loop
  // without building a physical lattice.
  constexpr int nAtoms = 50000;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.nop = nAtoms;
  cloud.currentFrame = 1;
  cloud.box = {static_cast<double>(nAtoms) * 2.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.pts.reserve(nAtoms);
  std::vector<std::vector<int>> nList(nAtoms);
  for (int i = 0; i < nAtoms; i++) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    p.x = static_cast<double>(i) * 1.5;
    p.y = 0.0;
    p.z = 0.0;
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
    auto &row = nList[static_cast<std::size_t>(i)];
    row.push_back(p.atomID);
    if (i + 1 < nAtoms) {
      row.push_back(i + 2);
    }
  }

  auto run = [&]() { return chill::steinhardtQl(cloud, nList, 6); };

#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  omp_set_num_threads(1);
#endif
  const auto serial = run();
#ifdef SEAMS_HAS_OPENMP
  omp_set_num_threads(4);
#endif
  const auto threaded = run();

  REQUIRE(serial.ql.size() == static_cast<size_t>(nAtoms));
  REQUIRE(threaded.ql.size() == serial.ql.size());
  for (std::size_t i = 0; i < serial.ql.size(); i++) {
    REQUIRE_THAT(threaded.ql[i],
                 Catch::Matchers::WithinAbs(serial.ql[i], 1e-15));
    REQUIRE_THAT(threaded.qlBar[i],
                 Catch::Matchers::WithinAbs(serial.qlBar[i], 1e-15));
  }
}

namespace {

// side^3 atoms on a jittered simple-cubic lattice at water density, from a
// portable xorshift, in an orthorhombic or tilted box. Atom k has ID
// idStride * k + idOffset.
molSys::PointCloud<molSys::Point<double>, double>
xorshiftLattice(int side, double tilt, int idStride, int idOffset) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const double L = std::cbrt(side * side * side / 0.0332);
  const double xy = tilt;
  const double xz = -0.5 * tilt;
  const double yz = 0.3 * tilt;
  if (tilt == 0.0) {
    cloud.box = {L, L, L};
    cloud.boxLow = {0.0, 0.0, 0.0};
  } else {
    const double xmin = std::min({0.0, xy, xz, xy + xz});
    const double xmax = std::max({0.0, xy, xz, xy + xz});
    cloud.box = {L + xmax - xmin, L + std::max(0.0, yz) - std::min(0.0, yz), L,
                 xy, xz, yz};
    cloud.boxLow = {xmin, std::min(0.0, yz), 0.0};
  }
  unsigned long long state = 0x9E3779B97F4A7C15ULL;
  int k = 0;
  for (int i = 0; i < side; i++) {
    for (int j = 0; j < side; j++) {
      for (int l = 0; l < side; l++, k++) {
        double f[3];
        for (double &fk : f) {
          state ^= state << 13;
          state ^= state >> 7;
          state ^= state << 17;
          fk = (static_cast<double>(state >> 11) / 9007199254740992.0 - 0.5) *
               0.3 / side;
        }
        const double fa = (i + 0.5) / side + f[0];
        const double fb = (j + 0.5) / side + f[1];
        const double fc = (l + 0.5) / side + f[2];
        molSys::Point<double> p;
        p.type = 1;
        p.atomID = idStride * k + idOffset;
        p.molID = p.atomID;
        p.x = fa * L + fb * xy + fc * xz;
        p.y = fb * L + fc * yz;
        p.z = fc * L;
        cloud.pts.push_back(p);
        cloud.idIndexMap[p.atomID] = k;
      }
    }
  }
  cloud.nop = k;
  cloud.currentFrame = 1;
  return cloud;
}

// Steinhardt of a neighbour list by ID with its own ID lookup and bond
// table, one bond at a time through gen::relDist, then the same per-atom
// kernels steinhardtQl runs
chill::SteinhardtQl perBondSteinhardt(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<std::vector<int>> &nList, int orderL) {
  std::vector<int> offsets{0};
  std::vector<int> cols;
  std::vector<double> dr;
  for (int i = 0; i < cloud.nop; i++) {
    const auto &row = nList[static_cast<std::size_t>(i)];
    for (std::size_t k = 1; k < row.size(); k++) {
      const auto it = cloud.idIndexMap.find(row[k]);
      if (it == cloud.idIndexMap.end() || it->second < 0 ||
          it->second >= cloud.nop) {
        continue;
      }
      cols.push_back(it->second);
      const auto d = gen::relDist(cloud, i, it->second);
      dr.insert(dr.end(), d.begin(), d.end());
    }
    offsets.push_back(static_cast<int>(cols.size()));
  }
  const int nComp = 2 * orderL + 1;
  std::vector<double> qlm(static_cast<std::size_t>(cloud.nop) *
                              static_cast<std::size_t>(nComp) * 2,
                          0.0);
  chill::SteinhardtQl out;
  out.ql.assign(static_cast<std::size_t>(cloud.nop), 0.0);
  out.qlBar.assign(static_cast<std::size_t>(cloud.nop), 0.0);
  for (int i = 0; i < cloud.nop; i++) {
    seams::steinhardt::qlmOneAtomDr(i, orderL, dr.data(), offsets.data(),
                                    cols.data(), qlm.data());
  }
  for (int i = 0; i < cloud.nop; i++) {
    seams::steinhardt::qlOneAtom(i, orderL, qlm.data(), offsets.data(),
                                 cols.data(), out.ql.data(), out.qlBar.data());
  }
  return out;
}

} // namespace

TEST_CASE("stored CHILL order sorts sparse rows by the periodic distance to each site", "[bop]") {
  for (double tilt : {0.0, 2.0}) {
    auto cloud = xorshiftLattice(4, tilt, 100003, 13);
    const auto frame = gen::makeFracBox(cloud);
    const auto n = cloud.pts.size();
    std::vector<std::vector<int>> rows(n);
    std::vector<std::vector<std::pair<double, int>>> expected(n);
    const int stale = 99999999;
    cloud.idIndexMap[stale] = cloud.nop;
    for (std::size_t i = 0; i < n; ++i) {
      rows[i] = {cloud.pts[i].atomID, stale, -1};
      // All row widths from zero to 63, in reverse index order.
      for (int j = static_cast<int>(i) - 1; j >= 0; --j) {
        rows[i].push_back(cloud.pts[static_cast<std::size_t>(j)].atomID);
        expected[i].emplace_back(gen::periodicDistSq(frame, cloud, static_cast<int>(i), j), j);
      }
      std::sort(expected[i].begin(), expected[i].end());
    }
    for (int keep : {0, 4, 7}) {
      CAPTURE(tilt, keep);
      auto rule = chill::chillPlusRule();
      rule.coordinationNumber = keep;
      chill::BondOrder order;
      chill::bondOrder(cloud, rows, rule, order, nullptr);
      for (std::size_t i = 0; i < n; ++i) {
        const auto m = keep > 0 ? std::min(i, static_cast<std::size_t>(keep)) : i;
        REQUIRE(order.nkeep[i] == static_cast<int>(m));
        for (std::size_t j = 0; j < m; ++j) {
          const int atom = keep > 0 ? order.chosen[i * static_cast<std::size_t>(keep) + j]
                                    : order.rows[i][j];
          REQUIRE(atom == expected[i][j].second);
        }
      }
    }
  }
}

TEST_CASE("refreshing a CHILL selection replaces short and empty rows in place", "[bop]") {
  auto cloud = xorshiftLattice(4, 0.0, 1, 1);
  const auto full = nneigh::neighListO(5.2, cloud, 1);
  auto changed = full;
  REQUIRE(full[0].size() > 4);
  REQUIRE(full[1].size() > 4);
  changed[0].resize(1);
  changed[1] = {full[1].front(), full[1].back()};
  std::vector<char> update(full.size(), 0);
  update[0] = update[1] = 1;
  for (int keep : {0, 4}) {
    CAPTURE(keep);
    auto rule = chill::chillPlusRule();
    rule.coordinationNumber = keep;
    chill::BondOrder actual, expected;
    chill::bondOrder(cloud, changed, rule, expected, nullptr);
    chill::bondOrder(cloud, full, rule, actual, nullptr);
    chill::bondOrder(cloud, changed, rule, actual, &update, false);
    CHECK(actual.nkeep == expected.nkeep);
    CHECK(actual.norm == expected.norm);
    CHECK(actual.q == expected.q);
    CHECK(actual.chosen == expected.chosen);
    CHECK(actual.rows == expected.rows);
  }
}

TEST_CASE("CHILL frame wrapping agrees with per-bond images at half-cell ties",
          "[bop][periodic]") {
  const auto rule = chill::chillPlusRule();
  for (const double shift : {0.0, 60.0, 1.2e11}) {
    for (const double half : {std::nextafter(6.0, 0.0), 6.0, std::nextafter(6.0, 7.0)}) {
      CAPTURE(shift, half);
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      cloud.box = std::vector<double>{12.0, 16.0, 20.0};
      cloud.boxLow = std::vector<double>{0.0, 0.0, 0.0};
      const double xyz[5][3] = {{0, 0, 0}, {half, 0, 0}, {1, 0.75, 2},
                                {-0.5, 16.75, 0.5}, {1, -2, -40.25}};
      std::vector<std::vector<int>> rows;
      std::vector<int> offsets{0}, cols;
      cloud.nop = 5;
      for (int i = 0; i < cloud.nop; ++i) {
        auto &p = cloud.pts.emplace_back();
        p.atomID = i + 1;
        p.type = 1;
        p.x = shift + xyz[i][0];
        p.y = xyz[i][1];
        p.z = xyz[i][2];
        cloud.idIndexMap[p.atomID] = i;
        auto &row = rows.emplace_back();
        row.push_back(p.atomID);
        for (int j = 0; j < cloud.nop; ++j) {
          if (j == i) continue;
          row.push_back(j + 1);
          cols.push_back(j);
        }
        offsets.push_back(static_cast<int>(cols.size()));
      }
      auto csr = cloud, fused = cloud;
      chill::BondOrder reference;
      chill::bondOrder(cloud, rows, rule, reference, nullptr);
      chill::correlFromOrder(cloud, reference, rule, false, nullptr);
      chill::classifyBondsCsr(csr, offsets, cols, rule);
      chill::chillPlusFromCsr(fused, offsets, cols);
      for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
        const auto &bonds = cloud.pts[i].c_ij;
        REQUIRE(bonds.size() == 4);
        for (const auto *candidate : {&csr, &fused}) {
          const auto &actual = candidate->pts[i].c_ij;
          REQUIRE(actual.size() == bonds.size());
          for (std::size_t k = 0; k < bonds.size(); ++k) {
            REQUIRE(actual[k].c_value == bonds[k].c_value);
          }
        }
      }
    }
  }
}

TEST_CASE("CHILL uses the selected arithmetic for rows, CSR and exchanged bond order",
          "[bop][ozaki]") {
  using namespace seams::product;
  struct Restore {
    Mode m = mode();
    Reduction r = reduction();
    ~Restore() {
      setMode(m);
      setReduction(r);
    }
  } restore;

  // A full shell crosses both the harmonic scratch size and the neighbour
  // spill boundary. Its last three terms exercise the scalar tail.
  auto cloud = xorshiftLattice(4, 0.0, 7919, 13);
  const auto n = cloud.pts.size();
  std::vector<std::vector<int>> rows(n);
  std::vector<int> offsets{0}, cols;
  for (std::size_t i = 0; i < n; ++i) {
    rows[i].push_back(cloud.pts[i].atomID);
    for (std::size_t j = 0; j < n; ++j) {
      if (i == j) continue;
      rows[i].push_back(cloud.pts[j].atomID);
      cols.push_back(static_cast<int>(j));
    }
    offsets.push_back(static_cast<int>(cols.size()));
  }
  for (const int keep : {4, 0}) {
    auto rule = chill::chillPlusRule();
    rule.coordinationNumber = keep;
    setMode(Mode::Fp64);
    setReduction(Reduction::Left);
    chill::BondOrder left;
    chill::bondOrder(cloud, rows, rule, left, nullptr);
    for (const auto r : {Reduction::Neumaier, Reduction::Pairwise, Reduction::Repro}) {
      const auto m = r == Reduction::Repro ? Mode::Repro : Mode::Dot2;
      CAPTURE(keep, reductionName(r), modeName(m));
      setReduction(r);
      setMode(m);
      chill::BondOrder order;
      chill::bondOrder(cloud, rows, rule, order, nullptr);
      REQUIRE(order.q != left.q);
      chill::correlFromOrder(cloud, order, rule, false, nullptr);
      auto byRow = cloud, byCsr = cloud, fused = cloud;
      chill::classifyBonds(byRow, rows, rule);
      chill::classifyBondsCsr(byCsr, offsets, cols, rule);
      if (keep == 4) chill::chillPlusFromCsr(fused, offsets, cols, true);
      for (std::size_t i = 0; i < n; ++i) {
        const auto *qi = order.q.data() + i * 7;
        double weighted[7];
        for (int k = 0; k < 7; ++k) weighted[k] = k == 0 ? qi[k] : 2.0 * qi[k];
        REQUIRE(order.norm[i] == realDotValue(weighted, qi, 7, m));
        const auto &bonds = cloud.pts[i].c_ij;
        REQUIRE(bonds.size() == (keep == 4 ? 4 : n - 1));
        REQUIRE(byRow.pts[i].c_ij.size() == bonds.size());
        REQUIRE(byCsr.pts[i].c_ij.size() == bonds.size());
        if (keep == 4) REQUIRE(fused.pts[i].c_ij.size() == bonds.size());
        for (std::size_t k = 0; k < bonds.size(); ++k) {
          const auto j = static_cast<std::size_t>(
              keep == 4 ? order.chosen[4 * i + k] : order.rows[i][k]);
          const double expected = realDotValue(weighted, order.q.data() + 7 * j, 7, m) /
                                  std::sqrt(order.norm[i] * order.norm[j]);
          REQUIRE(bonds[k].c_value == expected);
          REQUIRE(byRow.pts[i].c_ij[k].c_value == expected);
          REQUIRE(byCsr.pts[i].c_ij[k].c_value == expected);
          if (keep == 4) REQUIRE(fused.pts[i].c_ij[k].c_value == expected);
        }
      }
    }
  }
}

TEST_CASE("Compensated Steinhardt agrees across masks, cutoff rows and fused q4/q6",
          "[bop][ozaki]") {
  using namespace seams::product;
  struct Restore {
    Mode m = mode();
    Reduction r = reduction();
    ~Restore() {
      setMode(m);
      setReduction(r);
    }
  } restore;

  auto cloud = xorshiftLattice(6, 0.0, 1, 1);
  constexpr double cutoff = 5.2;
  const auto rows = nneigh::neighListO(cutoff, cloud, 1);
  const auto n = cloud.pts.size();
  std::vector<char> mask(n, 0);
  for (std::size_t i = 0; i < n; i += 2) mask[i] = 1;
  for (auto sum : {Reduction::Neumaier, Reduction::Repro}) {
    setMode(sum == Reduction::Repro ? Mode::Repro : Mode::Dot2);
    setReduction(sum);
    std::vector<double> local4, local6, q4, q6, bar4, bar6;
    REQUIRE(chill::localCutoffQ4Q6(cloud, cutoff, 1, local4, local6));
    REQUIRE(chill::q4q6ChillPlus(cloud, cutoff, 1, q4, q6, bar4, bar6));
    for (int l : {3, 4, 6, 8, 12}) {
      CAPTURE(l, reductionName(sum), modeName(mode()));
      const auto expected = chill::steinhardtQl(cloud, rows, l);
      const auto csr = chill::steinhardtQlCutoff(cloud, cutoff, l, 1, true);
      std::vector<double> qlm, ql(n, -1.0), bar(n, -1.0);
      chill::writeSteinhardtQlm(cloud, rows, l, qlm, nullptr);
      chill::readSteinhardtQl(cloud, rows, l, qlm, ql, bar, &mask);
      REQUIRE(qlm.size() == n * static_cast<std::size_t>(2 * (2 * l + 1)));
      for (std::size_t i = 0; i < n; ++i) {
        REQUIRE(ql[i] == (mask[i] ? expected.ql[i] : -1.0));
        REQUIRE(bar[i] == (mask[i] ? expected.qlBar[i] : -1.0));
        REQUIRE_THAT(csr.ql[i], Catch::Matchers::WithinAbs(expected.ql[i], 1e-12));
        REQUIRE_THAT(csr.qlBar[i], Catch::Matchers::WithinAbs(expected.qlBar[i], 1e-12));
        if (l == 4 || l == 6) {
          const auto &local = l == 4 ? local4 : local6;
          const auto &fused = l == 4 ? q4 : q6;
          const auto &averaged = l == 4 ? bar4 : bar6;
          REQUIRE(local[i] == csr.ql[i]);
          REQUIRE_THAT(fused[i], Catch::Matchers::WithinAbs(expected.ql[i], 1e-12));
          REQUIRE_THAT(averaged[i], Catch::Matchers::WithinAbs(expected.qlBar[i], 1e-12));
        }
      }
    }
  }
}

TEST_CASE("steinhardtQl matches a per-bond reference on threaded frames with "
          "sparse atom IDs",
          "[bop]") {
#ifdef SEAMS_HAS_OPENMP
  const int maxThreads = omp_get_max_threads();
#endif
  constexpr int pastTheEnd = 9000000;
  for (const double tilt : {0.0, 4.0}) {
    // The same 4096 positions under dense IDs and under sparse ones, which
    // steinhardtQl resolves through idIndexMap
    auto dense = xorshiftLattice(16, tilt, 1, 1);
    auto sparse = xorshiftLattice(16, tilt, 7919, 13);
    REQUIRE(dense.nop == 4096);
    const auto byIndex = nneigh::getNewNeighbourListByIndex(dense, 3.5);
    const auto byID = [&](const auto &cloud) {
      std::vector<std::vector<int>> rows(byIndex.size());
      for (std::size_t i = 0; i < byIndex.size(); i++) {
        for (const int j : byIndex[i]) {
          rows[i].push_back(cloud.pts[static_cast<std::size_t>(j)].atomID);
        }
      }
      return rows;
    };
    auto denseRows = byID(dense);
    auto sparseRows = byID(sparse);
    // IDs with no atom, inside and outside the dense table, and one the map
    // sends past the end of the cloud
    for (auto *rows : {&denseRows, &sparseRows}) {
      (*rows)[0].push_back(-5);
      (*rows)[1].push_back(pastTheEnd);
      (*rows)[2].push_back(0);
    }
    dense.idIndexMap[pastTheEnd] = dense.nop + 3;
    sparse.idIndexMap[pastTheEnd] = sparse.nop + 3;

    for (const int orderL : {4, 6, 12}) {
      INFO("tilt " << tilt << " l " << orderL);
      std::vector<chill::SteinhardtQl> runs;
      for (const int threads : {1, 4, 8}) {
#ifdef SEAMS_HAS_OPENMP
        omp_set_dynamic(0);
        omp_set_num_threads(threads);
#endif
        runs.push_back(chill::steinhardtQl(dense, denseRows, orderL));
        runs.push_back(chill::steinhardtQl(sparse, sparseRows, orderL));
      }
      for (const auto &run : runs) {
        REQUIRE(run.ql == runs[0].ql);
        REQUIRE(run.qlBar == runs[0].qlBar);
      }
      if (orderL != 12) {
        const auto ref = perBondSteinhardt(dense, denseRows, orderL);
        for (int i = 0; i < dense.nop; i++) {
          const auto ui = static_cast<std::size_t>(i);
          REQUIRE_THAT(runs[0].ql[ui],
                       Catch::Matchers::WithinAbs(ref.ql[ui], 1e-12));
          REQUIRE_THAT(runs[0].qlBar[ui],
                       Catch::Matchers::WithinAbs(ref.qlBar[ui], 1e-12));
        }
      }
    }
  }
#ifdef SEAMS_HAS_OPENMP
  omp_set_num_threads(maxThreads);
#endif
}

namespace {

const std::vector<HarmonicReference> &referenceQ8() {
  // mpmath spherharm at 30 digits, theta/phi as in the l=3,4,6 references
  static const std::vector<HarmonicReference> refs = {
      {0.7, 1.2,
       {{-1.50566575719588720e-02, +2.66559461970755553e-03},
        {-3.77083914952981436e-02, -6.20571043526132460e-02},
        {+1.27263877225608890e-01, -1.66031119141199057e-01},
        {+3.82638236458474390e-01, +1.11350095869957796e-01},
        {+4.09586774205907000e-02, +4.66309244602285233e-01},
        {-1.82029622803040386e-01, +8.98255627250017646e-02},
        {+1.97868206964352672e-01, +1.81250105051402932e-01},
        {-1.26611692820706584e-01, +3.25664471068939643e-01},
        {+1.66803869622521250e-01, +0.00000000000000000e+00},
        {+1.26611692820706584e-01, +3.25664471068939643e-01},
        {+1.97868206964352672e-01, -1.81250105051402932e-01},
        {+1.82029622803040386e-01, +8.98255627250017646e-02},
        {+4.09586774205907000e-02, -4.66309244602285233e-01},
        {-3.82638236458474390e-01, +1.11350095869957796e-01},
        {+1.27263877225608890e-01, +1.66031119141199057e-01},
        {+3.77083914952981436e-02, -6.20571043526132460e-02},
        {-1.50566575719588720e-02, -2.66559461970755553e-03}}},
      {2.31, 5.02,
       {{-3.56321951023816641e-02, -2.88559218572720516e-02},
        {+1.39626124302155624e-01, -9.19745088952253348e-02},
        {+9.66561669354474851e-02, +3.42742586142052830e-01},
        {-4.59565562033470043e-01, -1.50521201263779918e-02},
        {+8.72113398829371667e-02, -2.46267017453726950e-01},
        {-1.45178642334412467e-01, -1.09899590798437044e-01},
        {+3.03538655695245463e-01, -2.14516944210316723e-01},
        {-4.48339778327363353e-03, -1.41122526937808735e-02},
        {+3.69672685761530673e-01, +0.00000000000000000e+00},
        {+4.48339778327363353e-03, -1.41122526937808735e-02},
        {+3.03538655695245463e-01, +2.14516944210316723e-01},
        {+1.45178642334412467e-01, -1.09899590798437044e-01},
        {+8.72113398829371667e-02, +2.46267017453726950e-01},
        {+4.59565562033470043e-01, -1.50521201263779918e-02},
        {+9.66561669354474851e-02, -3.42742586142052830e-01},
        {-1.39626124302155624e-01, -9.19745088952253348e-02},
        {-3.56321951023816641e-02, +2.88559218572720516e-02}}}};
  return refs;
}

} // namespace

TEST_CASE("lookup tables match independent reference values", "[bop]") {
  struct Row {
    int order;
    const std::vector<HarmonicReference> &(*refs)();
    std::vector<std::complex<double>> (*lookup)(std::array<double, 2>);
  };
  const Row rows[] = {
      {3, referenceQ3, sph::lookupTableQ3Vec},
      {4, referenceQ4, sph::lookupTableQ4Vec},
      {6, referenceQ6, sph::lookupTableQ6Vec},
      {8, referenceQ8, sph::lookupTableQ8Vec},
  };
  for (const Row &row : rows) {
    for (const auto &ref : row.refs()) {
      INFO("l " << row.order << " theta " << ref.theta << " phi " << ref.phi);
      auto result = row.lookup({ref.phi, ref.theta});
      REQUIRE(result.size() == ref.values.size());
      for (size_t m = 0; m < result.size(); m++) {
        REQUIRE_THAT(result[m].real(),
                     Catch::Matchers::WithinAbs(ref.values[m].real(), 1e-13));
        REQUIRE_THAT(result[m].imag(),
                     Catch::Matchers::WithinAbs(ref.values[m].imag(), 1e-13));
      }
    }
  }
}

TEST_CASE("Q8 satisfies the addition theorem and Condon-Shortley", "[bop]") {
  const std::vector<std::pair<double, double>> directions = {
      {0.7, 1.2}, {0.3, 0.8}, {2.31, 5.02}, {1.77, 3.41}};
  for (const auto &[theta, phi] : directions) {
    auto q8 = sph::lookupTableQ8Vec({phi, theta});
    double sum = 0.0;
    for (const auto &y : q8) {
      sum += std::norm(y);
    }
    REQUIRE_THAT(sum, Catch::Matchers::WithinAbs(17.0 / (4.0 * M_PI), 1e-13));
    for (std::size_t m = 1; m <= 8; m++) {
      const std::complex<double> expected =
          ((m % 2 == 0) ? 1.0 : -1.0) * std::conj(q8[8 - m]);
      REQUIRE_THAT(q8[8 + m].real(),
                   Catch::Matchers::WithinAbs(expected.real(), 1e-15));
      REQUIRE_THAT(q8[8 + m].imag(),
                   Catch::Matchers::WithinAbs(expected.imag(), 1e-15));
    }
    // A compiler may fuse other products in the single order than in the row.
    for (int m = 0; m < 17; m++) {
      const auto single = sph::lookupTableQ8(m, {phi, theta});
      REQUIRE_THAT(single.real(),
                   Catch::Matchers::WithinAbs(q8[static_cast<std::size_t>(m)].real(), 1e-13));
      REQUIRE_THAT(single.imag(),
                   Catch::Matchers::WithinAbs(q8[static_cast<std::size_t>(m)].imag(), 1e-13));
    }
  }
}

TEST_CASE("steinhardtQl l=12 is finite on FCC and differs from q3", "[bop]") {
  const double lattice = 4.0;
  auto cloud = fccCloud(4, lattice);
  const double cutoff = 0.85 * lattice;
  auto nList = nneigh::neighListO(cutoff, cloud, 1);
  auto q3 = chill::steinhardtQl(cloud, nList, 3);
  auto q12 = chill::steinhardtQl(cloud, nList, 12);
  REQUIRE(q12.ql.size() == static_cast<size_t>(cloud.nop));
  int nFinite = 0;
  for (int i = 0; i < cloud.nop; i++) {
    REQUIRE(std::isfinite(q12.ql[static_cast<std::size_t>(i)]));
    REQUIRE(std::isfinite(q12.qlBar[static_cast<std::size_t>(i)]));
    if (q12.ql[static_cast<std::size_t>(i)] != 0.0) {
      ++nFinite;
    }
    REQUIRE_THAT(q3.ql[static_cast<std::size_t>(i)],
                 Catch::Matchers::WithinAbs(0.0, 1e-9));
    // Steinhardt, Nelson and Ronchetti 1983 Table I, FCC Q12.
    REQUIRE_THAT(q12.ql[static_cast<std::size_t>(i)],
                 Catch::Matchers::WithinAbs(0.60008, 2e-3));
    REQUIRE_THAT(q12.qlBar[static_cast<std::size_t>(i)],
                 Catch::Matchers::WithinAbs(q12.ql[static_cast<std::size_t>(i)],
                                           1e-9));
  }
  REQUIRE(nFinite > 0);
  REQUIRE(std::fabs(q12.ql[0] - q3.ql[0]) > 1e-6);
}

// Hard-sphere liquid at the hydrate number density. Simple cubic has
// high even-l Steinhardt weight and inverts the Zeron q12 contrast.
molSys::PointCloud<molSys::Point<double>, double>
disorderedLiquid(const std::vector<double> &box, int n, unsigned seed,
                 double mind = 2.3) {
  molSys::PointCloud<molSys::Point<double>, double> out;
  out.box = box;
  out.boxLow = {0.0, 0.0, 0.0};
  out.currentFrame = 1;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> ux(0.0, box[0]);
  std::uniform_real_distribution<double> uy(0.0, box[1]);
  std::uniform_real_distribution<double> uz(0.0, box[2]);
  auto wrap = [](double x, double L) {
    x -= L * std::floor(x / L);
    if (x < 0.0) {
      x += L;
    }
    if (x >= L) {
      x = 0.0;
    }
    return x;
  };
  auto tooClose = [&](double x, double y, double z) {
    for (const auto &p : out.pts) {
      double dx = x - p.x;
      double dy = y - p.y;
      double dz = z - p.z;
      dx -= box[0] * std::round(dx / box[0]);
      dy -= box[1] * std::round(dy / box[1]);
      dz -= box[2] * std::round(dz / box[2]);
      if (dx * dx + dy * dy + dz * dz < mind * mind) {
        return true;
      }
    }
    return false;
  };
  int atomID = 1;
  for (int attempt = 0; attempt < n * 400 && out.nop < n; attempt++) {
    const double x = wrap(ux(rng), box[0]);
    const double y = wrap(uy(rng), box[1]);
    const double z = wrap(uz(rng), box[2]);
    if (tooClose(x, y, z)) {
      continue;
    }
    molSys::Point<double> p;
    p.type = 1;
    p.x = x;
    p.y = y;
    p.z = z;
    p.atomID = atomID;
    p.molID = atomID;
    out.pts.push_back(p);
    out.idIndexMap[atomID] = out.nop;
    ++atomID;
    ++out.nop;
  }
  REQUIRE(out.nop == n);
  return out;
}

TEST_CASE("Zeron q3/q12 pair separates sI hydrate from liquid on a mixed frame",
          "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> sI;
  sI = sinp::readLammpsTrjO("traj/genice_sI.lammpstrj", 1, sI, 1);
  REQUIRE(sI.nop == 46);
  REQUIRE(sI.box.size() >= 3);
  const double lx = sI.box[0];
  const double ly = sI.box[1];
  const double lz = sI.box[2];
  molSys::PointCloud<molSys::Point<double>, double> mixed;
  const double gap = 10.0;
  mixed.box = {2.0 * lx + gap, ly, lz};
  mixed.boxLow = {0.0, 0.0, 0.0};
  mixed.currentFrame = 1;
  int atomID = 1;
  for (int i = 0; i < sI.nop; i++) {
    molSys::Point<double> p = sI.pts[static_cast<std::size_t>(i)];
    p.type = 1;
    p.atomID = atomID++;
    p.molID = p.atomID;
    mixed.pts.push_back(p);
    mixed.idIndexMap[p.atomID] = static_cast<int>(mixed.pts.size()) - 1;
  }
  mixed.nop = static_cast<int>(mixed.pts.size());
  const int nHyd = mixed.nop;
  const double x0 = lx + gap;
  auto liquid = disorderedLiquid({lx, ly, lz}, nHyd, 11);
  for (int i = 0; i < nHyd; i++) {
    molSys::Point<double> p = liquid.pts[static_cast<std::size_t>(i)];
    p.type = 1;
    p.atomID = atomID++;
    p.molID = p.atomID;
    p.x += x0;
    mixed.pts.push_back(p);
    mixed.idIndexMap[p.atomID] = static_cast<int>(mixed.pts.size()) - 1;
  }
  mixed.nop = static_cast<int>(mixed.pts.size());
  REQUIRE(mixed.nop == 2 * nHyd);
  // Cutoff shell matches the separate-frame Zeron case. k=4 on a
  // jittered crystal inverts bar-q12 relative to the hydrate.
  auto nList = nneigh::neighListO(5.5, mixed, 1);
  const auto q3 = chill::steinhardtQl(mixed, nList, 3);
  const auto q12 = chill::steinhardtQl(mixed, nList, 12);
  auto meanRange = [](const std::vector<double> &v, int lo, int hi) {
    double acc = 0.0;
    int n = 0;
    for (int i = lo; i < hi; i++) {
      if (std::isfinite(v[static_cast<std::size_t>(i)])) {
        acc += v[static_cast<std::size_t>(i)];
        ++n;
      }
    }
    return n > 0 ? acc / static_cast<double>(n)
                 : std::numeric_limits<double>::quiet_NaN();
  };
  const double hydQ12 = meanRange(q12.ql, 0, nHyd);
  const double liqQ12 = meanRange(q12.ql, nHyd, mixed.nop);
  const double hydQ3 = meanRange(q3.ql, 0, nHyd);
  const double liqQ3 = meanRange(q3.ql, nHyd, mixed.nop);
  const double hydQ12Bar = meanRange(q12.qlBar, 0, nHyd);
  const double liqQ12Bar = meanRange(q12.qlBar, nHyd, mixed.nop);
  INFO("hyd q3=" << hydQ3 << " q12=" << hydQ12 << " q12bar=" << hydQ12Bar
                 << " liq q3=" << liqQ3 << " q12=" << liqQ12
                 << " q12bar=" << liqQ12Bar);
  REQUIRE(std::isfinite(hydQ12));
  REQUIRE(std::isfinite(liqQ12));
  REQUIRE(std::isfinite(hydQ3));
  REQUIRE(std::isfinite(liqQ3));
  REQUIRE(std::isfinite(hydQ12Bar));
  REQUIRE(std::isfinite(liqQ12Bar));
  REQUIRE(hydQ12Bar != 0.0);
  REQUIRE(hydQ3 > liqQ3);
  REQUIRE(hydQ12Bar > liqQ12Bar + 0.05);
  const double dq3 = hydQ3 - liqQ3;
  const double dq12 = hydQ12 - liqQ12;
  REQUIRE(dq3 * dq3 + dq12 * dq12 > 0.02);
}

TEST_CASE("Zeron q3/q12 pair separates sI hydrate from liquid", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> sI;
  sI = sinp::readLammpsTrjO("traj/genice_sI.lammpstrj", 1, sI, 1);
  REQUIRE(sI.nop == 46);
  auto nHyd = nneigh::neighListO(5.5, sI, 1);
  const auto q3h = chill::steinhardtQl(sI, nHyd, 3);
  const auto q12h = chill::steinhardtQl(sI, nHyd, 12);
  const double q3barH = topoparam::meanFinite(q3h.qlBar);
  const double q12barH = topoparam::meanFinite(q12h.qlBar);
  REQUIRE(std::isfinite(q3barH));
  REQUIRE(std::isfinite(q12barH));
  REQUIRE(q12barH != 0.0);

  auto liquid = disorderedLiquid(sI.box, sI.nop, 13);
  auto nLiq = nneigh::neighListO(5.5, liquid, 1);
  const auto q3l = chill::steinhardtQl(liquid, nLiq, 3);
  const auto q12l = chill::steinhardtQl(liquid, nLiq, 12);
  const double q3barL = topoparam::meanFinite(q3l.qlBar);
  const double q12barL = topoparam::meanFinite(q12l.qlBar);
  REQUIRE(std::isfinite(q3barL));
  REQUIRE(std::isfinite(q12barL));
  UNSCOPED_INFO("q3bar hydrate=" << q3barH << " liquid=" << q3barL
                                 << " q12bar hydrate=" << q12barH
                                 << " liquid=" << q12barL);
  // l=3 is always on the host Ylm path. A 46-molecule cell is smaller
  // than the Zeron thermal samples; 0.03 still separates the means.
  REQUIRE(std::fabs(q3barH - q3barL) > 0.03);
  REQUIRE(q12barH > q12barL + 0.05);
  REQUIRE(std::fabs(q3barH - q3barL) + std::fabs(q12barH - q12barL) > 0.08);
}

TEST_CASE("steinhardtQl accepts l=8 and averages correctly on FCC", "[bop]") {
  // FCC reference value q8 = 0.40391 for twelve nearest neighbours
  // (Steinhardt, Nelson and Ronchetti 1983); uniform environment makes the
  // neighbour average coincide with the local value
  const double lattice = 4.0;
  auto cloud = fccCloud(4, lattice);
  const double cutoff = 0.85 * lattice;
  auto nList = nneigh::neighListO(cutoff, cloud, 1);
  auto q8 = chill::steinhardtQl(cloud, nList, 8);
  REQUIRE(q8.ql.size() == static_cast<size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; i++) {
    const auto ui = static_cast<std::size_t>(i);
    REQUIRE_THAT(q8.ql[ui], Catch::Matchers::WithinAbs(0.40391, 1e-4));
    REQUIRE_THAT(q8.qlBar[ui], Catch::Matchers::WithinAbs(q8.ql[ui], 1e-9));
  }
}

TEST_CASE("qlmOneAtomDr uses packed relDist not minImage", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> a;
  a.x = 0.5;
  a.y = 0.5;
  a.z = 1.0;
  a.atomID = 1;
  a.type = 1;
  molSys::Point<double> b;
  b.x = 1.0;
  b.y = 8.0;
  b.z = 1.0;
  b.atomID = 2;
  b.type = 1;
  cloud.pts.push_back(a);
  cloud.pts.push_back(b);
  cloud.idIndexMap[1] = 0;
  cloud.idIndexMap[2] = 1;
  const auto dr01 = gen::relDist(cloud, 0, 1);
  REQUIRE_THAT(dr01[0], Catch::Matchers::WithinAbs(4.5, 1e-10));
  REQUIRE_THAT(dr01[1], Catch::Matchers::WithinAbs(1.160254037844386, 1e-10));
  REQUIRE_THAT(dr01[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  const double packed[6] = {dr01[0], dr01[1], dr01[2],
                            -dr01[0], -dr01[1], -dr01[2]};
  const double xyz[6] = {0.5, 0.5, 1.0, 1.0, 8.0, 1.0};
  const int offsets[3] = {0, 1, 2};
  const int cols[2] = {1, 0};
  std::vector<double> qlmDr(2 * 2 * 13, 0.0);
  std::vector<double> qlmSpan(2 * 2 * 13, 0.0);
  seams::steinhardt::qlmOneAtomDr(0, 6, packed, offsets, cols, qlmDr.data());
  seams::steinhardt::qlmOneAtom(0, 6, xyz, offsets, cols, cloud.box[0],
                                cloud.box[1], cloud.box[2], qlmSpan.data());
  bool qlmDiffers = false;
  for (size_t i = 0; i < qlmDr.size(); i++) {
    if (std::abs(qlmDr[i] - qlmSpan[i]) > 1e-8) {
      qlmDiffers = true;
      break;
    }
  }
  REQUIRE(qlmDiffers);
}

TEST_CASE("steinhardtQl flatten uses dump H not span minImage", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 3;
  molSys::Point<double> a;
  a.x = 0.5;
  a.y = 0.5;
  a.z = 1.0;
  a.atomID = 1;
  a.type = 1;
  molSys::Point<double> b;
  b.x = 1.0;
  b.y = 8.0;
  b.z = 1.0;
  b.atomID = 2;
  b.type = 1;
  molSys::Point<double> c;
  c.x = 2.5;
  c.y = 0.5;
  c.z = 1.0;
  c.atomID = 3;
  c.type = 1;
  cloud.pts.push_back(a);
  cloud.pts.push_back(b);
  cloud.pts.push_back(c);
  cloud.idIndexMap[1] = 0;
  cloud.idIndexMap[2] = 1;
  cloud.idIndexMap[3] = 2;
  const std::vector<std::vector<int>> nList = {{1, 2, 3}, {2, 1}, {3, 1}};
  const auto ql = chill::steinhardtQl(cloud, nList, 6);
  const auto dr01 = gen::relDist(cloud, 0, 1);
  const auto dr02 = gen::relDist(cloud, 0, 2);
  const double packed[6] = {dr01[0], dr01[1], dr01[2],
                            dr02[0], dr02[1], dr02[2]};
  const double xyz[9] = {0.5, 0.5, 1.0, 1.0, 8.0, 1.0, 2.5, 0.5, 1.0};
  const int offsets[2] = {0, 2};
  const int cols[2] = {1, 2};
  // qlOneAtom averages q_lm of the atoms in cols. Those columns are
  // 1 and 2, so the buffer has to cover three atoms or the average
  // reads off the end. The local q_l of atom 0 is the first block.
  std::vector<double> qlmDr(3 * 13 * 2, 0.0);
  std::vector<double> qlmSpan(3 * 13 * 2, 0.0);
  seams::steinhardt::qlmOneAtomDr(0, 6, packed, offsets, cols, qlmDr.data());
  seams::steinhardt::qlmOneAtom(0, 6, xyz, offsets, cols, cloud.box[0],
                                cloud.box[1], cloud.box[2], qlmSpan.data());
  std::vector<double> qlDr(1, 0.0);
  std::vector<double> qlBarDr(1, 0.0);
  std::vector<double> qlSpan(1, 0.0);
  std::vector<double> qlBarSpan(1, 0.0);
  seams::steinhardt::qlOneAtom(0, 6, qlmDr.data(), offsets, cols, qlDr.data(),
                               qlBarDr.data());
  seams::steinhardt::qlOneAtom(0, 6, qlmSpan.data(), offsets, cols,
                               qlSpan.data(), qlBarSpan.data());
  REQUIRE(std::abs(qlDr[0] - qlSpan[0]) > 1e-4);
  REQUIRE_THAT(ql.ql[0], Catch::Matchers::WithinAbs(qlDr[0], 1e-5));
}

TEST_CASE("qlmOneAtom matches qlmOneAtomDr on an ortho pair", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> a;
  a.x = 0.0;
  a.y = 0.0;
  a.z = 0.0;
  a.atomID = 1;
  molSys::Point<double> b;
  b.x = 1.0;
  b.y = 0.0;
  b.z = 0.0;
  b.atomID = 2;
  cloud.pts.push_back(a);
  cloud.pts.push_back(b);
  const auto dr01 = gen::relDist(cloud, 0, 1);
  const double packed[6] = {dr01[0], dr01[1], dr01[2],
                            -dr01[0], -dr01[1], -dr01[2]};
  const double xyz[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  const int offsets[3] = {0, 1, 2};
  const int cols[2] = {1, 0};
  std::vector<double> qlmDr(2 * 2 * 13, 0.0);
  std::vector<double> qlmXyz(2 * 2 * 13, 0.0);
  seams::steinhardt::qlmOneAtomDr(0, 6, packed, offsets, cols, qlmDr.data());
  seams::steinhardt::qlmOneAtom(0, 6, xyz, offsets, cols, 10.0, 10.0, 10.0,
                                qlmXyz.data());
  for (size_t i = 0; i < qlmDr.size(); i++) {
    REQUIRE_THAT(qlmDr[i], Catch::Matchers::WithinAbs(qlmXyz[i], 1e-12));
  }
}

#ifdef SEAMS_HAS_OFFLOAD
namespace {

std::string hexBits(double x) {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  std::ostringstream os;
  os << std::hex << std::setfill('0') << std::setw(16) << u;
  return os.str();
}

void requireBitIdentical(const char *label, const chill::SteinhardtQl &a,
                         const chill::SteinhardtQl &b) {
  INFO(label);
  REQUIRE(a.ql.size() == b.ql.size());
  REQUIRE(a.qlBar.size() == b.qlBar.size());
  for (size_t i = 0; i < a.ql.size(); ++i) {
    INFO("i=" << i << " ql " << hexBits(a.ql[i]) << " vs " << hexBits(b.ql[i])
              << " qlBar " << hexBits(a.qlBar[i]) << " vs "
              << hexBits(b.qlBar[i]));
    REQUIRE(a.ql[i] == b.ql[i]);
    REQUIRE(a.qlBar[i] == b.qlBar[i]);
  }
}

chill::SteinhardtQl runSteinhardt(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<std::vector<int>> &nList, int orderL, bool offload,
    int nThreads) {
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  omp_set_num_threads(nThreads);
#endif
  setenv("SEAMS_OFFLOAD", offload ? "1" : "0", 1);
  return chill::steinhardtQl(cloud, nList, orderL);
}

void checkOffloadIdentity(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<std::vector<int>> &nList, int orderL) {
  const auto serial = runSteinhardt(cloud, nList, orderL, false, 1);
  const auto threaded = runSteinhardt(cloud, nList, orderL, false, 4);
  const auto offload = runSteinhardt(cloud, nList, orderL, true, 1);
  requireBitIdentical("offload vs serial", offload, serial);
  requireBitIdentical("offload vs threaded", offload, threaded);
  requireBitIdentical("threaded vs serial", threaded, serial);
}

} // namespace

TEST_CASE("steinhardtQl offload matches serial and threaded bit for bit",
          "[bop][offload]") {
  REQUIRE(omp_get_num_devices() > 0);

  const double lattice = 4.0;
  auto fcc = fccCloud(4, lattice);
  const double cutoff = 0.85 * lattice;
  auto fccList = nneigh::neighListO(cutoff, fcc, 1);

  molSys::PointCloud<molSys::Point<double>, double> mw;
  mw = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, mw, 1);
  REQUIRE(mw.nop > 0);
  auto mwList = nneigh::neighListO(3.5, mw, 1);

  for (int orderL : {3, 4, 6, 8}) {
    checkOffloadIdentity(fcc, fccList, orderL);
    checkOffloadIdentity(mw, mwList, orderL);
  }

  setenv("SEAMS_OFFLOAD", "1", 1);
  const auto q4 = chill::steinhardtQl(fcc, fccList, 4);
  const auto q6 = chill::steinhardtQl(fcc, fccList, 6);
  REQUIRE(q4.ql.size() == static_cast<size_t>(fcc.nop));
  for (int i = 0; i < fcc.nop; i++) {
    REQUIRE_THAT(q4.ql[i], Catch::Matchers::WithinAbs(0.190941, 1e-5));
    REQUIRE_THAT(q6.ql[i], Catch::Matchers::WithinAbs(0.574524, 1e-5));
    REQUIRE_THAT(q4.qlBar[i], Catch::Matchers::WithinAbs(q4.ql[i], 1e-9));
    REQUIRE_THAT(q6.qlBar[i], Catch::Matchers::WithinAbs(q6.ql[i], 1e-9));
  }
}
#endif

TEST_CASE("cutoff q_l skips the Lechner-Dellago average", "[bop]") {
  const double lattice = 6.35;
  auto cloud = fccCloud(3, lattice);
  for (auto &p : cloud.pts) {
    p.type = 1;
  }
  const double cutoff = 0.8 * lattice;
  const auto rows = nneigh::neighListO(cutoff, cloud, 1);
  const auto full = chill::steinhardtQl(cloud, rows, 6);
  const auto both = chill::steinhardtQlCutoff(cloud, cutoff, 6, 1, true);
  const auto local = chill::steinhardtQlCutoff(cloud, cutoff, 6, 1, false);
  REQUIRE(both.ql.size() == full.ql.size());
  for (std::size_t i = 0; i < full.ql.size(); ++i) {
    REQUIRE_THAT(both.ql[i], Catch::Matchers::WithinAbs(full.ql[i], 1e-8));
    REQUIRE_THAT(both.qlBar[i], Catch::Matchers::WithinAbs(full.qlBar[i], 1e-8));
    REQUIRE_THAT(local.ql[i], Catch::Matchers::WithinAbs(full.ql[i], 1e-8));
    REQUIRE(local.qlBar[i] == 0.0);
  }
  const auto q3 = chill::steinhardtQlCutoff(cloud, cutoff, 3, 1, true);
  const auto q3rows = chill::steinhardtQl(cloud, rows, 3);
  for (std::size_t i = 0; i < q3.ql.size(); ++i) {
    REQUIRE_THAT(q3.ql[i], Catch::Matchers::WithinAbs(q3rows.ql[i], 1e-8));
    REQUIRE_THAT(q3.qlBar[i], Catch::Matchers::WithinAbs(q3rows.qlBar[i], 1e-8));
  }
}

TEST_CASE("cutoff orders retain every bit across distant images of a dyadic lattice",
          "[bop][translated-order]") {
  constexpr double length = 12.0;
  constexpr double cutoff = 4.75;
  for (bool tilted : {false, true}) {
    auto reference = dseams_test::lattice({{0, 0, 0}}, 3, 4.0);
    reference.pts[0].x = 0.125;
    reference.pts[1].y = -0.25;
    reference.pts[8].z += 0.375;
    const double xy = tilted ? 1.25 : 0.0;
    const double xz = tilted ? -0.5 : 0.0;
    const double yz = tilted ? 0.75 : 0.0;
    if (tilted) {
      reference.box = {length + xy - xz, length + yz, length, xy, xz, yz};
      reference.boxLow[0] = xz;
    }
    // Every coordinate, lattice shift and short displacement is exact.
    // The common offset also puts one frame outside the fast wrap range.
    for (double origin : {0.0, 0x1p32}) {
      CAPTURE(tilted, origin);
      auto moved = reference;
      for (auto &p : moved.pts) {
        const double i = p.atomID % 5 - 2;
        const double j = p.atomID % 7 - 3;
        const double k = p.atomID % 3 - 1;
        p.x += origin + length * i + xy * j + xz * k;
        p.y += origin + length * j + yz * k;
        p.z += origin + length * k;
      }
      for (int l : {3, 4, 6}) {
        CAPTURE(l);
        for (bool average : {false, true}) {
          CAPTURE(average);
          const auto a = chill::steinhardtQlCutoff(reference, cutoff, l, 1, average);
          const auto b = chill::steinhardtQlCutoff(moved, cutoff, l, 1, average);
          REQUIRE(a.ql.size() == reference.pts.size());
          REQUIRE(a.ql.front() > 0.0);
          CHECK(a.ql == b.ql);
          CHECK(a.qlBar == b.qlBar);
        }
      }
      std::array<std::vector<double>, 4> a, b;
      REQUIRE(chill::q4q6ChillPlus(reference, cutoff, 1, a[0], a[1], a[2], a[3]));
      REQUIRE(chill::q4q6ChillPlus(moved, cutoff, 1, b[0], b[1], b[2], b[3]));
      for (std::size_t i = 0; i < a.size(); ++i) {
        CAPTURE(i);
        CHECK(a[i] == b[i]);
      }
    }
  }
}

TEST_CASE("triclinic shifted periodic images preserve cutoff Steinhardt and q4q6ChillPlus",
          "[bop][triclinic]") {
  // Build a 2x2x2 diamond-cubic lattice inside a tilted triclinic supercell.
  const double lx = 12.7;
  const double ly = 12.7;
  const double lz = 12.7;
  const double xy = 1.5;
  const double xz = 0.8;
  const double yz = 0.7;
  const double xlo = 0.0;
  const double ylo = 0.0;
  const double zlo = 0.0;
  const double xloBound = xlo + std::min({0.0, xy, xz, xy + xz});
  const double xhiBound = xlo + lx + std::max({0.0, xy, xz, xy + xz});
  const double yloBound = ylo + std::min(0.0, yz);
  const double yhiBound = ylo + ly + std::max(0.0, yz);

  const double basis[8][3] = {
      {0.0, 0.0, 0.0},    {0.0, 0.5, 0.5},    {0.5, 0.0, 0.5},    {0.5, 0.5, 0.0},
      {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25},
  };

  auto makeCloud = [&](bool shiftImages) {
    molSys::PointCloud<molSys::Point<double>, double> c;
    c.box = {xhiBound - xloBound, yhiBound - yloBound, lz, xy, xz, yz};
    c.boxLow = {xloBound, yloBound, zlo};
    c.currentFrame = 1;
    int id = 1;
    for (int ix = 0; ix < 2; ++ix) {
      for (int iy = 0; iy < 2; ++iy) {
        for (int iz = 0; iz < 2; ++iz) {
          for (int b = 0; b < 8; ++b) {
            double sx = 0.5 * (ix + basis[b][0]);
            double sy = 0.5 * (iy + basis[b][1]);
            double sz = 0.5 * (iz + basis[b][2]);
            if (shiftImages) {
              const int idx = id - 1;
              sx += static_cast<double>((idx % 3) - 1);
              sy += static_cast<double>(((idx / 3) % 3) - 1);
              sz += static_cast<double>(((idx / 9) % 3) - 1);
            }
            molSys::Point<double> p;
            p.type = 1;
            p.atomID = id;
            p.molID = id;
            p.x = xlo + lx * sx + xy * sy + xz * sz;
            p.y = ylo + ly * sy + yz * sz;
            p.z = zlo + lz * sz;
            c.idIndexMap[id] = static_cast<int>(c.pts.size());
            c.pts.push_back(p);
            ++id;
          }
        }
      }
    }
    c.nop = static_cast<int>(c.pts.size());
    return c;
  };

  auto refCloud = makeCloud(false);
  auto shiftedCloud = makeCloud(true);
  const double cutoff = 3.5;

  for (int l : {3, 4, 6}) {
    const auto refQl = chill::steinhardtQlCutoff(refCloud, cutoff, l, 1, true, true);
    const auto shQl = chill::steinhardtQlCutoff(shiftedCloud, cutoff, l, 1, true, true);
    const auto shLocal = chill::steinhardtQlCutoff(shiftedCloud, cutoff, l, 1, false, false);
    REQUIRE(shQl.ql.size() == refQl.ql.size());
    for (std::size_t i = 0; i < refQl.ql.size(); ++i) {
      REQUIRE_THAT(shQl.ql[i], Catch::Matchers::WithinAbs(refQl.ql[i], 1e-10));
      REQUIRE_THAT(shLocal.ql[i], Catch::Matchers::WithinAbs(refQl.ql[i], 1e-10));
      REQUIRE_THAT(shQl.qlBar[i], Catch::Matchers::WithinAbs(refQl.qlBar[i], 1e-10));
      if (l == 4 || l == 6) {
        REQUIRE_THAT(shQl.wl[i], Catch::Matchers::WithinAbs(refQl.wl[i], 1e-10));
      }
    }
  }

  std::vector<double> r4, r6, r4b, r6b, s4, s6, s4b, s6b;
  REQUIRE(chill::q4q6ChillPlus(refCloud, cutoff, 1, r4, r6, r4b, r6b));
  REQUIRE(chill::q4q6ChillPlus(shiftedCloud, cutoff, 1, s4, s6, s4b, s6b));
  for (int i = 0; i < refCloud.nop; ++i) {
    const auto u = static_cast<std::size_t>(i);
    REQUIRE_THAT(s4[u], Catch::Matchers::WithinAbs(r4[u], 1e-10));
    REQUIRE_THAT(s6[u], Catch::Matchers::WithinAbs(r6[u], 1e-10));
    REQUIRE_THAT(s4b[u], Catch::Matchers::WithinAbs(r4b[u], 1e-10));
    REQUIRE_THAT(s6b[u], Catch::Matchers::WithinAbs(r6b[u], 1e-10));
    REQUIRE(shiftedCloud.pts[u].iceType == refCloud.pts[u].iceType);
  }
}

TEST_CASE("reduced triclinic cell outside Smith ball uses Euclidean MIC across CSR and BOP",
          "[bop][triclinic]") {
  // Valid reduced LAMMPS triclinic box (|xy|,|xz|,|yz| <= L/2, shortest nonzero
  // lattice vector is 7.0 A so Euclidean MIC is strictly unique for d < 3.5 A),
  // while face separation h_a < 7.0 A puts cutoff = 3.5 A outside the Smith ball.
  const double lx = 7.0;
  const double ly = 7.0;
  const double lz = 7.0;
  const double xy = 3.4;
  const double xz = 3.4;
  const double yz = 3.4;
  const double xloBound = std::min({0.0, xy, xz, xy + xz});
  const double xhiBound = lx + std::max({0.0, xy, xz, xy + xz});
  const double yloBound = std::min(0.0, yz);
  const double yhiBound = ly + std::max(0.0, yz);

  molSys::PointCloud<molSys::Point<double>, double> c;
  c.box = {xhiBound - xloBound, yhiBound - yloBound, lz, xy, xz, yz};
  c.boxLow = {xloBound, yloBound, 0.0};
  c.currentFrame = 1;
  // Pair (0,1) at frac (0.49, 0.25, 0.15) has |relDist| = 3.3308 A < 3.5 A,
  // whereas |fracDelta| = 5.3995 A > 3.5 A.
  const double coords[3][3] = {
      {0.0, 0.0, 0.0},
      {4.79, 2.26, 1.05},
      {1.5, 0.2, 0.3},
  };
  for (int i = 0; i < 3; ++i) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = i + 1;
    p.x = coords[i][0];
    p.y = coords[i][1];
    p.z = coords[i][2];
    c.idIndexMap[p.atomID] = i;
    c.pts.push_back(p);
  }
  c.nop = 3;

  const auto dr01 = gen::relDist(c, 0, 1);
  const double d01 = std::sqrt(dr01[0] * dr01[0] + dr01[1] * dr01[1] + dr01[2] * dr01[2]);
  REQUIRE(d01 < 3.5);

  // Cutoff CSR and neighbour lists must include pair (0, 1).
  std::vector<int> off, cols;
  REQUIRE(nneigh::orthoFullCsr(c, nullptr, 3.5, off, cols));
  REQUIRE(off.size() == 4);
  const bool csrHas01 = std::find(cols.begin() + off[0], cols.begin() + off[1], 1) !=
                        cols.begin() + off[1];
  REQUIRE(csrHas01);

  const auto rows = nneigh::neighListO(3.5, c, 1);
  REQUIRE(std::find(rows[0].begin() + 1, rows[0].end(), 2) != rows[0].end());

  // Cutoff and mutual Steinhardt must agree with manual relDist-based steinhardtQl.
  const auto q6Ref = chill::steinhardtQl(c, rows, 6);
  const auto q6Cut = chill::steinhardtQlCutoff(c, 3.5, 6, 1, true, true);
  const auto q6CutLocal = chill::steinhardtQlCutoff(c, 3.5, 6, 1, false, false);
  const auto q6Mut = chill::steinhardtQlMutual(c, 2, 3.5, 1, 6);
  const auto mutRows = nneigh::kNearestNeighbourList(c, 2, 3.5, 1, true);
  const auto q6MutRef = chill::steinhardtQl(c, mutRows, 6);
  for (int i = 0; i < 3; ++i) {
    const auto u = static_cast<std::size_t>(i);
    REQUIRE_THAT(q6Cut.ql[u], Catch::Matchers::WithinAbs(q6Ref.ql[u], 1e-10));
    REQUIRE_THAT(q6CutLocal.ql[u], Catch::Matchers::WithinAbs(q6Ref.ql[u], 1e-10));
    REQUIRE_THAT(q6Cut.qlBar[u], Catch::Matchers::WithinAbs(q6Ref.qlBar[u], 1e-10));
    REQUIRE_THAT(q6Mut.ql[u], Catch::Matchers::WithinAbs(q6MutRef.ql[u], 1e-10));
    REQUIRE_THAT(q6Mut.qlBar[u], Catch::Matchers::WithinAbs(q6MutRef.qlBar[u], 1e-10));
  }

  // Fused q4q6ChillPlus must agree with manual relDist-based q4/q6.
  const auto q4Ref = chill::steinhardtQl(c, rows, 4);
  auto cFused = c;
  std::vector<double> fq4, fq6, fq4b, fq6b;
  REQUIRE(chill::q4q6ChillPlus(cFused, 3.5, 1, fq4, fq6, fq4b, fq6b));
  for (int i = 0; i < 3; ++i) {
    const auto u = static_cast<std::size_t>(i);
    REQUIRE_THAT(fq4[u], Catch::Matchers::WithinAbs(q4Ref.ql[u], 1e-10));
    REQUIRE_THAT(fq6[u], Catch::Matchers::WithinAbs(q6Ref.ql[u], 1e-10));
    REQUIRE_THAT(fq4b[u], Catch::Matchers::WithinAbs(q4Ref.qlBar[u], 1e-10));
    REQUIRE_THAT(fq6b[u], Catch::Matchers::WithinAbs(q6Ref.qlBar[u], 1e-10));
  }

  // getCorrelPlus default Fp64 path must match Dot2 (relDist) path on c_ij.
  auto cFp64 = c;
  auto cDot2 = c;
  const auto savedMode = seams::product::mode();
  seams::product::setMode(seams::product::Mode::Fp64);
  chill::getCorrelPlus(cFp64, rows, false);
  seams::product::setMode(seams::product::Mode::Dot2);
  chill::getCorrelPlus(cDot2, rows, false);
  seams::product::setMode(savedMode);
  REQUIRE(cFp64.pts[0].c_ij.size() == cDot2.pts[0].c_ij.size());
  for (std::size_t k = 0; k < cDot2.pts[0].c_ij.size(); ++k) {
    REQUIRE_THAT(cFp64.pts[0].c_ij[k].c_value,
                 Catch::Matchers::WithinAbs(cDot2.pts[0].c_ij[k].c_value, 1e-10));
  }
  // Fused q4q6ChillPlus bonds must match Dot2 bonds too.
  REQUIRE(cFused.pts[0].c_ij.size() == cDot2.pts[0].c_ij.size());
  for (std::size_t k = 0; k < cDot2.pts[0].c_ij.size(); ++k) {
    REQUIRE_THAT(cFused.pts[0].c_ij[k].c_value,
                 Catch::Matchers::WithinAbs(cDot2.pts[0].c_ij[k].c_value, 1e-10));
  }
}

TEST_CASE("getq6 and reclassifyWater handle coincident pairs and empty bond lists safely",
          "[bop]") {
  // Coincident-only pair: r == 0 must not trigger out-of-bounds ylm access or NaN.
  molSys::PointCloud<molSys::Point<double>, double> coinc;
  coinc.box = {20.0, 20.0, 20.0};
  coinc.boxLow = {0.0, 0.0, 0.0};
  coinc.currentFrame = 1;
  for (int i = 0; i < 2; ++i) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = i + 1;
    p.x = 1.0;
    p.y = 1.0;
    p.z = 1.0;
    p.iceType = molSys::atom_state_type::water;
    coinc.idIndexMap[p.atomID] = i;
    coinc.pts.push_back(p);
  }
  coinc.nop = 2;
  const std::vector<std::vector<int>> coincRows = {{1, 2}, {2, 1}};
  const auto q6Coinc = chill::getq6(coinc, coincRows, false);
  REQUIRE(q6Coinc.size() == 2);
  REQUIRE(std::isfinite(q6Coinc[0]));
  REQUIRE(std::isfinite(q6Coinc[1]));
  REQUIRE_THAT(q6Coinc[0], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(q6Coinc[1], Catch::Matchers::WithinAbs(0.0, 1e-12));

  // Mixed real + coincident neighbour: valid bond must still yield c_6(i,j) = 1.0
  // for a single antiparallel pair (even l=6 satisfies Y_6m(-r) = +Y_6m(r)).
  molSys::PointCloud<molSys::Point<double>, double> mixed = coinc;
  molSys::Point<double> p3;
  p3.type = 1;
  p3.atomID = 3;
  p3.molID = 3;
  p3.x = 3.75;
  p3.y = 1.0;
  p3.z = 1.0;
  mixed.idIndexMap[3] = 2;
  mixed.pts.push_back(p3);
  mixed.nop = 3;
  const std::vector<std::vector<int>> mixedRows = {{1, 2, 3}, {2, 1, 3}, {3, 1, 2}};
  const auto q6Mixed = chill::getq6(mixed, mixedRows, false);
  REQUIRE(q6Mixed.size() == 3);
  for (double v : q6Mixed) {
    REQUIRE(std::isfinite(v));
  }
  // Atom 3 has two identical non-zero bonds (to coincident atoms 1 and 2), each
  // antiparallel to their bond to atom 3, so all three have unit correlation 1.0.
  REQUIRE_THAT(q6Mixed[2], Catch::Matchers::WithinAbs(1.0, 1e-12));

  // reclassifyWater with empty c_ij and q6 > 0.5 must stay water without 0/0.
  std::vector<double> highQ6 = {0.9, 0.9};
  chill::reclassifyWater(coinc, highQ6);
  REQUIRE(coinc.pts[0].iceType == molSys::atom_state_type::water);
  REQUIRE(coinc.pts[1].iceType == molSys::atom_state_type::water);
}

TEST_CASE("a min-image throw inside CHILL leaves the OpenMP region as an exception", "[bop]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud.box, cloud.boxLow, 0.0, 0.0, 0.0, 1.0e17, 1.0, 0.4,
                                        0.3, 0.3, 0.3));
  cloud.nop = 5;
  cloud.pts.resize(5);
  for (int i = 0; i < 5; ++i) {
    cloud.pts[static_cast<std::size_t>(i)].atomID = i + 1;
    cloud.pts[static_cast<std::size_t>(i)].type = 1;
    cloud.idIndexMap[i + 1] = i;
  }
  cloud.pts[1].y = 0.8;
  cloud.pts[0].c_ij = {{molSys::bond_type::staggered, 0.0},
                       {molSys::bond_type::staggered, 0.0},
                       {molSys::bond_type::out_of_range, 0.0},
                       {molSys::bond_type::out_of_range, 0.0}};
  std::vector<std::vector<int>> nList(5);
  nList[0] = {1, 2, 3, 4, 5};
  for (int i = 1; i < 5; ++i) {
    nList[static_cast<std::size_t>(i)] = {i + 1};
  }
#ifdef SEAMS_HAS_OPENMP
  omp_set_num_threads(2);
#endif
  REQUIRE_THROWS_AS(chill::getIceTypePlusNoPrint(cloud, nList, false), std::runtime_error);
  REQUIRE_THROWS_AS(chill::getIceTypeNoPrint(cloud, nList, false), std::runtime_error);
}

TEST_CASE("spherical harmonics and radialCoord preserve accuracy near the poles", "[bop]") {
  const double eps = 1.0e-10;
  const std::array<double, 3> north{eps, 0.0, 1.0};
  const std::array<double, 3> south{eps, 0.0, -1.0};
  const auto angN = sph::radialCoord(north);
  const auto angS = sph::radialCoord(south);
  REQUIRE_THAT(angN[1], Catch::Matchers::WithinRel(eps, 1e-12));
  // Near theta = pi, ulp(pi) = 4.44e-16 limits pi - angS[1] to ~4.4e-6 relative to eps = 1e-10.
  REQUIRE_THAT(angS[1], Catch::Matchers::WithinAbs(std::numbers::pi - eps, 1e-15));
  REQUIRE_THAT(std::numbers::pi - angS[1], Catch::Matchers::WithinRel(eps, 1e-5));

  // At a pole |Y_l^1| -> (theta/2) * sqrt((2l+1) * l * (l+1) / (4*pi)), the leading
  // term in the distance theta from that pole. acos(z/r) returns 0 (or pi) for
  // eps = 1e-10, and sqrt(1 - cos^2(theta)) returns 0, so either form drops the
  // whole m = +/-1 pair. Orders 3, 4, 6 and 8 take the closed forms and the rest
  // take the general recurrence, so the sweep covers both.
  for (int l = 1; l <= 9; ++l) {
    INFO("l " << l);
    const double want =
        0.5 * eps * std::sqrt((2.0 * l + 1.0) * l * (l + 1.0) / (4.0 * std::numbers::pi));
    const auto yN = sph::spheriHarmo(l, angN);
    const auto yS = sph::spheriHarmo(l, angS);
    REQUIRE(yN.size() == static_cast<std::size_t>(2 * l + 1));
    REQUIRE(yS.size() == static_cast<std::size_t>(2 * l + 1));
    for (const int m : {-1, 1}) {
      const auto at = static_cast<std::size_t>(l + m);
      REQUIRE_THAT(std::abs(yN[at]), Catch::Matchers::WithinRel(want, 1e-11));
      REQUIRE_THAT(std::abs(yS[at]), Catch::Matchers::WithinRel(want, 1e-5));
    }
  }
  const auto y6N = sph::spheriHarmo(6, angN);
  for (const auto &v : y6N) {
    REQUIRE(std::isfinite(v.real()));
    REQUIRE(std::isfinite(v.imag()));
  }
}
