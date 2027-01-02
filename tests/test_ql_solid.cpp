// Copyright (c) d-SEAMS developers
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bop.hpp>
#include <cell_walk.hpp>
#include <chill_plus_scheme.hpp>
#include <local_symmetry.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_rows.hpp>
#include <ylm_cartesian.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <thread>
#include <utility>
#include <vector>

namespace {

molSys::PointCloud<molSys::Point<double>, double> iceIc(int cells) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const double bond = 2.75;
  const double lattice = 4.0 * bond / std::sqrt(3.0);
  const double side = cells * lattice;
  cloud.box = {side, side, side};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const double fcc[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  int id = 1;
  for (int i = 0; i < cells; i++) {
    for (int j = 0; j < cells; j++) {
      for (int k = 0; k < cells; k++) {
        for (int b = 0; b < 8; b++) {
          molSys::Point<double> p;
          const int f = b % 4;
          const double shift = b < 4 ? 0.0 : 0.25;
          p.x = std::fmod((i + fcc[f][0] + shift) * lattice, side);
          p.y = std::fmod((j + fcc[f][1] + shift) * lattice, side);
          p.z = std::fmod((k + fcc[f][2] + shift) * lattice, side);
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          cloud.idIndexMap[id] = cloud.nop;
          cloud.pts.push_back(p);
          ++cloud.nop;
          ++id;
        }
      }
    }
  }
  return cloud;
}

molSys::PointCloud<molSys::Point<double>, double> iceIhCell() {
  const auto cell = symm::crystal(symm::Crystal::iceIh);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const double a = cell.vectors(0, 0);
  const double xy = cell.vectors(1, 0);
  const double ly = cell.vectors(1, 1);
  const double lz = cell.vectors(2, 2);
  const double xmin = std::min(0.0, xy);
  const double xmax = std::max(0.0, xy);
  cloud.box = {a + xmax - xmin, ly, lz, xy, 0.0, 0.0};
  cloud.boxLow = {xmin, 0.0, 0.0};
  cloud.currentFrame = 1;
  int id = 1;
  for (Eigen::Index i = 0; i < cell.cartesian.rows(); ++i) {
    molSys::Point<double> p;
    p.x = cell.cartesian(i, 0);
    p.y = cell.cartesian(i, 1);
    p.z = cell.cartesian(i, 2);
    p.type = 1;
    p.atomID = id;
    p.molID = id;
    cloud.idIndexMap[id] = cloud.nop;
    cloud.pts.push_back(p);
    ++cloud.nop;
    ++id;
  }
  return cloud;
}

molSys::PointCloud<molSys::Point<double>, double> liquidBox(int n, unsigned seed) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> u(0.0, 20.0);
  for (int i = 0; i < n; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    cloud.idIndexMap[p.atomID] = cloud.nop;
    cloud.pts.push_back(p);
    ++cloud.nop;
  }
  return cloud;
}

void expectSameLabels(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  auto ref = cloud;
  const auto rows = nneigh::neighListO(3.5, ref, 1);
  chill::getCorrelPlus(ref, rows, false, 4);
  chill::getIceTypePlusNoPrint(ref, rows, false, true);
  auto got = cloud;
  const auto again = nneigh::neighListO(3.5, got, 1);
  chill::applyChillPlus(got, again, chill::ChillPlusRule::Published, false);
  REQUIRE(got.nop == ref.nop);
  for (int i = 0; i < ref.nop; i++) {
    REQUIRE(got.pts[static_cast<std::size_t>(i)].molID ==
            ref.pts[static_cast<std::size_t>(i)].molID);
    REQUIRE(got.pts[static_cast<std::size_t>(i)].iceType ==
            ref.pts[static_cast<std::size_t>(i)].iceType);
  }
}

double maxAbs(const std::vector<double> &a, const std::vector<double> &b) {
  double worst = 0.0;
  for (std::size_t i = 0; i < a.size(); i++) {
    worst = std::max(worst, std::fabs(a[i] - b[i]));
  }
  return worst;
}

} // namespace

TEST_CASE("solid q4 and q6 match the neighbour-list path", "[ql][solid]") {
  auto cloud = iceIc(2);
  const auto rows = nneigh::kNearestNeighbourList(cloud, 4, 5.0, 1, true);
  for (int order : {3, 4, 6}) {
    const auto ref = chill::steinhardtQl(cloud, rows, order);
    const auto got = chill::steinhardtQlMutual(cloud, 4, 5.0, 1, order);
    REQUIRE(maxAbs(ref.ql, got.ql) < 1e-12);
    REQUIRE(maxAbs(ref.qlBar, got.qlBar) < 1e-12);
  }
}

TEST_CASE("solid q4 and q6 match on a disordered cloud", "[ql][solid]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {18.0, 18.0, 18.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 18.0);
  for (int i = 0; i < 80; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    cloud.idIndexMap[p.atomID] = cloud.nop;
    cloud.pts.push_back(p);
    ++cloud.nop;
  }
  const auto rows = nneigh::kNearestNeighbourList(cloud, 4, 6.0, 1, true);
  for (int order : {4, 6}) {
    const auto ref = chill::steinhardtQl(cloud, rows, order);
    const auto got = chill::steinhardtQlMutual(cloud, 4, 6.0, 1, order);
    const auto again = chill::steinhardtQlMutual(cloud, 4, 6.0, 1, order);
    REQUIRE(maxAbs(ref.ql, got.ql) < 1e-12);
    REQUIRE(maxAbs(ref.qlBar, got.qlBar) < 1e-12);
    REQUIRE(maxAbs(got.ql, again.ql) < 1e-12);
    REQUIRE(maxAbs(got.qlBar, again.qlBar) < 1e-12);
  }
}

TEST_CASE("published CHILL+ CSR labels match the row rule per molecule", "[chill][solid]") {
  expectSameLabels(iceIc(2));
  expectSameLabels(iceIhCell());
  expectSameLabels(liquidBox(80, 91001));
  auto mixed = iceIc(2);
  const double side = mixed.box[0];
  std::mt19937 rng(93003);
  std::uniform_real_distribution<double> u(0.0, side);
  const int base = mixed.nop;
  for (int i = 0; i < 24; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = base + i + 1;
    p.molID = p.atomID;
    mixed.idIndexMap[p.atomID] = mixed.nop;
    mixed.pts.push_back(p);
    ++mixed.nop;
  }
  expectSameLabels(mixed);
}

TEST_CASE("symbolic cubic pre-filter falls back outside its certificate", "[chill][prefilter]") {
  auto ice = iceIc(2);
  auto viaFilter = ice;
  REQUIRE(chill::chillPlusSymbolicPrefilter(viaFilter, 3.5, 1));
  REQUIRE(chill::chillPlusPublishedCutoff(ice, 3.5, 1));
  for (int i = 0; i < ice.nop; i++) {
    REQUIRE(viaFilter.pts[static_cast<std::size_t>(i)].iceType ==
            molSys::atom_state_type::cubic);
    REQUIRE(ice.pts[static_cast<std::size_t>(i)].iceType ==
            molSys::atom_state_type::cubic);
    const auto &a = viaFilter.pts[static_cast<std::size_t>(i)].c_ij;
    const auto &b = ice.pts[static_cast<std::size_t>(i)].c_ij;
    REQUIRE(a.size() == b.size());
    for (std::size_t k = 0; k < a.size(); k++) {
      REQUIRE(std::fabs(a[k].c_value - b[k].c_value) < 1e-12);
    }
  }
  molSys::PointCloud<molSys::Point<double>, double> liquid;
  liquid.box = {20.0, 20.0, 20.0};
  liquid.boxLow = {0.0, 0.0, 0.0};
  liquid.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 20.0);
  for (int i = 0; i < 70; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    liquid.idIndexMap[p.atomID] = liquid.nop;
    liquid.pts.push_back(p);
    ++liquid.nop;
  }
  auto untouched = liquid;
  REQUIRE_FALSE(chill::chillPlusSymbolicPrefilter(liquid, 3.5, 1));
  for (int i = 0; i < liquid.nop; i++) {
    REQUIRE(liquid.pts[static_cast<std::size_t>(i)].iceType ==
            untouched.pts[static_cast<std::size_t>(i)].iceType);
    REQUIRE(liquid.pts[static_cast<std::size_t>(i)].c_ij.size() ==
            untouched.pts[static_cast<std::size_t>(i)].c_ij.size());
  }
}

TEST_CASE("published cutoff CHILL+ matches the neighbour-list rule", "[chill][solid]") {
  auto check = [](molSys::PointCloud<molSys::Point<double>, double> cloud) {
    auto ref = cloud;
    const auto rows = nneigh::neighListO(3.5, ref, 1);
    chill::applyChillPlus(ref, rows, chill::ChillPlusRule::Published, false);
    REQUIRE(chill::chillPlusPublishedCutoff(cloud, 3.5, 1));
    for (int i = 0; i < cloud.nop; i++) {
      REQUIRE(cloud.pts[static_cast<std::size_t>(i)].iceType ==
              ref.pts[static_cast<std::size_t>(i)].iceType);
      const auto &a = cloud.pts[static_cast<std::size_t>(i)].c_ij;
      const auto &b = ref.pts[static_cast<std::size_t>(i)].c_ij;
      REQUIRE(a.size() == b.size());
      for (std::size_t k = 0; k < a.size(); k++) {
        REQUIRE(std::fabs(a[k].c_value - b[k].c_value) < 1e-12);
      }
    }
  };
  check(iceIc(2));
  molSys::PointCloud<molSys::Point<double>, double> liquid;
  liquid.box = {20.0, 20.0, 20.0};
  liquid.boxLow = {0.0, 0.0, 0.0};
  liquid.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 20.0);
  for (int i = 0; i < 70; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    liquid.idIndexMap[p.atomID] = liquid.nop;
    liquid.pts.push_back(p);
    ++liquid.nop;
  }
  check(liquid);
}

TEST_CASE("CHILL+ retains the same four correlations on translated images",
          "[chill][translated-bonds]") {
  auto cloud = iceIc(2);
  // Make all coordinates and box translations exactly representable.
  const double scale = 8.0 / cloud.box[0];
  cloud.box = {12.0, 12.0, 12.0};
  for (auto &p : cloud.pts) {
    p.x = 1.5 * std::round(scale * p.x);
    p.y = 1.5 * std::round(scale * p.y);
    p.z = 1.5 * std::round(scale * p.z);
  }
  cloud.pts[0].x += 0.125;
  cloud.pts[9].y -= 0.0625;
  std::vector<int> offsets, cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 3.5, offsets, cols));
  auto expected = cloud;
  chill::chillPlusFromCsr(expected, offsets, cols, true);
  for (const double origin : {0.0, 0x1p24, 0x1p32}) {
    auto shifted = cloud;
    for (auto &p : shifted.pts) {
      p.x += origin + 12 * (p.atomID % 7 - 3);
      p.y += origin + 12 * (p.atomID % 5 - 2);
      p.z += origin + 12 * (p.atomID % 3 - 1);
    }
    for (const auto classify : {chill::chillPlusPublishedCutoff, chill::chillPlusRowByRow}) {
      CAPTURE(origin);
      auto actual = shifted;
      REQUIRE(classify(actual, 3.5, 1));
      for (std::size_t i = 0; i < actual.pts.size(); ++i) {
        CAPTURE(i);
        const auto &a = actual.pts[i];
        const auto &b = expected.pts[i];
        REQUIRE(a.iceType == b.iceType);
        REQUIRE(a.c_ij.size() == 4);
        REQUIRE(b.c_ij.size() == 4);
        for (std::size_t k = 0; k < 4; ++k) {
          REQUIRE(a.c_ij[k].classifier == b.c_ij[k].classifier);
          REQUIRE(a.c_ij[k].c_value == b.c_ij[k].c_value);
        }
      }
    }
  }
}

TEST_CASE("cutoff CHILL+ calls on two threads keep their own rows", "[chill][solid]") {
  const std::array frames{iceIc(4), liquidBox(300, 91001)};
  const auto classified = [](auto cloud) {
    std::vector<std::pair<int, double>> seen;
    if (chill::chillPlusPublishedCutoff(cloud, 3.5, 1)) {
      for (const auto &p : cloud.pts) {
        seen.emplace_back(static_cast<int>(p.iceType), 0.0);
        for (const auto &bond : p.c_ij) {
          seen.emplace_back(static_cast<int>(bond.classifier), bond.c_value);
        }
      }
    }
    return seen;
  };
  const std::array expected{classified(frames[0]), classified(frames[1])};
  REQUIRE(expected[0].size() == 5 * frames[0].pts.size());
  REQUIRE(expected[1].size() > frames[1].pts.size());
  std::array<int, 2> changed{};
  std::vector<std::thread> callers;
  for (std::size_t k = 0; k < frames.size(); ++k) {
    callers.emplace_back([&, k] {
      for (int call = 0; call < 50; ++call) {
        changed[k] += classified(frames[k]) == expected[k] ? 0 : 1;
      }
    });
  }
  for (auto &caller : callers) {
    caller.join();
  }
  CHECK(changed[0] == 0);
  CHECK(changed[1] == 0);
}

TEST_CASE("CHILL+ reads rows one at a time as it reads a list", "[chill][solid]") {
  const auto check = [](molSys::PointCloud<molSys::Point<double>, double> cloud, double cutoff) {
    auto walked = cloud;
    REQUIRE(chill::chillPlusPublishedCutoff(cloud, cutoff, 1));
    REQUIRE(chill::chillPlusRowByRow(walked, cutoff, 1));
    for (std::size_t i = 0; i < cloud.pts.size(); i++) {
      INFO("atom " << i);
      CHECK(walked.pts[i].iceType == cloud.pts[i].iceType);
      const auto &got = walked.pts[i].c_ij;
      const auto &want = cloud.pts[i].c_ij;
      REQUIRE(got.size() == want.size());
      for (std::size_t k = 0; k < want.size(); k++) {
        CHECK(got[k].c_value == want[k].c_value);
        CHECK(got[k].classifier == want[k].classifier);
      }
    }
    return walked;
  };
  // One, three and five cells along an edge.
  for (const int cells : {1, 2, 3}) {
    INFO(cells << " lattice constants");
    const auto ice = check(iceIc(cells), 3.5);
    CHECK(std::all_of(ice.pts.begin(), ice.pts.end(), [](const auto &p) {
      return p.iceType == molSys::atom_state_type::cubic;
    }));
  }
  check(liquidBox(300, 91001), 3.5);
  // Two, three and one cell, and molecules outside the box.
  auto slab = liquidBox(60, 93003);
  slab.box = {8.0, 12.0, 6.0};
  check(slab, 3.5);
  // Molecules of another type take no part.
  auto mixed = iceIc(2);
  for (std::size_t i = 0; i < mixed.pts.size(); i += 5) {
    mixed.pts[i].type = 2;
  }
  check(mixed, 3.5);

  // Three molecules at a bond length from the first and a fourth exactly at the
  // cutoff, 2^2 + 3^2 + 6^2 = 7^2 in units of m. The squares round to less than
  // that of the cutoff.
  const double m = 0.5 + 0x1p-27;
  const double b = 2.75 / std::sqrt(3.0);
  const double from[5][3] = {
      {0.0, 0.0, 0.0}, {b, b, b}, {b, -b, -b}, {-b, b, -b}, {-6.0 * m, -3.0 * m, 2.0 * m}};
  auto tie = liquidBox(5, 91001);
  tie.box = {8.0, 8.0, 8.0};
  for (std::size_t i = 0; i < tie.pts.size(); i++) {
    tie.pts[i].x = 4.0 + from[i][0];
    tie.pts[i].y = 4.0 + from[i][1];
    tie.pts[i].z = 4.0 + from[i][2];
  }
  CHECK(check(tie, 7.0 * m).pts[0].c_ij.size() == 3);

  auto tilted = iceIhCell();
  CHECK_FALSE(chill::chillPlusRowByRow(tilted, 3.5, 1));
}

TEST_CASE("Cartesian l=4 matches the trigonometric harmonic", "[ql][solid]") {
  const std::vector<std::array<double, 3>> dirs = {
      {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 2.5}, {0.0, 0.0, -1.2},
      {0.2, -0.4, 0.7}, {3.0, 0.1, 0.05}};
  for (const auto &d : dirs) {
    const auto angles = sph::radialCoord({d[0], d[1], d[2]});
    const auto host = sph::spheriHarmo(4, angles);
    double re[9];
    double im[9];
    REQUIRE(seams::ylm::ylmReal(4, d[0], d[1], d[2], re, im));
    for (int m = 0; m < 9; m++) {
      REQUIRE_THAT(re[m], Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].real(), 1e-12));
      REQUIRE_THAT(im[m], Catch::Matchers::WithinAbs(host[static_cast<std::size_t>(m)].imag(), 1e-12));
    }
  }
}

TEST_CASE("nucleus q6 borrows the full graph only for the same species", "[ql][solid]") {
  auto cloud = liquidBox(319, 927);
  for (const bool tilted : {false, true}) {
    if (tilted) {
      cloud.box = {20.0, 20.0, 20.0, 3.0, -1.0, 1.5};
    }
    for (const bool mixed : {false, true}) {
      CAPTURE(tilted, mixed);
      for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
        cloud.pts[i].type = mixed && i % 5 == 0 ? 2 : 1;
      }
      std::vector<int> offsets, cols;
      REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 3.5, offsets, cols));
      const auto saved = cols;
      const auto ref = chill::steinhardtQlCutoff(cloud, 3.5, 6, 1, true);
      const auto got = chill::q6FromFullCsr(cloud, 3.5, 1, offsets, cols);
      REQUIRE(got.ql == ref.ql);
      REQUIRE(got.qlBar == ref.qlBar);
      REQUIRE(cols == saved);
    }
  }
}

TEST_CASE("paired local orders respect species and rebuild for a moved atom", "[ql][solid]") {
  auto cloud = liquidBox(253, 556);
  cloud.box = {20.0, 20.0, 20.0, -1.5, 2.5, 0.0};
  for (const bool mixed : {false, true}) {
    if (mixed) {
      for (std::size_t i = 0; i < cloud.pts.size(); i += 3) {
        cloud.pts[i].type = 2;
      }
    }
    for (int step = 0; step < 2; ++step) {
      CAPTURE(mixed, step);
      cloud.pts[1].x += 3.0;
      std::vector<double> q4, q6;
      REQUIRE(chill::localCutoffQ4Q6(cloud, 3.5, 1, q4, q6));
      REQUIRE(q4 == chill::steinhardtQlCutoff(cloud, 3.5, 4, 1, false).ql);
      REQUIRE(q6 == chill::steinhardtQlCutoff(cloud, 3.5, 6, 1, false).ql);
    }
  }
}

TEST_CASE("one cutoff list matches two q4 and q6 calls", "[ql][solid]") {
  auto check = [](const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                  bool average) {
    const auto q4 = chill::steinhardtQlCutoff(cloud, 3.5, 4, 1, average);
    const auto q6 = chill::steinhardtQlCutoff(cloud, 3.5, 6, 1, average);
    chill::SteinhardtQl a4;
    chill::SteinhardtQl a6;
    REQUIRE(chill::steinhardtQ4Q6Cutoff(cloud, 3.5, 1, average, a4, a6));
    REQUIRE(a4.ql == q4.ql);
    REQUIRE(a6.ql == q6.ql);
    REQUIRE(a4.qlBar == q4.qlBar);
    REQUIRE(a6.qlBar == q6.qlBar);
    chill::SteinhardtQl b4;
    chill::SteinhardtQl b6;
    REQUIRE(chill::steinhardtQ4Q6Cutoff(cloud, 3.5, 1, average, b4, b6));
    REQUIRE(b4.ql == q4.ql);
    REQUIRE(b6.ql == q6.ql);
  };
  check(iceIc(3), false);
  check(iceIc(3), true);
  molSys::PointCloud<molSys::Point<double>, double> liquid;
  liquid.box = {16.0, 16.0, 16.0};
  liquid.boxLow = {0.0, 0.0, 0.0};
  liquid.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 16.0);
  for (int i = 0; i < 180; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    liquid.idIndexMap[p.atomID] = liquid.nop;
    liquid.pts.push_back(p);
    ++liquid.nop;
  }
  check(liquid, true);
  check(liquid, false);
}

TEST_CASE("fused q4 q6 and q-bar match the cutoff Steinhardt", "[ql][chill]") {
  auto check = [](molSys::PointCloud<molSys::Point<double>, double> cloud) {
    auto labeled = cloud;
    const auto q4 = chill::steinhardtQlCutoff(cloud, 3.5, 4, 1, true);
    const auto q6 = chill::steinhardtQlCutoff(cloud, 3.5, 6, 1, true);
    REQUIRE(chill::chillPlusPublishedCutoff(labeled, 3.5, 1));
    std::vector<double> fq4, fq6, fq4bar, fq6bar;
    auto fused = cloud;
    REQUIRE(chill::q4q6ChillPlus(fused, 3.5, 1, fq4, fq6, fq4bar, fq6bar));
    REQUIRE(q4.ql == fq4);
    REQUIRE(q6.ql == fq6);
    REQUIRE(q4.qlBar == fq4bar);
    REQUIRE(q6.qlBar == fq6bar);
    // Neither does a call for the third order invariants change an order.
    for (const auto *order : {&q4, &q6}) {
      const auto whole =
          chill::steinhardtQlCutoff(cloud, 3.5, order == &q4 ? 4 : 6, 1, true, true);
      REQUIRE(whole.ql == order->ql);
      REQUIRE(whole.qlBar == order->qlBar);
      REQUIRE(whole.wl.size() == order->ql.size());
    }
    for (int i = 0; i < cloud.nop; i++) {
      REQUIRE(fused.pts[static_cast<std::size_t>(i)].iceType ==
              labeled.pts[static_cast<std::size_t>(i)].iceType);
    }
  };
  check(iceIc(2));
  molSys::PointCloud<molSys::Point<double>, double> liquid;
  liquid.box = {20.0, 20.0, 20.0};
  liquid.boxLow = {0.0, 0.0, 0.0};
  liquid.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 20.0);
  for (int i = 0; i < 70; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    liquid.idIndexMap[p.atomID] = liquid.nop;
    liquid.pts.push_back(p);
    ++liquid.nop;
  }
  check(liquid);
}

TEST_CASE("the fused call writes nothing for a frame without a cutoff list", "[ql][chill]") {
  auto cloud = iceIc(1);
  cloud.box[2] = 0.0;
  cloud.pts[3].iceType = molSys::atom_state_type::reHex;
  std::vector<double> q4{7.0}, q6, q4bar{3.0, 2.0}, q6bar;
  CHECK_FALSE(chill::q4q6ChillPlus(cloud, 3.5, 1, q4, q6, q4bar, q6bar));
  CHECK(q4 == std::vector<double>{7.0});
  CHECK(q6.empty());
  CHECK(q4bar == std::vector<double>{3.0, 2.0});
  CHECK(q6bar.empty());
  CHECK(cloud.pts[3].iceType == molSys::atom_state_type::reHex);
}

TEST_CASE("fused q6 on a triclinic cell matches the cutoff call", "[ql][chill]") {
  auto cloud = iceIc(4);
  const double side = cloud.box[0];
  const double xy = 1.2;
  const double xz = 0.4;
  const double yz = 0.3;
  const double xmin = std::min(std::min(0.0, xy), std::min(xz, xy + xz));
  const double xmax = std::max(std::max(0.0, xy), std::max(xz, xy + xz));
  const double ymin = std::min(0.0, yz);
  const double ymax = std::max(0.0, yz);
  for (auto &p : cloud.pts) {
    const double px = p.x;
    const double py = p.y;
    const double pz = p.z;
    p.x = px + (xy / side) * py + (xz / side) * pz;
    p.y = py + (yz / side) * pz;
  }
  cloud.box = {side + xmax - xmin, side + ymax - ymin, side, xy, xz, yz};
  auto labeled = cloud;
  const auto q6 = chill::steinhardtQlCutoff(cloud, 3.5, 6, 1, true);
  REQUIRE(chill::chillPlusPublishedCutoff(labeled, 3.5, 1));
  std::vector<double> fq4, fq6, fq4bar, fq6bar;
  auto fused = cloud;
  REQUIRE(chill::q4q6ChillPlus(fused, 3.5, 1, fq4, fq6, fq4bar, fq6bar));
  REQUIRE(q6.ql == fq6);
  REQUIRE(q6.qlBar == fq6bar);
  for (int i = 0; i < cloud.nop; i++) {
    REQUIRE(fused.pts[static_cast<std::size_t>(i)].iceType ==
            molSys::atom_state_type::cubic);
    REQUIRE(labeled.pts[static_cast<std::size_t>(i)].iceType ==
            molSys::atom_state_type::cubic);
  }
}

TEST_CASE("an order does not depend on the numbers that name the atoms", "[ql][solid]") {
  // A melted frame, so that the shells differ in size.
  auto cloud = iceIc(3);
  std::mt19937 rng(60101);
  std::uniform_real_distribution<double> shift(-0.5, 0.5);
  for (auto &p : cloud.pts) {
    p.x += shift(rng);
    p.y += shift(rng);
    p.z += shift(rng);
  }
  std::vector<int> offsets, cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 3.5, offsets, cols));
  // In turn, with gaps, too large for a table, and from below zero on.
  using Name = int (*)(int);
  const Name names[] = {[](int i) { return i + 1; }, [](int i) { return 3 * i + 7; },
                        [](int i) { return 2000000000 - i; }, [](int i) { return i - 20; }};
  for (const int l : {3, 4, 6}) {
    const auto expected = chill::steinhardtQlCutoff(cloud, 3.5, l, 1, true);
    for (const Name name : names) {
      INFO("l " << l << " first ID " << name(0));
      auto named = cloud;
      named.idIndexMap.clear();
      std::vector<std::vector<int>> rows(static_cast<std::size_t>(cloud.nop));
      for (int i = 0; i < cloud.nop; ++i) {
        const auto at = static_cast<std::size_t>(i);
        named.pts[at].atomID = name(i);
        named.idIndexMap[name(i)] = i;
        rows[at].push_back(name(i));
        for (int k = offsets[at]; k < offsets[at + 1]; ++k) {
          rows[at].push_back(name(cols[static_cast<std::size_t>(k)]));
        }
      }
      const auto found = chill::steinhardtQl(named, rows, l);
      CHECK(found.ql == expected.ql);
      CHECK(found.qlBar == expected.qlBar);
    }
  }
}

TEST_CASE("neighbour-list q3 stays with the one-bond value", "[ql][solid]") {
  // Ideal ice Ic is one tetrahedral shell. q3 is scale-free, so every
  // atom shares the one-bond value. The eight-bond batch is not used
  // for this degree.
  auto cloud = iceIc(2);
  const auto rows = nneigh::neighListO(3.5, cloud, 1);
  const auto q3 = chill::steinhardtQl(cloud, rows, 3);
  REQUIRE(q3.ql.size() == static_cast<std::size_t>(cloud.nop));
  for (double v : q3.ql) {
    REQUIRE(std::fabs(v - 0.74535599249993) < 1e-12);
  }
  const auto mutual = chill::steinhardtQlMutual(cloud, 4, 5.0, 1, 3);
  REQUIRE(maxAbs(q3.ql, mutual.ql) < 1e-12);
  REQUIRE(maxAbs(q3.qlBar, mutual.qlBar) < 1e-12);
}

TEST_CASE("local q4 and q6 do not need the averaged row", "[ql][solid]") {
  auto ice = iceIc(3);
  molSys::PointCloud<molSys::Point<double>, double> liquid;
  liquid.box = {18.0, 18.0, 18.0};
  liquid.boxLow = {0.0, 0.0, 0.0};
  liquid.currentFrame = 1;
  std::mt19937 rng(91001);
  std::uniform_real_distribution<double> u(0.0, 18.0);
  for (int i = 0; i < 400; i++) {
    molSys::Point<double> p;
    p.x = u(rng);
    p.y = u(rng);
    p.z = u(rng);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    liquid.pts.push_back(p);
  }
  liquid.nop = static_cast<int>(liquid.pts.size());
  for (const auto *cloud : {&ice, &liquid}) {
    for (int order : {4, 6}) {
      const auto full = chill::steinhardtQlCutoff(*cloud, 3.5, order, 1, true);
      const auto local = chill::steinhardtQlCutoff(*cloud, 3.5, order, 1, false);
      REQUIRE(full.ql == local.ql);
    }
  }
}
