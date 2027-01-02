//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include "rewritten_cell.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <neighbours.hpp>
#include <nucleation_pathway.hpp>
#include <q6_summary.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

Cloud diamond(int nrep) {
  const double oo = 2.75;
  const double a = oo * 4.0 / std::sqrt(3.0);
  const double basis[2][3] = {{0, 0, 0}, {0.25, 0.25, 0.25}};
  const double fcc[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
  Cloud cloud;
  cloud.box = {nrep * a, nrep * a, nrep * a};
  cloud.boxLow = {0, 0, 0};
  for (int i = 0; i < nrep; ++i) {
    for (int j = 0; j < nrep; ++j) {
      for (int k = 0; k < nrep; ++k) {
        for (const auto &shift : fcc) {
          for (const auto &site : basis) {
            molSys::Point<double> p;
            p.x = (i + shift[0] + site[0]) * a;
            p.y = (j + shift[1] + site[1]) * a;
            p.z = (k + shift[2] + site[2]) * a;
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
  return cloud;
}

Cloud dilute(int n) {
  Cloud cloud;
  cloud.box = {80, 80, 80};
  cloud.boxLow = {0, 0, 0};
  for (int i = 0; i < n; ++i) {
    molSys::Point<double> p;
    p.x = 3.0 * i;
    p.y = 1.0 * ((i * 5) % 17);
    p.z = 2.0 * ((i * 3) % 19);
    p.type = 1;
    p.atomID = i + 1;
    p.molID = p.atomID;
    cloud.idIndexMap[p.atomID] = cloud.nop;
    cloud.pts.push_back(p);
    cloud.nop += 1;
  }
  return cloud;
}

} // namespace

TEST_CASE("stack fraction is cubic over cubic plus hexagonal", "[nucleation]") {
  REQUIRE_THAT(nucleation::stackFraction(3, 1),
               Catch::Matchers::WithinAbs(0.75, 1e-12));
  REQUIRE(std::isnan(nucleation::stackFraction(0, 0)));
}

TEST_CASE("final ascent stops at the last point before the strict climb",
          "[nucleation]") {
  const nucleation::Ascent climb = nucleation::finalAscent({10, 10, 10, 50});
  REQUIRE(climb.climbed);
  REQUIRE(climb.index == 2);
  REQUIRE(climb.maxIndex == 3);
  REQUIRE_THAT(climb.baseline, Catch::Matchers::WithinAbs(10, 1e-12));
  REQUIRE_THAT(climb.maximum, Catch::Matchers::WithinAbs(50, 1e-12));

  const nucleation::Ascent dipped = nucleation::finalAscent({5, 8, 3, 4, 9});
  REQUIRE(dipped.index == 2);
  REQUIRE(dipped.maxIndex == 4);
  REQUIRE_THAT(dipped.baseline, Catch::Matchers::WithinAbs(3, 1e-12));

  const nucleation::Ascent flat = nucleation::finalAscent({4, 4, 4});
  REQUIRE_FALSE(flat.climbed);
  REQUIRE(flat.index == 0);
}

TEST_CASE("each label takes its grow basin from its own climb", "[nucleation]") {
  const nucleation::GrowBasin core = nucleation::growBasin({2, 2, 8});
  const nucleation::GrowBasin extended = nucleation::growBasin({20, 15, 40});
  const nucleation::GrowBasin flat = nucleation::growBasin({4, 4, 4});
  REQUIRE(core.occupied);
  REQUIRE(extended.occupied);
  REQUIRE_FALSE(flat.occupied);
  REQUIRE(core.index == 1);
  REQUIRE(extended.index == 1);
  REQUIRE_THAT(core.barrier, Catch::Matchers::WithinAbs(2, 1e-12));
  REQUIRE_THAT(extended.barrier, Catch::Matchers::WithinAbs(15, 1e-12));
  REQUIRE(core.barrier != extended.barrier);
}

TEST_CASE("a committor is the grow basin and is not cut at 2N", "[nucleation]") {
  const nucleation::CommittorCall grown = nucleation::committorOf({2, 2, 8, 40}, 100);
  REQUIRE(grown.fate == nucleation::CommittorFate::committed);
  REQUIRE_FALSE(grown.cutAtTwiceN);
  REQUIRE_THAT(grown.basin.barrier, Catch::Matchers::WithinAbs(2, 1e-12));
  REQUIRE(grown.basin.barrier != 200);

  const nucleation::CommittorCall past =
      nucleation::committorOf({10, 20, 100, 250, 400}, 100);
  REQUIRE(past.fate == nucleation::CommittorFate::committed);
  REQUIRE_FALSE(past.cutAtTwiceN);
  REQUIRE(past.basin.barrier < 200);
  REQUIRE(past.basin.barrier != 200);

  const nucleation::CommittorCall cut =
      nucleation::committorOf({10, 40, 80, 200}, 100);
  REQUIRE(cut.fate == nucleation::CommittorFate::truncated);
  REQUIRE(cut.cutAtTwiceN);

  const nucleation::CommittorCall flat = nucleation::committorOf({4, 4, 4}, 100);
  REQUIRE(flat.fate == nucleation::CommittorFate::uncommitted);
  REQUIRE_FALSE(flat.basin.occupied);

  const nucleation::CommittorCall melted = nucleation::committorOf({0, 1, 0}, 64);
  REQUIRE(melted.basin.occupied);
  REQUIRE(melted.fate == nucleation::CommittorFate::uncommitted);
}

TEST_CASE("ring fraction leads ice by the constructed lag", "[nucleation]") {
  // The ring differences are the ice differences shifted three samples earlier.
  std::vector<double> rings = {0.20, 0.20, 0.25, 0.45, 0.55, 0.57, 0.57,
                               0.57, 0.57, 0.57, 0.57, 0.57};
  std::vector<double> ice = {0.10, 0.10, 0.10, 0.10, 0.10, 0.15, 0.35,
                             0.45, 0.47, 0.47, 0.47, 0.47};
  const nucleation::Lead lead = nucleation::ringLead(rings, ice);
  REQUIRE(lead.ok);
  REQUIRE(lead.ascentFrames == 3);
  REQUIRE(lead.halfFrames == 3);
  REQUIRE(lead.corrLag == 3);
  REQUIRE(lead.corr > 0.9);
}

TEST_CASE("tiny changes of the order fractions preserve the lag and correlation", "[nucleation]") {
  const double step = 0x1p-400;
  const auto lead = nucleation::ringLead(
      {0, 0, step, 3 * step, 7 * step, 8 * step, 8 * step, 8 * step, 8 * step},
      {0, 0, 0, step, 3 * step, 7 * step, 8 * step, 8 * step, 8 * step});
  REQUIRE(lead.ok);
  REQUIRE(lead.corrLag == 1);
  REQUIRE_THAT(lead.corr, Catch::Matchers::WithinAbs(1.0, 1e-15));
}

TEST_CASE("lagged fractions can use independent units below the square root of a subnormal",
          "[nucleation]") {
  const double step = 0x1p-900;
  const auto lead = nucleation::ringLead(
      {0, 0, step, 3 * step, 7 * step, 8 * step, 8 * step, 8 * step, 8 * step},
      {0, 0, 0, 0.125, 0.375, 0.875, 1, 1, 1});
  REQUIRE(lead.ok);
  REQUIRE(lead.corrLag == 1);
  REQUIRE_THAT(lead.corr, Catch::Matchers::WithinAbs(1.0, 1e-15));
}

TEST_CASE("half rise is the first sample past half the gain", "[nucleation]") {
  const nucleation::HalfRise rise = nucleation::halfRise({0, 0, 1, 2, 3, 4});
  REQUIRE(rise.ok);
  REQUIRE(rise.index == 3);
  REQUIRE_THAT(rise.level, Catch::Matchers::WithinAbs(2.0, 1e-12));
  const nucleation::HalfRise flat = nucleation::halfRise({3, 3, 2});
  REQUIRE_FALSE(flat.ok);
}

TEST_CASE("definition shift is the difference of onset size and frame",
          "[nucleation]") {
  const nucleation::Shift shift = nucleation::definitionShift(40, 12, 55, 14);
  REQUIRE(shift.dSize == 15);
  REQUIRE(shift.dFrame == 2);
}

TEST_CASE("q6-bar keeps small contributions and identifies sites before selection",
          "[nucleation]") {
  constexpr double small = 0x1p-54;
  std::vector<double> values{std::numeric_limits<double>::quiet_NaN(), 1.0,
                             std::numeric_limits<double>::infinity()};
  values.insert(values.end(), 15, small);
  std::vector<char> mask;
  double mean = -1, p50 = -1;
  int ice = -1;
  seams::rows::q6Summary(values, small, &mean, &p50, &ice, &mask);
  REQUIRE(mean == (1.0 + 15.0 * small) / 16);
  REQUIRE(p50 == small);
  REQUIRE(ice == 1);
  REQUIRE(mask.size() == 18);
  REQUIRE(mask[1] == 1);
  REQUIRE(std::count(mask.begin(), mask.end(), 0) == 17);

  values = {-std::numeric_limits<double>::infinity()};
  seams::rows::q6Summary(values, -1.0, &mean, &p50, &ice, &mask);
  REQUIRE(mean == 0.0);
  REQUIRE(p50 == 0.0);
  REQUIRE(ice == 0);
  REQUIRE(mask == std::vector<char>{0});
}

TEST_CASE("the q6 dot score of a perfect diamond is one", "[nucleation]") {
  auto crystal = diamond(2);
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(crystal, nullptr, nucleation::kQ6SolidCutoffA, offsets,
                               cols, false));
  REQUIRE(offsets.back() == 4 * 64);
  const auto score = nucleation::q6DotScore(crystal, offsets, cols);
  for (double s : score) {
    REQUIRE_THAT(s, Catch::Matchers::WithinAbs(1.0, 1e-9));
  }
}

TEST_CASE("the q6 dot score is the same in every cell of a lattice", "[nucleation]") {
  // Atoms pushed off the sites of a diamond have scores below one, each its own.
  auto crystal = diamond(2);
  for (int i = 0; i < crystal.nop; ++i) {
    auto &p = crystal.pts[static_cast<std::size_t>(i)];
    p.x += 0.12 * std::sin(1.7 * i);
    p.y += 0.12 * std::sin(2.3 * i + 1.0);
    p.z += 0.12 * std::sin(3.1 * i + 2.0);
  }
  const auto scores = [](const Cloud &cloud) {
    std::vector<int> offsets;
    std::vector<int> cols;
    REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, nucleation::kQ6SolidCutoffA, offsets, cols,
                                 false));
    REQUIRE(offsets.back() == 4 * 64);
    return nucleation::q6DotScore(cloud, offsets, cols);
  };
  const auto expected = scores(crystal);
  const auto [low, high] = std::minmax_element(expected.begin(), expected.end());
  REQUIRE(*high < 0.999);
  REQUIRE(*high - *low > 0.01);
  const auto compare = [&](const char *name, const dseams_test::CellRows &rows) {
    INFO(name);
    const auto found = scores(dseams_test::rewrittenCell(crystal, rows));
    REQUIRE(found.size() == expected.size());
    for (std::size_t i = 0; i < found.size(); ++i) {
      INFO("atom " << i);
      REQUIRE_THAT(found[i], Catch::Matchers::WithinAbs(expected[i], 1e-9));
    }
  };
  for (const auto &cell : dseams_test::kShearedCells) {
    compare(cell.name, cell.rows);
  }
  for (const auto &cell : dseams_test::kLeaningCells) {
    compare(cell.name, cell.rows);
  }
}

TEST_CASE("a periodic diamond is cubic ice under both CHILL+ rules",
          "[nucleation]") {
  auto crystal = diamond(2);
  const auto ice =
      nucleation::analyzeFrame(crystal, 3.5, 6, 1, nucleation::kQ6BarIceCut, 1);
  REQUIRE(ice.nop == 64);
  REQUIRE(ice.chillCubic == 64);
  REQUIRE(ice.ovitoCubic == 64);
  REQUIRE(ice.chillHex == 0);
  REQUIRE(ice.ringCount[6] > 0);
  REQUIRE(ice.symCubic == 64);
  REQUIRE(ice.nChillCore == 64);
  REQUIRE(ice.q6barMean > nucleation::kQ6BarIceCut);
  REQUIRE(ice.q6barIce == 64);
  REQUIRE(ice.nQ6Solid == 64);
  REQUIRE(ice.cQ6Solid == 64);
  REQUIRE_THAT(nucleation::stackFraction(ice.cChillCore, ice.hChillCore),
               Catch::Matchers::WithinAbs(1.0, 1e-12));

  auto gas = dilute(64);
  const auto bare =
      nucleation::analyzeFrame(gas, 3.5, 6, 1, nucleation::kQ6BarIceCut, 1);
  REQUIRE(bare.nQ6Solid == 0);
  REQUIRE(bare.q6barMean < ice.q6barMean);
  REQUIRE(bare.chillCubic < ice.chillCubic);
  REQUIRE(bare.symCubic < ice.symCubic);
}

TEST_CASE("q6DotScore of a bond next to the z axis is the same in a turned frame",
          "[nucleation]") {
  // A cyclic exchange of the axes is a rotation that keeps every coordinate
  // bit for bit, so the two frames hold the same atoms. The first bond is
  // 1e-8 rad off the z axis in one frame and off the x axis in the other. An
  // error in its polar angle changes the angle to the second bond.
  const std::array<std::array<double, 3>, 3> atoms{
      {{10.0, 10.0, 10.0}, {10.0 + 2.0e-8, 10.0, 12.0}, {11.1, 11.3, 9.1}}};
  const std::vector<int> offsets = {0, 2, 3, 4};
  const std::vector<int> cols = {1, 2, 0, 0};
  const auto score = [&](std::size_t shift) {
    Cloud cloud;
    cloud.box = {20.0, 20.0, 20.0};
    cloud.boxLow = {0.0, 0.0, 0.0};
    for (const auto &at : atoms) {
      molSys::Point<double> p;
      p.type = 1;
      p.atomID = cloud.nop + 1;
      p.molID = p.atomID;
      p.x = at[shift % 3];
      p.y = at[(shift + 1) % 3];
      p.z = at[(shift + 2) % 3];
      cloud.idIndexMap[p.atomID] = cloud.nop++;
      cloud.pts.push_back(p);
    }
    return nucleation::q6DotScore(cloud, offsets, cols);
  };
  const auto atPole = score(0);
  const auto offPole = score(2);
  REQUIRE(atPole.size() == 3);
  REQUIRE(offPole.size() == 3);
  for (std::size_t i = 0; i < atPole.size(); ++i) {
    INFO("atom " << i << ": " << atPole[i] << " and " << offPole[i]);
    REQUIRE_THAT(atPole[i], Catch::Matchers::WithinAbs(offPole[i], 1e-13));
  }
}
