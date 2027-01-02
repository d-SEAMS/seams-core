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

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <brine_front.hpp>

#include "rewritten_cell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Catch::Matchers::WithinAbs;

Cloud emptyCloud(double lx, double ly, double lz) {
  Cloud cloud;
  cloud.box = {lx, ly, lz};
  cloud.boxLow = {0, 0, 0};
  return cloud;
}

int addPoint(Cloud &cloud, double x, double y, double z, int type) {
  molSys::Point<double> point;
  point.x = x;
  point.y = y;
  point.z = z;
  point.type = type;
  point.atomID = static_cast<int>(cloud.pts.size()) + 1;
  point.molID = point.atomID;
  cloud.pts.push_back(point);
  cloud.nop = static_cast<int>(cloud.pts.size());
  return cloud.nop - 1;
}

} // namespace

TEST_CASE("front crossings and the rejection coefficient on a labeled slab", "[brine]") {
  auto cloud = emptyCloud(10, 10, 10);
  std::vector<bool> ice;
  std::vector<int> waters;
  std::vector<int> ions;
  for (int i = 0; i < 10; ++i) {
    const int index = addPoint(cloud, 5, 5, i + 0.5, 1);
    waters.push_back(index);
    ice.push_back(i >= 2 && i <= 5);
  }
  ions.push_back(addPoint(cloud, 5, 5, 8.5, 3));
  ions.push_back(addPoint(cloud, 5, 5, 4.5, 3));
  ice.push_back(false);
  ice.push_back(false);

  const auto profile = site::concentrationProfile(cloud, ice, waters, ions, 10, 2, 2);
  REQUIRE(profile.bins.size() == 10);
  REQUIRE(profile.bins[2].iceFraction == 1);
  REQUIRE(profile.bins[8].iceFraction == 0);
  REQUIRE(profile.bins[4].nIon == 1);
  REQUIRE(profile.bins[8].nIon == 1);

  const auto fronts = site::locateFronts(profile, 0.5);
  REQUIRE(fronts.found);
  REQUIRE_FALSE(fronts.wrapped);
  REQUIRE_THAT(fronts.zEnter, WithinAbs(2.0, 1e-9));
  REQUIRE_THAT(fronts.zExit, WithinAbs(6.0, 1e-9));
  REQUIRE_THAT(fronts.thickness, WithinAbs(4.0, 1e-9));

  const auto rejection = site::rejectionCoefficient(profile);
  REQUIRE(rejection.defined);
  REQUIRE(rejection.nIceIon == 1);
  REQUIRE(rejection.nLiquidIon == 1);
  REQUIRE(rejection.nIceWater == 4);
  REQUIRE(rejection.nLiquidWater == 6);
  REQUIRE_THAT(rejection.k, WithinAbs(1.5, 1e-9));
}

TEST_CASE("empty bins between crystal planes stay inside one slab", "[brine]") {
  auto cloud = emptyCloud(10, 10, 10);
  std::vector<bool> ice;
  std::vector<int> waters;
  for (int bin : {0, 2, 4, 7, 8}) {
    waters.push_back(addPoint(cloud, 1, 1, bin + 0.5, 1));
    ice.push_back(bin <= 4);
  }
  const auto profile = site::concentrationProfile(cloud, ice, waters, {}, 10, 2, 2);
  const auto fronts = site::locateFronts(profile, 0.5);
  REQUIRE(fronts.found);
  REQUIRE_FALSE(fronts.wrapped);
  REQUIRE_THAT(fronts.zEnter, WithinAbs(9.5, 1e-9));
  REQUIRE_THAT(fronts.zExit, WithinAbs(6.0, 1e-9));
  REQUIRE_THAT(fronts.thickness, WithinAbs(6.5, 1e-9));
}

TEST_CASE("an ice slab that crosses the periodic boundary is one slab", "[brine]") {
  auto cloud = emptyCloud(10, 10, 10);
  std::vector<bool> ice;
  std::vector<int> waters;
  for (int i = 0; i < 10; ++i) {
    waters.push_back(addPoint(cloud, 1, 1, i + 0.5, 1));
    ice.push_back(i <= 1 || i >= 8);
  }
  const auto profile = site::concentrationProfile(cloud, ice, waters, {}, 10, 2, 2);
  const auto fronts = site::locateFronts(profile, 0.5);
  REQUIRE(fronts.found);
  REQUIRE(fronts.wrapped);
  REQUIRE_THAT(fronts.zEnter, WithinAbs(8.0, 1e-9));
  REQUIRE_THAT(fronts.zExit, WithinAbs(2.0, 1e-9));
  REQUIRE_THAT(fronts.thickness, WithinAbs(4.0, 1e-9));
}

TEST_CASE("ordinary least squares reports the slope and its standard error", "[brine]") {
  const auto exact = site::linearFit({0, 1, 2, 3}, {0, 2, 4, 6});
  REQUIRE(exact.n == 4);
  REQUIRE_THAT(exact.slope, WithinAbs(2.0, 1e-12));
  REQUIRE_THAT(exact.intercept, WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(exact.slopeStdErr, WithinAbs(0.0, 1e-12));

  const auto noisy = site::linearFit({0, 1, 2}, {0, 0, 1});
  REQUIRE_THAT(noisy.slope, WithinAbs(0.5, 1e-12));
  REQUIRE_THAT(noisy.slopeStdErr, WithinAbs(1.0 / std::sqrt(12.0), 1e-12));
}

TEST_CASE("front velocity and its error are independent of the time origin", "[brine]") {
  const double t = 0x1p52;
  const auto fit = site::linearFit({t, t + 1, t + 2, t + 3}, {0, 2, 4, 6});
  REQUIRE(fit.slope == 2.0);
  REQUIRE(fit.intercept == -2 * t);
  REQUIRE(fit.slopeStdErr == 0.0);
  const auto noisy = site::linearFit({t, t + 1, t + 2}, {0, 0, 1});
  REQUIRE(noisy.slope == 0.5);
  REQUIRE_THAT(noisy.slopeStdErr, WithinAbs(1.0 / std::sqrt(12.0), 1e-15));
}

TEST_CASE("front fits keep the units of the intercept and standard error", "[brine]") {
  for (const double unit : {0x1p-900, 0x1p900}) {
    CAPTURE(unit);
    const auto fit = site::linearFit({-unit, 0, unit}, {-unit, unit, 3 * unit});
    REQUIRE(fit.slope == 2.0);
    REQUIRE(fit.intercept == unit);
    REQUIRE(fit.slopeStdErr == 0.0);
    const auto noisy = site::linearFit({0, unit, 2 * unit}, {0, 0, 1});
    REQUIRE(noisy.slope * unit == 0.5);
    REQUIRE_THAT(noisy.slopeStdErr * unit, WithinAbs(1.0 / std::sqrt(12.0), 1e-15));
    REQUIRE(site::linearFit({1, 1, 1}, {-unit, unit, 3 * unit}).intercept == unit);
  }
  const double edge = 0x1.8p1023;
  const auto fit = site::linearFit({-edge, 0, edge}, {edge, 0, -edge});
  REQUIRE(fit.slope == -1.0);
  REQUIRE(fit.intercept == 0.0);
  REQUIRE(fit.slopeStdErr == 0.0);
}

TEST_CASE("front fits retain a finite error when its square is out of range", "[brine]") {
  for (double tick : {0x1p-350, 0x1p350}) {
    CAPTURE(tick);
    const double unit = 1.0 / tick;
    const auto fit = site::linearFit({0, tick, 2 * tick}, {0, 0, unit});
    REQUIRE(fit.slope * tick / unit == 0.5);
    REQUIRE_THAT(fit.slopeStdErr * tick / unit, WithinAbs(1.0 / std::sqrt(12.0), 1e-15));
  }
}

TEST_CASE("front fits keep zero covariance when the mean lies between samples", "[brine]") {
  for (double t : {0.0, 0x1p52}) {
    CAPTURE(t);
    // The two outer pairs contribute -2 and +2 to the centred cross product.
    const auto fit = site::linearFit({t, t + 1, t + 2, t + 3, t + 4},
                                     {t + 129, t + 127, t + 129, t + 129, t + 128});
    REQUIRE(fit.slope == 0.0);
    REQUIRE(fit.intercept == t + 128.4);
    REQUIRE_THAT(fit.slopeStdErr, WithinAbs(std::sqrt(3.2 / 30.0), 1e-15));
    const auto uneven = site::linearFit({t, t + 1, t + 2, t + 3, t + 7},
                                        {t, t + 2, t + 2, t, t + 1});
    REQUIRE(uneven.slope == 0.0);
    REQUIRE(uneven.intercept == t + 1.0);
  }
}

TEST_CASE("a liquid cluster inside the ice is a brine pocket and holds its ion", "[brine]") {
  auto cloud = emptyCloud(20, 10, 20);
  std::vector<bool> ice;
  std::vector<int> waters;
  for (int i = 0; i < 5; ++i) {
    waters.push_back(addPoint(cloud, i, 0, 0, 1));
    ice.push_back(false);
  }
  for (int i = 0; i < 3; ++i) {
    waters.push_back(addPoint(cloud, i, 0, 8, 1));
    ice.push_back(false);
  }
  waters.push_back(addPoint(cloud, 10, 0, 15, 1));
  ice.push_back(true);
  const int ion = addPoint(cloud, 0.2, 0, 8, 3);
  ice.push_back(false);
  const auto census = site::brinePockets(cloud, ice, waters, {ion}, 1.5);
  REQUIRE(census.reservoirWaters == 5);
  REQUIRE(census.nPockets == 1);
  REQUIRE(census.sizes == std::vector<int>{3});
  REQUIRE(census.pockets[0].nIons == 1);
}

TEST_CASE("reservoir ties and pocket order follow the first water in each group", "[brine]") {
  auto cloud = emptyCloud(40, 20, 20);
  std::vector<int> waters;
  for (const int x : {0, 10, 11, 12, 3, 2, 1, 13, 19, 31}) {
    waters.push_back(addPoint(cloud, x, 0, 0, 1));
  }
  const std::vector<int> ions{addPoint(cloud, 10.5, 0, 0, 3),
                              addPoint(cloud, 19.5, 0, 0, 3),
                              addPoint(cloud, 2.5, 0, 0, 3)};
  std::vector<bool> ice(cloud.pts.size(), false);
  ice[9] = true;
  // Group {0,4,5,6} wins by first water, even when two of its pairs
  // merge at a later slot. Contacts exactly at the cutoff count here.
  const auto census = site::brinePockets(cloud, ice, waters, ions, 1.0);
  REQUIRE(census.reservoirWaters == 4);
  REQUIRE(census.pockets.size() == 2);
  REQUIRE(census.pockets[0].waters == std::vector<int>{1, 2, 3, 7});
  REQUIRE(census.pockets[1].waters == std::vector<int>{8});
  REQUIRE(census.pockets[0].nIons == 1);
  REQUIRE(census.pockets[1].nIons == 1);
}

TEST_CASE("an atom listed twice or as water and ion keeps its pocket", "[brine]") {
  auto cloud = emptyCloud(20, 10, 20);
  std::vector<int> waters;
  for (int i = 0; i < 5; ++i) {
    waters.push_back(addPoint(cloud, i, 0, 0, 1));
  }
  // A pair of liquid waters, the second one listed twice, and a single one.
  for (const double x : {0.0, 1.0, 12.0}) {
    waters.push_back(addPoint(cloud, x, 0, 8, 1));
  }
  waters.insert(waters.begin() + 6, waters[6]);
  const int single = waters.back();
  waters.push_back(addPoint(cloud, 10, 0, 15, 1));
  std::vector<bool> ice(cloud.pts.size(), false);
  ice.back() = true;
  const auto census = site::brinePockets(cloud, ice, waters, {single}, 1.5);
  REQUIRE(census.reservoirWaters == 5);
  REQUIRE(census.sizes == std::vector<int>{1, 3});
  REQUIRE(census.pockets[0].nIons == 0);
  REQUIRE(census.pockets[1].waters == std::vector<int>{single});
  REQUIRE(census.pockets[1].nIons == 1);
}

TEST_CASE("an all-liquid frame has no brine pockets", "[brine]") {
  auto cloud = emptyCloud(30, 30, 30);
  std::vector<int> waters;
  for (int i = 0; i < 3; ++i) {
    waters.push_back(addPoint(cloud, 4.0 * i, 0, 0, 1));
  }
  const auto census = site::brinePockets(cloud, {false, false, false}, waters,
                                         {}, 1.5);
  REQUIRE(census.nPockets == 0);
  REQUIRE(census.reservoirWaters == 3);
  const int ion = addPoint(cloud, 20.0, 0, 0, 3);
  const auto withFlaggedIon = site::brinePockets(
      cloud, {false, false, false, true}, waters, {ion}, 1.5);
  REQUIRE(withFlaggedIon.nPockets == 0);
  REQUIRE(withFlaggedIon.reservoirWaters == 3);
}

TEST_CASE("the front layer keeps its hexagon and counts the missing neighbours", "[brine]") {
  auto cloud = emptyCloud(20, 20, 20);
  std::vector<int> waters;
  constexpr double kPi = 3.14159265358979323846;
  for (int i = 0; i < 6; ++i) {
    const double angle = i * kPi / 3.0;
    waters.push_back(addPoint(cloud, 10 + std::cos(angle), 10 + std::sin(angle), 5, 1));
  }
  site::FrontPair fronts;
  fronts.found = true;
  fronts.zEnter = 5;
  fronts.zExit = 15;
  const auto layer = site::frontLayer(cloud, waters, fronts, 1.0, 1.2, 6, 2);
  REQUIRE(layer.waters.size() == 6);
  REQUIRE(layer.nDefect == 6);
  REQUIRE(layer.nFour == 0);
  REQUIRE(layer.ringCensus[6] == 1);
}

TEST_CASE("without a cell pockets and front waters have no periodic image", "[brine]") {
  auto cloud = emptyCloud(10, 10, 10);
  std::vector<int> waters;
  for (const double x : {0.5, 9.5}) {
    waters.push_back(addPoint(cloud, x, 1, 1, 1));
  }
  for (const double x : {4.0, 5.0, 6.0}) {
    waters.push_back(addPoint(cloud, x, 5, 5, 1));
  }
  waters.push_back(addPoint(cloud, 5, 8, 8, 1));
  const int ion = addPoint(cloud, 9.5, 2, 1, 3);
  const std::vector<bool> ice = {false, false, false, false, false, true, false};
  site::FrontPair fronts;
  fronts.found = true;
  fronts.zEnter = fronts.zExit = 5;
  // The first two waters are one apart through the boundary along x.
  const std::vector<std::vector<double>> boxes = {{10, 10, 10}, {10, 10, 0}, {0, 10, 10}, {}};
  for (std::size_t b = 0; b < boxes.size(); ++b) {
    INFO("box " << b);
    cloud.box = boxes[b];
    cloud.boxLow.assign(cloud.box.size(), 0.0);
    const auto census = site::brinePockets(cloud, ice, waters, {ion}, 1.5);
    CHECK(census.reservoirWaters == 3);
    CHECK(census.sizes == (b < 2 ? std::vector<int>{2} : std::vector<int>{1, 1}));
    int held = 0;
    for (const auto &pocket : census.pockets) {
      held += pocket.nIons;
    }
    CHECK(held == 1);
    const auto layer = site::frontLayer(cloud, waters, fronts, 1.0, 1.2, 6, 2);
    CHECK(layer.waters == std::vector<int>{2, 3, 4});
    CHECK(layer.coordination == std::vector<int>{0, 2, 1, 0, 0, 0, 0});
  }
}

TEST_CASE("two waters near each other through a leaning edge are one pocket", "[brine]") {
  // Three edges of 10, y leaning by a whole one: the bounds are 20 apart in x.
  auto cloud = emptyCloud(20, 10, 10);
  cloud.box = {20, 10, 10, 10, 0, 0};
  std::vector<int> waters;
  for (const double x : {0.5, 9.5}) {
    waters.push_back(addPoint(cloud, x, 1, 1, 1));
  }
  for (const double x : {6.0, 7.0, 8.0}) {
    waters.push_back(addPoint(cloud, x, 5, 5, 1));
  }
  waters.push_back(addPoint(cloud, 8, 8, 8, 1));
  const int ion = addPoint(cloud, 10.2, 1, 1, 3);
  const auto census = site::brinePockets(cloud, {false, false, false, false, false, true, false},
                                         waters, {ion}, 1.5);
  CHECK(census.reservoirWaters == 3);
  REQUIRE(census.sizes == std::vector<int>{2});
  CHECK(census.pockets[0].waters == std::vector<int>{0, 1});
  CHECK(census.pockets[0].nIons == 1);
}

TEST_CASE("the front of a frame is the same in every cell it is written in", "[brine]") {
  // Waters and ions at random places, four of five waters frozen between two
  // planes across z.
  auto upright = emptyCloud(12, 14, 40);
  std::mt19937 engine(2026);
  const auto unit = [&engine] { return engine() * 0x1p-32; };
  std::vector<bool> ice;
  std::vector<int> waters;
  std::vector<int> ions;
  for (int i = 0; i < 270; ++i) {
    const double x = 12 * unit();
    const double y = 14 * unit();
    const double z = 40 * unit();
    const bool salt = i % 27 == 0;
    (salt ? ions : waters).push_back(addPoint(upright, x, y, z, salt ? 3 : 1));
    ice.push_back(!salt && z > 11 && z < 25 && i % 5 != 0);
  }
  site::FrontOptions options;
  options.axis = 2;
  options.shellCutoff = 2.2;
  options.layerHalfWidth = 2;
  const auto expected = site::analyseFront(upright, ice, waters, ions, options);
  REQUIRE(expected.fronts.found);
  REQUIRE(expected.fronts.thickness > 10);
  REQUIRE(expected.pockets.nPockets > 5);
  REQUIRE(expected.pockets.sizes.back() > 1);
  REQUIRE(expected.layer.waters.size() > 20);
  REQUIRE(expected.layer.coordination[3] > 0);

  for (const auto &cell : dseams_test::kLeaningCells) {
    INFO(cell.name);
    const auto cloud = dseams_test::rewrittenCell(upright, cell.rows);
    options.axis = cell.axis;
    const auto found = site::analyseFront(cloud, ice, waters, ions, options);
    CHECK_THAT(found.profile.zOrigin, WithinAbs(0, 1e-9));
    CHECK_THAT(found.profile.length, WithinAbs(40, 1e-9));
    REQUIRE(found.profile.bins.size() == expected.profile.bins.size());
    for (std::size_t b = 0; b < expected.profile.bins.size(); ++b) {
      INFO("bin " << b);
      CHECK_THAT(found.profile.bins[b].zMid, WithinAbs(expected.profile.bins[b].zMid, 1e-9));
      CHECK(found.profile.bins[b].nWater == expected.profile.bins[b].nWater);
      CHECK(found.profile.bins[b].nIceWater == expected.profile.bins[b].nIceWater);
      CHECK(found.profile.bins[b].nIon == expected.profile.bins[b].nIon);
    }
    CHECK(found.fronts.found);
    CHECK_THAT(found.fronts.zEnter, WithinAbs(expected.fronts.zEnter, 1e-9));
    CHECK_THAT(found.fronts.zExit, WithinAbs(expected.fronts.zExit, 1e-9));
    CHECK_THAT(found.fronts.thickness, WithinAbs(expected.fronts.thickness, 1e-9));

    CHECK(found.pockets.reservoirWaters == expected.pockets.reservoirWaters);
    CHECK(found.pockets.sizes == expected.pockets.sizes);
    REQUIRE(found.pockets.pockets.size() == expected.pockets.pockets.size());
    for (std::size_t p = 0; p < expected.pockets.pockets.size(); ++p) {
      INFO("pocket " << p);
      CHECK(found.pockets.pockets[p].waters == expected.pockets.pockets[p].waters);
      CHECK(found.pockets.pockets[p].nIons == expected.pockets.pockets[p].nIons);
    }
    CHECK(found.layer.waters == expected.layer.waters);
    CHECK(found.layer.coordination == expected.layer.coordination);
    CHECK(found.layer.ringCensus == expected.layer.ringCensus);
  }
}

TEST_CASE("moving into ice is a trapping event", "[brine]") {
  site::IonEnvironment before;
  site::IonEnvironment after;
  before.state = {site::IonState::liquid, site::IonState::front, site::IonState::ice};
  after.state = {site::IonState::ice, site::IonState::liquid, site::IonState::ice};
  const auto events = site::trappingTransitions(before, after);
  REQUIRE(events.size() == 2);
  REQUIRE(events[0].ion == 0);
  REQUIRE(events[0].from == site::IonState::liquid);
  REQUIRE(events[0].to == site::IonState::ice);
  REQUIRE(events[1].to == site::IonState::liquid);
}
