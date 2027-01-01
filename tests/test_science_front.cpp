//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//-----------------------------------------------------------------------------------

#include "rewritten_cell.hpp"

#include <chill_plus_scheme.hpp>
#include <neighbours.hpp>
#include <percentile.hpp>
#include <science_front.hpp>
#include <seams_input.hpp>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

using Catch::Approx;

TEST_CASE("a block of ice has thickness four and two fronts", "[science]") {
  const std::vector<double> mid = {0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5};
  const std::vector<double> phi = {0, 0, 0, 1, 1, 1, 1, 0, 0, 0};
  const auto fit = science::fitSolidFraction(phi, mid, 10.0);
  REQUIRE(fit.defined);
  REQUIRE(fit.thickness == Approx(4.0));
  REQUIRE(fit.fronts.size() == 2);
  REQUIRE(fit.fronts[0].position == Approx(3.0));
  REQUIRE(fit.fronts[1].position == Approx(7.0));
  REQUIRE(fit.fronts[0].width == Approx(0.8));
  REQUIRE(fit.fronts[1].width == Approx(0.8));
}

TEST_CASE("a flat profile has no front", "[science]") {
  const std::vector<double> mid = {0.5, 1.5, 2.5};
  const std::vector<double> phi = {0.2, 0.2, 0.2};
  const auto fit = science::fitSolidFraction(phi, mid, 3.0);
  REQUIRE_FALSE(fit.defined);
  REQUIRE(fit.fronts.empty());
}

TEST_CASE("points on a line keep the slope under the bootstrap", "[science]") {
  const std::vector<double> x = {0, 1, 2, 3, 4, 5};
  const std::vector<double> y = {1, 3, 5, 7, 9, 11};
  const auto slope = science::bootstrapSlope(x, y, 400, 11);
  REQUIRE(slope.slope == Approx(2.0));
  REQUIRE(slope.lo == Approx(2.0));
  REQUIRE(slope.hi == Approx(2.0));
  REQUIRE(science::bootstrapSlope({}, {}, 10, 1).n == 0);
}

TEST_CASE("a translated time axis preserves the point slope and every bootstrap draw",
          "[science]") {
  const double t = 0x1p52;
  const auto shifted = science::bootstrapSlope({t, t + 1, t + 2, t + 3}, {-1, 1, 3, 5}, 2000, 27011);
  REQUIRE(shifted.n == 4);
  REQUIRE(shifted.slope == 2.0);
  REQUIRE(shifted.lo == 2.0);
  REQUIRE(shifted.hi == 2.0);
}

TEST_CASE("a change of units rescales the whole slope interval", "[science]") {
  for (const double unit : {0x1p-900, 0x1p900}) {
    CAPTURE(unit);
    const auto rate = science::bootstrapSlope({0, unit, 2 * unit}, {0, 2, 4}, 400, 11);
    REQUIRE(rate.slope * unit == Approx(2.0));
    REQUIRE(rate.lo * unit == Approx(2.0));
    REQUIRE(rate.hi * unit == Approx(2.0));
    const auto extent = science::bootstrapSlope({0, 1, 2}, {0, unit, 2 * unit}, 400, 11);
    REQUIRE(extent.slope / unit == Approx(1.0));
    REQUIRE(extent.lo / unit == Approx(1.0));
    REQUIRE(extent.hi / unit == Approx(1.0));
  }
}

TEST_CASE("every bootstrap index is the seeded remainder", "[science][interval]") {
  for (const std::size_t n : {1u, 2u, 3u, 5u, 31u, 32u, 33u, 1009u, 2147483647u}) {
    for (const std::uint64_t seed : {0ULL, 23ULL, 0xffffffffffffffffULL}) {
      CAPTURE(n, seed);
      seams::rows::MeanDraws mean(seed, n);
      seams::rows::SlopeDraws slope(seed, n);
      std::uint64_t m = seed == 0 ? 1 : seed;
      std::uint64_t s = m;
      for (int i = 0; i < 1024; ++i) {
        m ^= m << 13;
        m ^= m >> 7;
        m ^= m << 17;
        s ^= s << 7;
        s ^= s >> 9;
        s ^= s << 8;
        REQUIRE(mean() == m % n);
        REQUIRE(slope() == s % n);
      }
    }
  }
}

TEST_CASE("the slope interval uses the seeded draws with nonzero spread", "[science]") {
  const std::vector<double> x{0, 1, 1, 3, 4};
  const std::vector<double> y{3, 7, 2, 1, 9};
  std::uint64_t state = 1;
  std::vector<double> slopes;
  for (int draw = 0; draw < 233; ++draw) {
    double sx = 0, sy = 0, xx = 0, xy = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
      state ^= state << 7;
      state ^= state >> 9;
      state ^= state << 8;
      const auto pick = state % x.size();
      sx += x[pick];
      sy += y[pick];
      xx += x[pick] * x[pick];
      xy += x[pick] * y[pick];
    }
    if (5 * xx > sx * sx) {
      slopes.push_back((5 * xy - sx * sy) / (5 * xx - sx * sx));
    }
  }
  std::sort(slopes.begin(), slopes.end());
  const auto quantile = [&](double q) {
    const double pos = q * static_cast<double>(slopes.size() - 1);
    const auto i = static_cast<std::size_t>(pos);
    const double f = pos - static_cast<double>(i);
    return slopes[i] * (1 - f) + slopes[i + 1] * f;
  };
  const auto band = science::bootstrapSlope(x, y, 233, 0);
  REQUIRE(band.lo == Approx(quantile(0.025)).margin(1e-15));
  REQUIRE(band.hi == Approx(quantile(0.975)).margin(1e-15));
}

TEST_CASE("the critical size uses a compensated mean and a centred sample spread", "[science]") {
  const auto fractional = science::criticalSize({0.1, 0.2, 0.3}, 300, 23);
  REQUIRE(fractional.window == 3);
  REQUIRE(fractional.nStar == 0.2);
  const double t = 0x1p52;
  const auto shifted = science::criticalSize({t, t + 1, t + 2, t + 3}, 300, 23);
  REQUIRE(shifted.window == 4);
  REQUIRE(shifted.nStar == t + 2);
  REQUIRE(shifted.sigma == std::sqrt(5.0 / 3.0));
  const double u = 0x1p-900;
  const auto small = science::criticalSize({u, 2 * u, 3 * u}, 300, 23);
  REQUIRE(small.nStar == 2 * u);
  REQUIRE(small.sigma == u);
}

TEST_CASE("the critical size is the mean of the band around the minimum", "[science]") {
  const std::vector<double> series = {8, 9, 8, 10, 9, 40, 70, 100};
  const auto size = science::criticalSize(series, 500, 23);
  REQUIRE(size.defined);
  REQUIRE(size.upperBound);
  REQUIRE(size.onset == 0);
  REQUIRE(size.window == 5);
  REQUIRE(size.nStar == Approx(8.8));
  REQUIRE(size.sigma > 0.0);
  REQUIRE(size.lo <= size.nStar);
  REQUIRE(size.hi >= size.nStar);
  REQUIRE(size.nStar < 20.0);

  const auto bound = science::criticalSize({10, 20, 40, 80}, 100, 5);
  REQUIRE(bound.upperBound);
  REQUIRE(bound.onset == 0);
  REQUIRE(bound.nStar == Approx(10.0));
  REQUIRE(bound.lo == Approx(10.0));
  REQUIRE(bound.hi == Approx(10.0));
  REQUIRE_FALSE(science::criticalSize({}, 10, 1).defined);

  const auto flat = science::criticalSize({4, 4, 4, 4}, 50, 3);
  REQUIRE(flat.defined);
  REQUIRE_FALSE(flat.upperBound);
  REQUIRE(flat.nStar == Approx(4.0));
}

TEST_CASE("ideal ice Ih is hexagonal under CHILL+ and the shell label", "[science]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrjO("traj/ice1h.lammpstrj", 1, cloud, 1);
  const auto layers = science::layersOf(cloud, -1, 1.0);
  REQUIRE(layers.n == 128);
  int hex = 0;
  int shellHex = 0;
  double q6 = 0;
  int bins = 0;
  for (const auto &row : layers.rows) {
    hex += row.hexagonal;
    shellHex += row.shellHex;
    if (row.n > 0) {
      q6 += row.q6bar;
      ++bins;
    }
  }
  REQUIRE(hex == 128);
  REQUIRE(shellHex == 128);
  REQUIRE(bins > 0);
  REQUIRE(q6 / static_cast<double>(bins) > 0.4);

  auto labeled = science::nucleusOf(cloud, 1);
  REQUIRE(labeled.chillHex == 128);
  REQUIRE(labeled.shellHex == 128);
  REQUIRE(labeled.polytypeBoth == 128);
  REQUIRE(labeled.polytypeAgree == 128);
  REQUIRE(labeled.extended.size == 128);
}

TEST_CASE("both nucleus labels and the published bonds need only cloud indices", "[science]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrjO("traj/interface_f0.lammpstrj", 1, cloud, 1);
  REQUIRE(cloud.nop == 864);
  const auto ids = nneigh::neighListO(science::kCutoffA, cloud, 1);
  auto published = cloud;
  auto ovito = cloud;
  chill::applyChillPlus(published, ids, chill::ChillPlusRule::Published, false);
  chill::applyChillPlus(ovito, ids, chill::ChillPlusRule::Ovito, false);

  cloud.idIndexMap.clear();
  const auto rows = science::labelAtoms(cloud);
  const auto census = science::nucleusOf(cloud, 1);
  REQUIRE(rows.size() == cloud.pts.size());
  int members = 0;
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto &atom = published.pts[i];
    REQUIRE(rows[i].id == atom.atomID);
    REQUIRE(rows[i].chill == static_cast<int>(atom.iceType));
    REQUIRE(rows[i].chillOvito == static_cast<int>(ovito.pts[i].iceType));
    REQUIRE(cloud.pts[i].iceType == atom.iceType);
    const auto &bonds = cloud.pts[i].c_ij;
    REQUIRE(bonds.size() == atom.c_ij.size());
    for (std::size_t k = 0; k < bonds.size(); ++k) {
      REQUIRE(bonds[k].classifier == atom.c_ij[k].classifier);
      REQUIRE(bonds[k].c_value == atom.c_ij[k].c_value);
    }
    members += rows[i].inExtended;
  }
  REQUIRE(members > 0);
  REQUIRE(members < cloud.nop);
  REQUIRE(members == census.extended.size);
}

TEST_CASE("disordering one half lowers the solid fraction there", "[science]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrjO("traj/ice1h.lammpstrj", 1, cloud, 1);
  REQUIRE(cloud.box.size() >= 3);
  const double mid = 0.5 * cloud.box[2];
  const double lx = cloud.box[0];
  const double ly = cloud.box[1];
  const double lz = cloud.box[2];
  for (auto &p : cloud.pts) {
    if (p.z < mid) {
      continue;
    }
    const double s = static_cast<double>(p.atomID);
    p.x = std::fmod(p.x * 1.7 + 0.37 * s, lx);
    p.y = std::fmod(p.y * 1.3 + 0.19 * s, ly);
    p.z = mid + std::fmod(0.41 * s, lz - mid);
    if (p.x < 0) {
      p.x += lx;
    }
    if (p.y < 0) {
      p.y += ly;
    }
  }
  const auto layers = science::layersOf(cloud, 2, 2.0);
  double lowSolid = 0;
  double highSolid = 0;
  int lowN = 0;
  int highN = 0;
  for (const auto &row : layers.rows) {
    const int solid = row.cubic + row.hexagonal + row.interfacial;
    if (row.mid < mid) {
      lowSolid += solid;
      lowN += row.n;
    } else {
      highSolid += solid;
      highN += row.n;
    }
  }
  REQUIRE(lowN > 0);
  REQUIRE(highN > 0);
  REQUIRE(lowSolid / static_cast<double>(lowN) > highSolid / static_cast<double>(highN));
}

TEST_CASE("a slab keeps its layers in every cell of its lattice", "[science]") {
  molSys::PointCloud<molSys::Point<double>, double> slab;
  slab = sinp::readLammpsTrjO("traj/interface_f0.lammpstrj", 1, slab, 1);
  const auto expected = science::layersOf(slab, -1, 2.0);
  REQUIRE(expected.n == 864);
  REQUIRE(expected.axis == 2);
  REQUIRE(expected.defined);
  const auto compare = [&](const char *name, const dseams_test::CellRows &rows, int axis) {
    INFO(name);
    const auto layers = science::layersOf(dseams_test::rewrittenCell(slab, rows), -1, 2.0);
    REQUIRE(layers.axis == axis);
    REQUIRE(layers.length == Approx(expected.length).epsilon(1e-12));
    REQUIRE(layers.rows.size() == expected.rows.size());
    for (std::size_t b = 0; b < layers.rows.size(); ++b) {
      INFO("layer " << b);
      const auto &row = layers.rows[b];
      const auto &want = expected.rows[b];
      REQUIRE(row.mid == Approx(want.mid).epsilon(1e-12));
      REQUIRE(row.n == want.n);
      REQUIRE(row.cubic == want.cubic);
      REQUIRE(row.hexagonal == want.hexagonal);
      REQUIRE(row.interfacial == want.interfacial);
      // A turn of the slab can carry an atom across the limits of a shell label.
      if (axis == expected.axis) {
        REQUIRE(row.shellHex == want.shellHex);
      }
      REQUIRE(row.q6bar == Approx(want.q6bar).margin(1e-9));
    }
    REQUIRE(layers.defined);
    REQUIRE(layers.thickness == Approx(expected.thickness).epsilon(1e-9));
  };
  for (const auto &cell : dseams_test::kShearedCells) {
    compare(cell.name, cell.rows, expected.axis);
  }
  for (const auto &cell : dseams_test::kLeaningCells) {
    compare(cell.name, cell.rows, cell.axis);
  }
}

TEST_CASE("a frame whose neighbours cannot be listed is an error", "[science]") {
  // The cutoff reaches past the longest image distance of this cube, so every
  // pair is a neighbour, and that is more of them than a 32-bit offset counts.
  constexpr int n = 46342;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.pts.resize(static_cast<std::size_t>(n));
  cloud.nop = n;
  for (int i = 0; i < n; ++i) {
    auto &point = cloud.pts[static_cast<std::size_t>(i)];
    point.type = 1;
    point.atomID = point.molID = i + 1;
    point.x = point.y = point.z = 0.0;
    cloud.idIndexMap[i + 1] = i;
  }
  cloud.box = {4.0, 4.0, 4.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  CHECK_THROWS_AS(science::nucleusOf(cloud, 1), std::runtime_error);
  CHECK_THROWS_AS(science::labelAtoms(cloud), std::runtime_error);
  CHECK_THROWS_AS(science::layersOf(cloud, 2, 1.0), std::runtime_error);

  // Without a box there is no edge to bin along. The profile is undefined.
  cloud.box.clear();
  cloud.boxLow.clear();
  const auto none = science::layersOf(cloud, 2, 1.0);
  CHECK(none.n == n);
  CHECK(none.rows.empty());
  CHECK_FALSE(none.defined);
}
