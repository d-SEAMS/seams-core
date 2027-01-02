//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//-----------------------------------------------------------------------------------

#include "crystal_lattice.hpp"
#include "fresh_temp.hpp"
#include "rewritten_cell.hpp"

#include <interface_order.hpp>
#include <ozaki.hpp>
#include <seams_input.hpp>
#include <shell_bonds.hpp>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

using Catch::Approx;

TEST_CASE("four common neighbours admit exactly three disjoint bond pairs", "[iface]") {
  // All 64 labelled graphs, with bits outside the common set in every row.
  constexpr unsigned site[] = {1u << 1, 1u << 4, 1u << 7, 1u << 11};
  constexpr unsigned common = site[0] | site[1] | site[2] | site[3];
  for (unsigned graph = 0; graph < 64; ++graph) {
    unsigned rows[12] = {};
    int degree[4] = {};
    unsigned edge = 1;
    int bonds = 0;
    for (int i = 0; i < 4; ++i) {
      for (int j = i + 1; j < 4; ++j, edge <<= 1) {
        if (graph & edge) {
          rows[std::countr_zero(site[i])] |= site[j];
          rows[std::countr_zero(site[j])] |= site[i];
          ++degree[i];
          ++degree[j];
          ++bonds;
        }
      }
    }
    const auto row = [&](int i) { return rows[i] | ~common; };
    const bool disjoint = *std::max_element(degree, degree + 4) == 1;
    const int expected = bonds == 2 ? (disjoint ? 421 : 422) : 0;
    CAPTURE(graph);
    REQUIRE(seams::cna::closePacked(common, row) == expected);
  }
}

TEST_CASE("a Gaussian-smoothed step has the normal-cdf width", "[iface]") {
  REQUIRE(iface::gaussianStepWidth(2.4) == Approx(2.0 * 1.2815515655446004 * 2.4));
  REQUIRE(iface::gaussianStepWidth(1.0) == Approx(2.5631031310892008));
}

TEST_CASE("bootstrap intervals on a paired difference", "[iface]") {
  const std::vector<double> sameA = {1.0, 2.0, 3.0, 4.0};
  const std::vector<double> sameB = {1.0, 2.0, 3.0, 4.0};
  const auto none = iface::pairedDifference(sameA, sameB, 2000, 270);
  REQUIRE(none.mean == Approx(0.0));
  REQUIRE(none.excludesZero == false);
  const std::vector<double> high = {10.0, 10.0, 10.0, 10.0};
  const std::vector<double> low = {0.0, 0.0, 0.0, 0.0};
  const auto gap = iface::pairedDifference(high, low, 500, 270);
  REQUIRE(gap.mean == Approx(10.0));
  REQUIRE(gap.excludesZero);
  REQUIRE(gap.lo > 0.0);
}

TEST_CASE("the bootstrap interpolates adjacent ranks of the seeded draws", "[iface][interval]") {
  const std::vector<double> samples{-8, -2, 1, 11, 19};
  for (const int draws : {1, 2, 7, 41, 201, 256}) {
    std::uint64_t state = 270;
    std::vector<double> means;
    for (int draw = 0; draw < draws; ++draw) {
      double total = 0.0;
      for (std::size_t i = 0; i < samples.size(); ++i) {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        total += samples[state % samples.size()];
      }
      means.push_back(total / 5);
    }
    std::sort(means.begin(), means.end());
    const auto reference = [&](double probability) {
      const double rank = (draws - 1) * probability;
      const auto lo = static_cast<std::size_t>(std::floor(rank));
      const auto hi = static_cast<std::size_t>(std::ceil(rank));
      return std::lerp(means[lo], means[hi], rank - std::floor(rank));
    };
    const auto result = iface::bootstrapMean(samples, draws, 270);
    REQUIRE(result.mean == Approx(4.2));
    REQUIRE(result.lo == Approx(reference(0.025)));
    REQUIRE(result.hi == Approx(reference(0.975)));
  }
}

TEST_CASE("reproducible intervals match full reductions of the seeded draws", "[iface][interval]") {
  using namespace seams::product;
  const double tiny = std::numeric_limits<double>::denorm_min();
  const std::vector<std::vector<double>> series{
      {-0.0, -0.0},
      {tiny, tiny, tiny},
      {1e16, 1.0, -1e16},
      {-0.3, 0.25, -0.5, -1.0, 1.5},
      {0.125, -0.5, 0.75, 1.125, 0.0625, -0.125, 0.875, -1.5},
      {0x1.fffffffffffp+750, 0x1.1p+750, -0x1.08p+750},
  };
  for (const auto &samples : series) {
    const int n = static_cast<int>(samples.size());
    for (const int draws : {1, 17, 41, 256}) {
      std::uint64_t state = 1;
      std::vector<double> resample(samples.size());
      std::vector<double> means;
      for (int draw = 0; draw < draws; ++draw) {
        for (double &x : resample) {
          state ^= state << 13;
          state ^= state >> 7;
          state ^= state << 17;
          x = samples[state % samples.size()];
        }
        means.push_back(reproSum(resample.data(), n) / n);
      }
      std::sort(means.begin(), means.end());
      const auto quantile = [&](double q) {
        const double rank = q * (draws - 1);
        const auto lo = static_cast<std::size_t>(rank);
        const double frac = rank - static_cast<double>(lo);
        return frac == 0.0 ? means[lo] : (1.0 - frac) * means[lo] + frac * means[lo + 1];
      };
      const auto saved = reduction();
      setReduction(Reduction::Repro);
      const auto interval = iface::bootstrapMean(samples, draws, 0);
      setReduction(saved);
      const double low = quantile(0.025);
      const double high = quantile(0.975);
      CAPTURE(samples, draws);
      REQUIRE(interval.mean == reproSum(samples.data(), n) / n);
      REQUIRE(interval.lo == low);
      REQUIRE(interval.hi == high);
      REQUIRE(std::signbit(interval.lo) == std::signbit(low));
      REQUIRE(std::signbit(interval.hi) == std::signbit(high));
      REQUIRE(interval.excludesZero == (low > 0.0 || high < 0.0));
    }
  }
}

TEST_CASE("compensated bootstrap means divide each exact integer total once", "[iface][interval]") {
  using namespace seams::product;
  // The weights are in units of 2^-53. Every total fits in 55 bits.
  constexpr std::uint64_t one = std::uint64_t{1} << 53;
  const std::array<std::uint64_t, 3> weights{one, 1, 0};
  for (int draws : {1, 41, 81, 201}) {
    std::uint64_t state = 1;
    std::vector<double> means;
    for (int draw = 0; draw < draws; ++draw) {
      std::uint64_t total = 0;
      for (int i = 0; i < 3; ++i) {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        total += weights[state % 3];
      }
      // Convert the quotient and remainder separately. The nine possible
      // nonzero totals give the same rounded value on binary64 and wider hosts.
      const double divided = static_cast<double>(total / 3) + static_cast<double>(total % 3) / 3;
      means.push_back(divided * 0x1p-53);
    }
    std::sort(means.begin(), means.end());
    const auto saved = reduction();
    setReduction(Reduction::Neumaier);
    const auto result = iface::bootstrapMean({1, 0x1p-53, 0}, draws, 0);
    setReduction(saved);
    REQUIRE(result.mean == 0x1.5555555555556p-2);
    const auto tail = static_cast<std::size_t>((draws - 1) / 40);
    REQUIRE(result.lo == means[tail]);
    REQUIRE(result.hi == means[means.size() - 1 - tail]);
  }
}

TEST_CASE("compensated resampling preserves small paired differences", "[iface][interval]") {
  using namespace seams::product;
  const auto saved = reduction();
  setReduction(Reduction::Neumaier);
  const auto result = iface::pairedDifference({1e16, 3, -1e16}, {0, 2, 0}, 500, 270);
  setReduction(saved);
  REQUIRE(result.mean == Approx(1.0 / 3.0));
}

TEST_CASE("a straight line has slope two", "[iface]") {
  const std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
  const std::vector<double> y = {10.0, 12.0, 14.0, 16.0};
  REQUIRE(iface::slope(x, y) == Approx(2.0));
  REQUIRE(iface::slope({}, {}) == 0.0);
}

TEST_CASE("growth rates are independent of the clock origin and units", "[iface][growth]") {
  const double t = 0x1p52;
  const std::vector<double> time{t, t + 1, t + 2, t + 3};
  REQUIRE(iface::slope(time, {0, 2, 4, 6}) == Approx(2.0));
  REQUIRE(iface::slope(time, {t + 3, t + 2, t + 1, t}) == Approx(-1.0));
  REQUIRE(iface::slope({t, t, t, t}, {0, 2, 4, 6}) == 0.0);
  REQUIRE(iface::slope(time, {0, 2, 4, 6, -1.0e20}) == Approx(2.0));
  for (const double unit : {0x1p-900, 0x1p900}) {
    REQUIRE(iface::slope({-unit, 0, unit}, {-3 * unit, 0, 3 * unit}) == Approx(3.0));
    REQUIRE(iface::slope({0, unit, 2 * unit}, {0, 2, 4}) * unit == Approx(2.0));
    REQUIRE(iface::slope({-1, 0, 1}, {-unit, 0, unit}) / unit == Approx(1.0));
  }
}

TEST_CASE("the sampled surface matches the full atom scan", "[iface][density]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrjO("traj/nucleation_f1.lammpstrj", 1, cloud, 1);
  const auto profile = iface::willardChandler(std::move(cloud), 2.4);
  REQUIRE(profile.defined);
  REQUIRE(profile.nRays == 280);
  REQUIRE(profile.meanRadius == Approx(5.491369430945275).epsilon(1e-10));
  REQUIRE(profile.surfaceRms == Approx(5.024783087554299).epsilon(1e-10));
  REQUIRE(profile.densityWidth == Approx(3.523898646567496).epsilon(1e-10));
  REQUIRE(profile.solidWidthPub == Approx(3.068195473857164).epsilon(1e-10));
  REQUIRE(profile.solidWidthOvi == Approx(3.181719870937215).epsilon(1e-10));
}

TEST_CASE("Adaptive cutoffs classify both elongated and compressed cubic cells", "[iface]") {
  // For the compressed cell the raw mean gives a cutoff below 5 and
  // drops the bonds along both long axes. The two-shell estimate keeps them.
  for (const auto &crystal : {dseams_test::strainedBcc(4, 4, 5),
                              dseams_test::strainedBcc(3.25, 5, 5)}) {
    CAPTURE(crystal.box);
    const auto study = iface::studyCloud(crystal);
    REQUIRE(study.cnaCrystal == crystal.nop);
    REQUIRE(study.cnaOther == 0);
  }
}

TEST_CASE("ideal ice Ih is the same crystal under both CHILL+ rules", "[iface]") {
  const auto ice = iface::studyDump("traj/ice1h.lammpstrj", 1);
  REQUIRE(ice.n == 128);
  REQUIRE(ice.nDisagree == 0);
  REQUIRE(ice.countPub[1] == 128);
  REQUIRE(ice.countOvi[1] == 128);
  REQUIRE(ice.cnaCrystal == 0);
}

TEST_CASE("the 2015 rule and the OVITO rule disagree on the published counts",
          "[iface]") {
  const auto nucleus = iface::studyDump("traj/nucleation_f1.lammpstrj", 1);
  INFO(iface::formatStudy(nucleus, "nucleation"));
  REQUIRE(nucleus.n == 4096);
  REQUIRE(nucleus.nDisagree == 397);
  int causes = 0;
  for (int i = 1; i <= 4; ++i) {
    causes += nucleus.causeCount[i];
  }
  REQUIRE(causes == 397);
  REQUIRE(nucleus.causeCount[0] == 4096 - 397);

  const auto face = iface::studyDump("traj/interface_f0.lammpstrj", 1);
  INFO(iface::formatStudy(face, "interface"));
  REQUIRE(face.n == 864);
  REQUIRE(face.nDisagree == 46);
  causes = 0;
  for (int i = 1; i <= 4; ++i) {
    causes += face.causeCount[i];
  }
  REQUIRE(causes == 46);
  REQUIRE(face.kind == iface::Kind::slab);
  REQUIRE(face.solidPub.defined);
  REQUIRE(face.solidOvi.defined);
  REQUIRE(face.depthDisagree < face.depthAgree);

  molSys::PointCloud<molSys::Point<double>, double> nucleusCloud;
  nucleusCloud = sinp::readLammpsTrjO("traj/nucleation_f1.lammpstrj", 1, nucleusCloud, 1);
  const auto surface = iface::willardChandler(std::move(nucleusCloud));
  INFO(iface::formatWillardChandler(surface));
  REQUIRE(surface.defined);
  REQUIRE(surface.densityWidth > 0.0);
  REQUIRE(surface.densityWidth < nucleus.solidPub.fronts.at(0).width);
  REQUIRE(surface.densityWidth < nucleus.solidOvi.fronts.at(0).width);
}

TEST_CASE("prism blocks and sheet rings name confined ice that CHILL+ CNA and PTM do not",
          "[iface]") {
  const auto square = iface::studyCloud(iface::nanotube(4, 8));
  INFO(iface::formatStudy(square, "square"));
  REQUIRE(square.n == 32);
  REQUIRE(square.prismBlocks > 0);
  REQUIRE(square.prismAtoms == square.n);
  REQUIRE(square.bilayerAtoms == 0);
  REQUIRE(square.cnaCrystal == 0);
  REQUIRE(square.diamondCubic + square.diamondHex == 0);
  REQUIRE(square.countPub[0] + square.countPub[1] < square.n);

  const auto pentagon = iface::studyCloud(iface::nanotube(5, 8));
  INFO(iface::formatStudy(pentagon, "pentagon"));
  REQUIRE(pentagon.prismBlocks > 0);
  REQUIRE(pentagon.cnaCrystal == 0);
  REQUIRE(pentagon.ptmPass == 0);

  const auto hex = iface::studyCloud(iface::nanotube(6, 8));
  INFO(iface::formatStudy(hex, "hexagon"));
  REQUIRE(hex.prismBlocks > 0);
  REQUIRE(hex.bilayerAtoms == 0);
  REQUIRE(hex.cnaCrystal == 0);

  const auto mono = iface::studyCloud(iface::honeycombSheet(4, 3, 1));
  INFO(iface::formatStudy(mono, "monolayer"));
  REQUIRE(mono.thinSheets == 1);
  REQUIRE(mono.polygonAtoms > 0);
  REQUIRE(mono.prismBlocks == 0);
  REQUIRE(mono.bilayerAtoms == 0);
  REQUIRE(mono.countPub[2] == mono.n);
  REQUIRE(mono.cnaCrystal == 0);
  REQUIRE(mono.ptmPass == 0);

  const auto bilayer = iface::studyCloud(iface::honeycombSheet(4, 3, 2));
  INFO(iface::formatStudy(bilayer, "bilayer"));
  REQUIRE(bilayer.thinSheets == 2);
  REQUIRE(bilayer.bilayerAtoms > 0);
  REQUIRE(bilayer.prismBlocks == 0);
  REQUIRE(bilayer.cnaCrystal == 0);
  REQUIRE(bilayer.diamondCubic + bilayer.diamondHex == 0);
  REQUIRE(bilayer.countPub[0] + bilayer.countPub[1] < bilayer.n);
}

TEST_CASE("a slab keeps its fronts in every cell of its lattice", "[iface]") {
  molSys::PointCloud<molSys::Point<double>, double> slab;
  slab = sinp::readLammpsTrjO("traj/interface_f0.lammpstrj", 1, slab, 1);
  const auto expected = iface::studyCloud(slab);
  REQUIRE(expected.kind == iface::Kind::slab);
  REQUIRE(expected.axis == 2);
  REQUIRE(expected.solidPub.defined);
  const auto compare = [&](const char *name, const dseams_test::CellRows &rows, int axis) {
    INFO(name);
    const auto study = iface::studyCloud(dseams_test::rewrittenCell(slab, rows));
    REQUIRE(study.kind == iface::Kind::slab);
    REQUIRE(study.axis == axis);
    REQUIRE(study.nDisagree == expected.nDisagree);
    // A turn of the slab can carry an atom across the limits of a shell label.
    if (axis == expected.axis) {
      REQUIRE(study.diamondHex == expected.diamondHex);
      REQUIRE(study.diamondCubic == expected.diamondCubic);
    }
    REQUIRE(study.cnaCrystal == expected.cnaCrystal);
    REQUIRE(study.ptmPass == expected.ptmPass);
    REQUIRE(study.prismBlocks == expected.prismBlocks);
    REQUIRE(study.bins.size() == expected.bins.size());
    for (std::size_t b = 0; b < study.bins.size(); ++b) {
      INFO("bin " << b);
      REQUIRE(study.bins[b].mid == Approx(expected.bins[b].mid).epsilon(1e-12));
      REQUIRE(study.bins[b].n == expected.bins[b].n);
      REQUIRE(study.bins[b].disagree == expected.bins[b].disagree);
      REQUIRE(study.bins[b].solidPub == expected.bins[b].solidPub);
    }
    REQUIRE(study.solidPub.defined);
    REQUIRE(study.solidPub.thickness == Approx(expected.solidPub.thickness).epsilon(1e-9));
    REQUIRE(study.depthAgree == Approx(expected.depthAgree).epsilon(1e-9));
    REQUIRE(study.depthDisagree == Approx(expected.depthDisagree).epsilon(1e-9));
  };
  for (const auto &cell : dseams_test::kShearedCells) {
    compare(cell.name, cell.rows, expected.axis);
  }
  for (const auto &cell : dseams_test::kLeaningCells) {
    compare(cell.name, cell.rows, cell.axis);
  }
}

TEST_CASE("the q6 report is the same in every cell of a lattice", "[iface]") {
  molSys::PointCloud<molSys::Point<double>, double> slab;
  slab = sinp::readLammpsTrjO("traj/interface_f0.lammpstrj", 1, slab, 1);
  // The report on a dump of one frame, without the number of its long axis.
  const auto report = [](const molSys::PointCloud<molSys::Point<double>, double> &cloud, int axis) {
    const auto path = dseams_test::freshFile("q6.lammpstrj");
    {
      std::ofstream dump(path);
      dump.precision(17);
      const bool leans = cloud.box.size() >= 6;
      dump << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n"
           << cloud.nop << "\nITEM: BOX BOUNDS " << (leans ? "xy xz yz " : "") << "pp pp pp\n";
      for (std::size_t d = 0; d < 3; ++d) {
        dump << cloud.boxLow[d] << ' ' << cloud.boxLow[d] + cloud.box[d];
        if (leans) {
          dump << ' ' << cloud.box[3 + d];
        }
        dump << '\n';
      }
      dump << "ITEM: ATOMS id type x y z\n";
      for (const auto &p : cloud.pts) {
        dump << p.atomID << " 1 " << p.x << ' ' << p.y << ' ' << p.z << '\n';
      }
    }
    std::string text = iface::formatQ6Growth(path.string(), 1.0);
    std::filesystem::remove_all(path.parent_path());
    const std::string found = " 864 " + std::to_string(axis) + " ";
    const auto at = text.find(found);
    REQUIRE(at != std::string::npos);
    return text.replace(at, found.size(), " 864 axis ");
  };
  const std::string expected = report(slab, 2);
  for (const auto &cell : dseams_test::kLeaningCells) {
    INFO(cell.name);
    REQUIRE(report(dseams_test::rewrittenCell(slab, cell.rows), cell.axis) == expected);
  }
}

TEST_CASE("a nucleus keeps its radius in every cell of its lattice", "[iface]") {
  molSys::PointCloud<molSys::Point<double>, double> cube;
  cube = sinp::readLammpsTrjO("traj/nucleation_f1.lammpstrj", 1, cube, 1);
  const auto expected = iface::studyCloud(cube, 3.5, 1.0, false);
  REQUIRE(expected.kind == iface::Kind::nucleus);
  REQUIRE(expected.solidPub.fronts.size() == 1);
  const auto compare = [&](const char *name, const dseams_test::CellRows &rows) {
    INFO(name);
    const auto study = iface::studyCloud(dseams_test::rewrittenCell(cube, rows), 3.5, 1.0, false);
    REQUIRE(study.kind == iface::Kind::nucleus);
    REQUIRE(study.axis == -1);
    REQUIRE(study.bins.size() == expected.bins.size());
    for (std::size_t b = 0; b < study.bins.size(); ++b) {
      INFO("bin " << b);
      REQUIRE(study.bins[b].n == expected.bins[b].n);
      REQUIRE(study.bins[b].solidPub == expected.bins[b].solidPub);
    }
    REQUIRE(study.solidPub.fronts.size() == 1);
    REQUIRE(study.solidPub.fronts[0].position ==
            Approx(expected.solidPub.fronts[0].position).epsilon(1e-9));
    REQUIRE(study.solidPub.fronts[0].width ==
            Approx(expected.solidPub.fronts[0].width).epsilon(1e-9));
  };
  for (const auto &cell : dseams_test::kShearedCells) {
    compare(cell.name, cell.rows);
  }
  for (const auto &cell : dseams_test::kLeaningCells) {
    compare(cell.name, cell.rows);
  }
}

TEST_CASE("the sampled surface is the same in every cell that keeps the axes",
          "[iface][density]") {
  // The rays have fixed directions, so they cross a turned surface elsewhere.
  // The slab is over twice as long along z as across it, so with three tilts
  // each of its bound spans is longer than its shortest edge. One of the cube
  // is always that edge.
  for (const std::string leaf : {"nucleation_f1", "interface_f0"}) {
    INFO(leaf);
    molSys::PointCloud<molSys::Point<double>, double> frame;
    frame = sinp::readLammpsTrjO("traj/" + leaf + ".lammpstrj", 1, frame, 1);
    const auto expected = iface::willardChandler(frame, 2.4);
    REQUIRE(expected.defined);
    for (const auto &cell : dseams_test::kShearedCells) {
      INFO(cell.name);
      const auto surface =
          iface::willardChandler(dseams_test::rewrittenCell(frame, cell.rows), 2.4);
      REQUIRE(surface.defined);
      REQUIRE(surface.nRays == expected.nRays);
      REQUIRE(surface.meanRadius == Approx(expected.meanRadius).epsilon(1e-9));
      REQUIRE(surface.surfaceRms == Approx(expected.surfaceRms).epsilon(1e-9));
      REQUIRE(surface.densityWidth == Approx(expected.densityWidth).epsilon(1e-9));
    }
    for (const auto &cell : dseams_test::kLeaningCells) {
      INFO(cell.name);
      const auto surface =
          iface::willardChandler(dseams_test::rewrittenCell(frame, cell.rows), 2.4);
      REQUIRE(surface.defined);
    }
  }
}

TEST_CASE("a sheet counts once wherever the cell cuts it", "[iface]") {
  // Each layer is puckered by 0.1 A. The first lies on the lower face of the
  // cell, inside of it, or one bond below the upper face, which cuts the second.
  for (const int layers : {1, 2}) {
    auto sheet = iface::honeycombSheet(4, 3, layers);
    for (int i = 0; i < sheet.nop; ++i) {
      sheet.pts[static_cast<std::size_t>(i)].z += i % 2 == 0 ? 0.1 : -0.1;
    }
    const auto expected = iface::studyCloud(sheet);
    REQUIRE(expected.thinSheets == layers);
    REQUIRE((layers == 1 ? expected.polygonAtoms : expected.bilayerAtoms) == expected.n);
    for (const double height : {0.0, 5.0, 20.0 - 2.75}) {
      CAPTURE(layers, height);
      auto moved = sheet;
      for (auto &p : moved.pts) {
        p.z += height - 5.0;
        p.z -= 20.0 * std::floor(p.z / 20.0);
      }
      const auto compare = [&](const iface::Study &study) {
        REQUIRE(study.thinSheets == layers);
        REQUIRE(study.polygonAtoms == expected.polygonAtoms);
        REQUIRE(study.bilayerAtoms == expected.bilayerAtoms);
        REQUIRE(study.prismBlocks == 0);
        REQUIRE(study.cnaCrystal == 0);
      };
      compare(iface::studyCloud(moved));
      for (const auto &cell : dseams_test::kLeaningCells) {
        INFO(cell.name);
        compare(iface::studyCloud(dseams_test::rewrittenCell(moved, cell.rows)));
      }
    }
  }
}

TEST_CASE("the interface template counts the published slab environments", "[iface][tetra]") {
  const auto slab = iface::studyDump("traj/interface_f0.lammpstrj", 1);
  REQUIRE(slab.ptmPass == 346);
  REQUIRE(slab.ptmPassDisagree == 8);
}

TEST_CASE("tetrahedral neighbours have the same cutoff under all 24 assignments",
          "[iface][tetra]") {
  // Changing the elevation of all four unit vectors by d keeps the centroid
  // at zero and the covariance diagonal. The fitted RMSD is 2 sin(d/2).
  const double signs[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  for (double d : {0.0, 0.099, 0.101}) {
    const double angle = std::asin(1.0 / std::sqrt(3.0)) + d;
    const double xy = 2.75 * std::cos(angle) / std::sqrt(2.0);
    const double z = 2.75 * std::sin(angle);
    std::array<int, 4> order{0, 1, 2, 3};
    do {
      CAPTURE(d, order);
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      cloud.box.assign(3, 24.0);
      cloud.boxLow.assign(3, 0.0);
      cloud.nop = 5;
      for (int i = 0; i < cloud.nop; ++i) {
        auto &p = cloud.pts.emplace_back();
        p.atomID = p.molID = i + 1;
        p.type = 1;
        p.x = p.y = p.z = 12.0;
        if (i > 0) {
          const auto &s = signs[order[static_cast<std::size_t>(i - 1)]];
          p.x += xy * s[0];
          p.y += xy * s[1];
          p.z += z * s[2];
        }
        cloud.idIndexMap[p.atomID] = i;
      }
      const int expected = 2.0 * std::sin(d / 2.0) < 0.1 ? 1 : 0;
      REQUIRE(iface::studyCloud(std::move(cloud)).ptmPass == expected);
    } while (std::next_permutation(order.begin(), order.end()));
  }
}

TEST_CASE("a census whose candidates cannot be listed is an error", "[iface]") {
  // 8 A reach past the longest image distance of this cube, so every pair is
  // a candidate, and that is more of them than a 32-bit offset counts.
  constexpr int n = 46342;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box.assign(3, 9.0);
  cloud.boxLow.assign(3, 0.0);
  cloud.nop = n;
  for (int i = 0; i < n; ++i) {
    auto &p = cloud.pts.emplace_back();
    p.atomID = p.molID = i + 1;
    p.type = 1;
    p.x = p.y = p.z = 0.0;
    cloud.idIndexMap[p.atomID] = i;
  }
  CHECK_THROWS_AS(iface::studyCloud(std::move(cloud)), std::runtime_error);
}
