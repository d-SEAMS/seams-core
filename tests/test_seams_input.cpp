// Copyright (c) d-SEAMS developers
#include "fresh_temp.hpp"
#include "open_files.hpp"
#include "same_cloud.hpp"
#include "settled_files.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <seams_input.hpp>
#ifdef SEAMS_HAS_READCON
#include <readcon-core.hpp>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <csignal>
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <sys/wait.h>
#include <unistd.h>

namespace fs = std::filesystem;
using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using dseams_test::bytesRead;
using dseams_test::fdsForPath;
using dseams_test::sameCloud;

// -- readXYZ tests --

TEST_CASE("readXYZ throws for nonexistent file", "[seams_input]") {
  REQUIRE_THROWS_AS(sinp::readXYZ("missing/nonexistent_12345.xyz"),
                    std::runtime_error);
}

TEST_CASE("readXYZ creates a synthetic file and reads it back",
          "[seams_input]") {
  std::string tmpFile = dseams_test::freshFile("dseams_test_readxyz.xyz").string();
  {
    std::ofstream f(tmpFile);
    f << "3\n";
    f << "test comment\n";
    f << "O 1.0 2.0 3.0\n";
    f << "O 4.0 5.0 6.0\n";
    f << "O 7.0 8.0 9.0\n";
  }

  auto cloud = sinp::readXYZ(tmpFile);

  REQUIRE(cloud.nop == 3);
  REQUIRE(cloud.pts.size() == 3);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(1.0, 1e-10));
  REQUIRE_THAT(cloud.pts[1].y, Catch::Matchers::WithinAbs(5.0, 1e-10));
  REQUIRE_THAT(cloud.pts[2].z, Catch::Matchers::WithinAbs(9.0, 1e-10));
  REQUIRE(cloud.box.size() == 3);
  REQUIRE(cloud.boxLow.size() == 3);
  REQUIRE_THAT(cloud.boxLow[0], Catch::Matchers::WithinAbs(1.0, 1e-10));
  REQUIRE_THAT(cloud.boxLow[1], Catch::Matchers::WithinAbs(2.0, 1e-10));
  REQUIRE_THAT(cloud.boxLow[2], Catch::Matchers::WithinAbs(3.0, 1e-10));
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(6.0, 1e-10));
  REQUIRE_THAT(cloud.box[1], Catch::Matchers::WithinAbs(6.0, 1e-10));
  REQUIRE_THAT(cloud.box[2], Catch::Matchers::WithinAbs(6.0, 1e-10));

  fs::remove(tmpFile);
}

TEST_CASE("readXYZ gives each element its own type", "[seams_input]") {
  std::string tmpFile = dseams_test::freshFile("dseams_test_readxyz_sin.xyz").string();
  {
    std::ofstream f(tmpFile);
    f << "3\n\n";
    f << "Si 0.0 0.0 0.0\n";
    f << "N 1.7 0.0 0.0\n";
    f << "N 2.8 0.0 0.0\n";
  }
  auto cloud = sinp::readXYZ(tmpFile);
  REQUIRE(cloud.nop == 3);
  REQUIRE(cloud.pts[0].type == 1);
  REQUIRE(cloud.pts[1].type == 2);
  REQUIRE(cloud.pts[2].type == 2);
  fs::remove(tmpFile);
}

// -- readLammpsTrj tests --

TEST_CASE("readLammpsTrj reads frame 1 from trajectory", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud = sinp::readLammpsTrj(
      "traj/exampleTraj.lammpstrj", 1, yCloud);

  REQUIRE(cloud.nop > 0);
  REQUIRE(cloud.pts.size() == static_cast<size_t>(cloud.nop));
  REQUIRE(cloud.box.size() >= 3);
  REQUIRE(cloud.currentFrame == 1);
}

TEST_CASE("readLammpsTrj handles nonexistent file gracefully",
          "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud = sinp::readLammpsTrj("missing/nonexistent.lammpstrj", 1, yCloud);

  // Should return an empty cloud (no crash)
  REQUIRE(cloud.pts.empty());
}

TEST_CASE("readLammpsTrj handles invalid frame number", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud = sinp::readLammpsTrj(
      "traj/exampleTraj.lammpstrj", 999, yCloud);

  // Frame 999 doesn't exist; cloud should be empty
  REQUIRE(cloud.pts.empty());
}

TEST_CASE("readLammpsTrj with slice filtering", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  std::array<double, 3> lo = {0.0, 0.0, 0.0};
  std::array<double, 3> hi = {25.0, 25.0, 25.0};

  auto cloud = sinp::readLammpsTrj(
      "traj/exampleTraj.lammpstrj", 1, yCloud, true, lo, hi);

  REQUIRE(cloud.nop > 0);
  // Some atoms should have inSlice=true, some false
  bool hasInSlice = false;
  bool hasOutSlice = false;
  for (const auto &pt : cloud.pts) {
    if (pt.inSlice) hasInSlice = true;
    else hasOutSlice = true;
  }
  // At least some atoms should be in the slice
  REQUIRE(hasInSlice);
}

// -- readLammpsTrjO tests --

TEST_CASE("readLammpsTrjO reads only oxygen atoms", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud = sinp::readLammpsTrjO(
      "traj/exampleTraj.lammpstrj", 1, yCloud, 1);

  REQUIRE(cloud.nop > 0);
  // All atoms should be of typeO
  for (const auto &pt : cloud.pts) {
    REQUIRE(pt.type == 1);
  }
}

TEST_CASE("readLammpsTrjO handles nonexistent file", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud =
      sinp::readLammpsTrjO("missing/nonexistent.lammpstrj", 1, yCloud, 1);

  REQUIRE(cloud.pts.empty());
}

// -- readLammpsTrjreduced tests --

TEST_CASE("readLammpsTrjreduced reads filtered atoms", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;

  auto cloud = sinp::readLammpsTrjreduced(
      "traj/exampleTraj.lammpstrj", 1, yCloud, 1);

  REQUIRE(cloud.nop > 0);
  for (const auto &pt : cloud.pts) {
    REQUIRE(pt.type == 1);
  }
}

TEST_CASE("readLammpsTrjreduced with slice and type filter", "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  std::array<double, 3> lo = {0.0, 0.0, 0.0};
  std::array<double, 3> hi = {25.0, 25.0, 25.0};

  auto cloud = sinp::readLammpsTrjreduced(
      "traj/exampleTraj.lammpstrj", 1, yCloud, 1, true, lo, hi);

  // All returned atoms should be of the desired type and in the slice
  for (const auto &pt : cloud.pts) {
    REQUIRE(pt.type == 1);
  }
}

// -- LAMMPS dump live session (ReaderNative position + offset table) --

namespace {
std::string writeTinyDump() {
  auto path =
      dseams_test::freshFile("dseams_test_lammps_index.lammpstrj");
  std::ofstream f(path);
  for (int frame = 0; frame < 3; ++frame) {
    f << "ITEM: TIMESTEP\n" << (100 * frame) << "\n";
    f << "ITEM: NUMBER OF ATOMS\n2\n";
    f << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n";
    f << "ITEM: ATOMS id type x y z\n";
    f << "1 1 " << frame + 0.25 << " 0 0\n";
    f << "2 1 " << frame + 0.75 << " 0 0\n";
  }
  return path.string();
}

std::string writeUnwrappedDump() {
  auto path =
      dseams_test::freshFile("dseams_test_lammps_xu.lammpstrj");
  std::ofstream f(path);
  f << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n";
  f << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n";
  f << "ITEM: ATOMS id type xu yu zu\n";
  f << "7 2 11.5 12.25 -3.0\n";
  return path.string();
}

std::string writeEmptyMiddleDump() {
  auto path =
      dseams_test::freshFile("dseams_test_lammps_empty_frame.lammpstrj");
  std::ofstream f(path);
  const int counts[3] = {2, 0, 2};
  for (int frame = 0; frame < 3; ++frame) {
    f << "ITEM: TIMESTEP\n" << frame << "\n";
    f << "ITEM: NUMBER OF ATOMS\n" << counts[frame] << "\n";
    f << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n";
    f << "ITEM: ATOMS id type x y z\n";
    for (int i = 0; i < counts[frame]; ++i) {
      f << (i + 1) << " 1 " << (i + 0.25) << " 0 0\n";
    }
  }
  return path.string();
}
} // namespace

TEST_CASE("nLammpsFrames counts ITEM: TIMESTEP markers", "[seams_input]") {
  REQUIRE(sinp::nLammpsFrames("missing/nonexistent.lammpstrj") == 0);
  REQUIRE(sinp::nLammpsFrames("traj/cubic-real-7.fixture.lammpstrj") == 7);
  const auto tiny = writeTinyDump();
  sinp::dropLammpsDumpIndex(tiny);
  REQUIRE(sinp::nLammpsFrames(tiny) == 3);
  fs::remove(tiny);
  sinp::dropLammpsDumpIndex(tiny);
}

TEST_CASE("readLammpsTrjreduced seeks the last frame by index",
          "[seams_input]") {
  const auto tiny = writeTinyDump();
  sinp::dropLammpsDumpIndex(tiny);
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  auto last = sinp::readLammpsTrjreduced(tiny, 3, yCloud, 1);
  REQUIRE(last.nop == 2);
  REQUIRE(last.currentFrame == 3);
  REQUIRE_THAT(last.pts[0].x, Catch::Matchers::WithinAbs(2.25, 1e-10));
  REQUIRE_THAT(last.pts[1].x, Catch::Matchers::WithinAbs(2.75, 1e-10));
  auto first = sinp::readLammpsTrjreduced(tiny, 1, yCloud, 1);
  REQUIRE_THAT(first.pts[0].x, Catch::Matchers::WithinAbs(0.25, 1e-10));
  auto mid = sinp::readLammpsTrjreduced(tiny, 2, yCloud, 1);
  REQUIRE_THAT(mid.pts[0].x, Catch::Matchers::WithinAbs(1.25, 1e-10));
  fs::remove(tiny);
  sinp::dropLammpsDumpIndex(tiny);
}

TEST_CASE("sequential load_frame walks keep the live dump position",
          "[seams_input]") {
  const auto tiny = writeTinyDump();
  sinp::dropLammpsDumpIndex(tiny);
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  for (int frame = 1; frame <= 3; ++frame) {
    auto cloud = sinp::readLammpsTrj(tiny, frame, yCloud);
    REQUIRE(cloud.nop == 2);
    REQUIRE(cloud.currentFrame == frame);
    REQUIRE_THAT(cloud.pts[0].x,
                 Catch::Matchers::WithinAbs(frame - 0.75, 1e-10));
  }
  auto again = sinp::readLammpsTrj(tiny, 1, yCloud);
  REQUIRE_THAT(again.pts[0].x, Catch::Matchers::WithinAbs(0.25, 1e-10));
  fs::remove(tiny);
  sinp::dropLammpsDumpIndex(tiny);
}

TEST_CASE("indexed last real frame read matches a full scan",
          "[seams_input]") {
  REQUIRE(sinp::nLammpsFrames("traj/cubic-real-7.fixture.lammpstrj") == 7);
  molSys::PointCloud<molSys::Point<double>, double> a, b;
  auto last = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 7, a, 1);
  auto first = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, b, 1);
  REQUIRE(last.nop == first.nop);
  REQUIRE(last.nop == 4096);
  REQUIRE(last.pts.back().atomID == 4096);
  REQUIRE(last.currentFrame == 7);
  REQUIRE(first.currentFrame == 1);
  REQUIRE(last.pts.back().x != first.pts.back().x);
}

TEST_CASE("forEachLammpsFrame matches sequential reads", "[seams_input]") {
  const auto tiny = writeTinyDump();
  sinp::dropLammpsDumpIndex(tiny);
  std::vector<double> xs(3, -1.0);
  std::vector<int> nops(3, 0);
  sinp::forEachLammpsFrame(
      tiny, 1, 3, 1,
      [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
        const auto i = static_cast<std::size_t>(frame - 1);
        nops[i] = cloud.nop;
        if (!cloud.pts.empty()) {
          xs[i] = cloud.pts[0].x;
        }
      },
      2);
  REQUIRE(nops[0] == 2);
  REQUIRE(nops[1] == 2);
  REQUIRE(nops[2] == 2);
  REQUIRE_THAT(xs[0], Catch::Matchers::WithinAbs(0.25, 1e-10));
  REQUIRE_THAT(xs[1], Catch::Matchers::WithinAbs(1.25, 1e-10));
  REQUIRE_THAT(xs[2], Catch::Matchers::WithinAbs(2.25, 1e-10));
  fs::remove(tiny);
  sinp::dropLammpsDumpIndex(tiny);
}

TEST_CASE("forEachLammpsFrame deals frames to parts in serpentine order",
          "[seams_input]") {
  // Frames 2 to 11 in rounds of three, odd rounds reversed: {2, 3, 4},
  // {7, 6, 5}, {8, 9, 10}, {-, -, 11}.
  const std::vector<std::vector<int>> expected = {
      {2, 7, 8}, {3, 6, 9}, {4, 5, 10, 11}, {}};
  for (int part = 0; part < 4; part++) {
    std::vector<int> seen(12, 0);
    sinp::forEachLammpsFrame(
        "traj/bcc-real-30.fixture.lammpstrj", 2, 11, 1,
        [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
          seen[static_cast<std::size_t>(frame)] =
              cloud.currentFrame == frame ? 1 : -1;
        },
        2, part, 3);
    std::vector<int> got;
    for (int frame = 0; frame < 12; frame++) {
      if (seen[static_cast<std::size_t>(frame)] != 0) {
        REQUIRE(seen[static_cast<std::size_t>(frame)] == 1);
        got.push_back(frame);
      }
    }
    REQUIRE(got == expected[static_cast<std::size_t>(part)]);
  }
}

TEST_CASE("forEachLammpsFrame reaches EOF when the range ends at trajectory end",
          "[seams_input]") {
  std::vector<int> got;
  sinp::forEachLammpsFrame(
      "traj/bcc-real-30.fixture.lammpstrj", 28, 0, 1,
      [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
        REQUIRE(cloud.currentFrame == frame);
        got.push_back(frame);
      },
      1);
  REQUIRE(got == std::vector<int>{28, 29, 30});
}

TEST_CASE("empty NUMBER OF ATOMS frames are valid snapshots",
          "[seams_input]") {
  const auto dump = writeEmptyMiddleDump();
  sinp::dropLammpsDumpIndex(dump);
  REQUIRE(sinp::nLammpsFrames(dump) == 3);

  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  auto first = sinp::readLammpsTrjO(dump, 1, yCloud, 1);
  REQUIRE(first.nop == 2);
  REQUIRE(first.box.size() >= 3);

  auto empty = sinp::readLammpsTrjO(dump, 2, yCloud, 1);
  REQUIRE(empty.nop == 0);
  REQUIRE(empty.pts.empty());
  REQUIRE(empty.currentFrame == 2);
  REQUIRE(empty.box.size() >= 3);

  auto last = sinp::readLammpsTrjO(dump, 3, yCloud, 1);
  REQUIRE(last.nop == 2);
  REQUIRE(last.currentFrame == 3);

  std::vector<int> nops(3, -1);
  sinp::forEachLammpsFrame(
      dump, 1, 3, 1,
      [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
        nops[static_cast<std::size_t>(frame - 1)] = cloud.nop;
      },
      1);
  REQUIRE(nops[0] == 2);
  REQUIRE(nops[1] == 0);
  REQUIRE(nops[2] == 2);

  fs::remove(dump);
  sinp::dropLammpsDumpIndex(dump);
}

TEST_CASE("readLammpsTrj binds xu yu zu when x y z are absent",
          "[seams_input]") {
  const auto path = writeUnwrappedDump();
  sinp::dropLammpsDumpIndex(path);
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  auto cloud = sinp::readLammpsTrj(path, 1, yCloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE(cloud.pts[0].atomID == 7);
  REQUIRE(cloud.pts[0].type == 2);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(11.5, 1e-10));
  REQUIRE_THAT(cloud.pts[0].y, Catch::Matchers::WithinAbs(12.25, 1e-10));
  REQUIRE_THAT(cloud.pts[0].z, Catch::Matchers::WithinAbs(-3.0, 1e-10));
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path);
}

TEST_CASE("readLammpsTrjO parses scientific-notation dump coordinates",
          "[seams_input]") {
  auto path = dseams_test::freshFile("dseams_test_lammps_sci.lammpstrj");
  {
    std::ofstream f(path);
    f << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n";
    f << "ITEM: BOX BOUNDS pp pp pp\n0 1.0e1\n0 1e1\n0 10\n";
    f << "ITEM: ATOMS id type x y z\n";
    f << "1 1 1.25e0 2.5E-1 -3.0e0\n";
    f << "2 1 4.2e1 0 1.5e-1\n";
  }
  sinp::dropLammpsDumpIndex(path.string());
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  auto cloud = sinp::readLammpsTrjO(path.string(), 1, yCloud, 1);
  REQUIRE(cloud.nop == 2);
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(10.0, 1e-10));
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(1.25, 1e-10));
  REQUIRE_THAT(cloud.pts[0].y, Catch::Matchers::WithinAbs(0.25, 1e-10));
  REQUIRE_THAT(cloud.pts[0].z, Catch::Matchers::WithinAbs(-3.0, 1e-10));
  REQUIRE_THAT(cloud.pts[1].x, Catch::Matchers::WithinAbs(42.0, 1e-10));
  REQUIRE_THAT(cloud.pts[1].z, Catch::Matchers::WithinAbs(0.15, 1e-10));
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());
}

// -- readBonds tests --

TEST_CASE("readBonds returns empty for nonexistent file", "[seams_input]") {
  auto bonds = sinp::readBonds("missing/nonexistent_bonds.dat");
  REQUIRE(bonds.empty());
}

TEST_CASE("readBonds reads synthetic bond file", "[seams_input]") {
  std::string tmpFile = dseams_test::freshFile("dseams_test_bonds.dat").string();
  {
    std::ofstream f(tmpFile);
    f << "3 Bonds\n";
    f << "1 2 3\n";
    f << "4 5 6\n";
    f << "7 8 9\n";
  }

  auto bonds = sinp::readBonds(tmpFile);

  REQUIRE(bonds.size() == 3);
  REQUIRE(bonds[0].size() == 3);
  REQUIRE(bonds[0][0] == 1);
  REQUIRE(bonds[0][1] == 2);
  REQUIRE(bonds[0][2] == 3);
  REQUIRE(bonds[2][2] == 9);

  fs::remove(tmpFile);
}

// -- atomInSlice tests --

TEST_CASE("atomInSlice returns true for atom inside slice", "[seams_input]") {
  std::array<double, 3> lo = {0.0, 0.0, 0.0};
  std::array<double, 3> hi = {5.0, 5.0, 5.0};

  REQUIRE(sinp::atomInSlice(2.0, 3.0, 1.0, lo, hi) == true);
}

TEST_CASE("atomInSlice returns false for atom outside slice", "[seams_input]") {
  std::array<double, 3> lo = {0.0, 0.0, 0.0};
  std::array<double, 3> hi = {5.0, 5.0, 5.0};

  REQUIRE(sinp::atomInSlice(6.0, 3.0, 1.0, lo, hi) == false);
  REQUIRE(sinp::atomInSlice(1.0, 6.0, 1.0, lo, hi) == false);
  REQUIRE(sinp::atomInSlice(1.0, 1.0, 6.0, lo, hi) == false);
}

TEST_CASE("atomInSlice with equal lo/hi ignores that dimension",
          "[seams_input]") {
  // When coordLow[i] == coordHigh[i], that dimension is not filtered
  std::array<double, 3> lo = {0.0, 0.0, 0.0};
  std::array<double, 3> hi = {0.0, 0.0, 0.0};

  // Any coordinate should pass when all dims are "ignored"
  REQUIRE(sinp::atomInSlice(100.0, 200.0, 300.0, lo, hi) == true);
}

TEST_CASE("atomInSlice boundary check", "[seams_input]") {
  std::array<double, 3> lo = {1.0, 1.0, 1.0};
  std::array<double, 3> hi = {5.0, 5.0, 5.0};

  // On the boundary should be included (>=, <=)
  REQUIRE(sinp::atomInSlice(1.0, 1.0, 1.0, lo, hi) == true);
  REQUIRE(sinp::atomInSlice(5.0, 5.0, 5.0, lo, hi) == true);
}


#ifdef SEAMS_HAS_CHEMFILES
TEST_CASE("readChemfiles matches the hand-rolled LAMMPS reader", "[seams_input]") {
  // Same IDs, types and coordinates on both repo dump fixtures, including
  // the type filter. The chemfiles path loses the box origin (its cell has
  // no origin concept), so boxLow is not compared.
  struct Fixture {
    const char *path;
    int filter;
  } cases[] = {{"traj/cubic-real-7.fixture.lammpstrj", 1},
               {"traj/exampleTraj.lammpstrj", 2}};

  for (const auto &fx : cases) {
    molSys::PointCloud<molSys::Point<double>, double> hand, chem;
    hand = sinp::readLammpsTrjO(fx.path, 1, hand, fx.filter);
    chem = sinp::readChemfiles(fx.path, 1, chem, fx.filter);

    REQUIRE(hand.nop > 0);
    REQUIRE(chem.nop == hand.nop);
    for (std::size_t k = 0; k < 3; k++) {
      REQUIRE_THAT(chem.box[k],
                   Catch::Matchers::WithinAbs(hand.box[k], 1e-9));
    }
    for (std::size_t i = 0; i < static_cast<std::size_t>(hand.nop); i++) {
      REQUIRE(chem.pts[i].atomID == hand.pts[i].atomID);
      REQUIRE(chem.pts[i].type == hand.pts[i].type);
      REQUIRE_THAT(chem.pts[i].x,
                   Catch::Matchers::WithinAbs(hand.pts[i].x, 1e-9));
      REQUIRE_THAT(chem.pts[i].y,
                   Catch::Matchers::WithinAbs(hand.pts[i].y, 1e-9));
      REQUIRE_THAT(chem.pts[i].z,
                   Catch::Matchers::WithinAbs(hand.pts[i].z, 1e-9));
    }
  }
}

TEST_CASE("readLammpsTrj assigns ids when the dump has no id column",
          "[seams_input]") {
  const auto path =
      dseams_test::freshFile("dseams_test_noid.lammpstrj");
  {
    std::ofstream f(path);
    f << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n"
      << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      << "ITEM: ATOMS type x y z\n"
      << "1 1 1 1\n1 4 1 1\n1 1 5 1\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path.string(), 1, cloud);
  REQUIRE(cloud.nop == 3);
  REQUIRE(cloud.idIndexMap.size() == 3);
  REQUIRE(cloud.pts[0].atomID == 1);
  REQUIRE(cloud.pts[1].atomID == 2);
  REQUIRE(cloud.pts[2].atomID == 3);
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());
}

TEST_CASE("readLammpsTrj keeps a mol column that sits in column 0",
          "[seams_input]") {
  const auto path =
      dseams_test::freshFile("dseams_test_molfirst.lammpstrj");
  {
    std::ofstream f(path);
    f << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
      << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      << "ITEM: ATOMS mol id type x y z\n"
      << "10 1 1 1 1 1\n20 2 1 3 1 1\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path.string(), 1, cloud);
  REQUIRE(cloud.pts[0].atomID == 1);
  REQUIRE(cloud.pts[0].molID == 10);
  REQUIRE(cloud.pts[1].atomID == 2);
  REQUIRE(cloud.pts[1].molID == 20);
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());
}

TEST_CASE("readLammpsTrj sets nop from the atoms when the count overflows",
          "[seams_input]") {
  const auto path =
      dseams_test::freshFile("dseams_test_huge.lammpstrj");
  {
    std::ofstream f(path);
    f << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n999999999999\n"
      << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      << "ITEM: ATOMS id type x y z\n1 1 1 1 1\n2 1 2 1 1\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path.string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  REQUIRE(cloud.pts.size() == 2);
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());
}

TEST_CASE("readXYZ rejects a short frame", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_test_short.xyz");
  {
    std::ofstream f(path);
    f << "5\ncomment\nO 0 0 0\nO 1 0 0\n";
  }
  try {
    sinp::readXYZ(path.string());
    FAIL("a short XYZ must not come back as a frame");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()).find("truncated") != std::string::npos);
  }
  fs::remove(path);
}

TEST_CASE("readXYZ rejects a coordinate that is not a number", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_test_bad.xyz");
  {
    std::ofstream f(path);
    f << "2\ncomment\nO 0 0 0\nO foo bar baz\n";
  }
  try {
    sinp::readXYZ(path.string());
    FAIL("a bad coordinate must not come back as a frame");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()).find("not a number") != std::string::npos);
  }
  fs::remove(path);
}

TEST_CASE("readBonds drops a constant trailing 0/1 flag", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_test_ringsflag.dat");
  {
    std::ofstream f(path);
    f << "2 Bonds\n272 214 906 1361 388 1\n388 1361 1042 1548 237 1\n";
  }
  auto bonds = sinp::readBonds(path.string());
  REQUIRE(bonds.size() == 2);
  REQUIRE(bonds[0].size() == 5);
  REQUIRE(bonds[0].back() == 388);
  fs::remove(path);
}

TEST_CASE("lengths and angles of 90 degrees stay an orthorhombic dump box",
          "[seams_input]") {
  std::vector<double> box;
  std::vector<double> boxLow;
  REQUIRE(nneigh::setBoxFromLengthsAngles(box, boxLow, 10, 12, 14, 90, 90, 90));
  REQUIRE(box.size() == 3);
  REQUIRE_THAT(box[0], Catch::Matchers::WithinAbs(10, 1e-9));
  REQUIRE_THAT(box[1], Catch::Matchers::WithinAbs(12, 1e-9));
  REQUIRE_THAT(box[2], Catch::Matchers::WithinAbs(14, 1e-9));
  const double vol = nneigh::dumpVolume(box, boxLow);
  REQUIRE_THAT(vol, Catch::Matchers::WithinAbs(10 * 12 * 14, 1e-6));
}

TEST_CASE("a 60 degree gamma uses the cell volume not the bound-span product",
          "[seams_input]") {
  std::vector<double> box;
  std::vector<double> boxLow;
  REQUIRE(nneigh::setBoxFromLengthsAngles(box, boxLow, 10, 10, 10, 90, 90, 60));
  REQUIRE(box.size() == 6);
  const double vol = nneigh::dumpVolume(box, boxLow);
  const double expect = 1000.0 * std::sin(60.0 * 3.14159265358979323846 / 180.0);
  REQUIRE_THAT(vol, Catch::Matchers::WithinAbs(expect, 1e-6));
  REQUIRE(box[0] * box[1] * box[2] > vol + 1.0);
}

TEST_CASE("readChemfiles reports unreadable files without terminating",
          "[seams_input]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readChemfiles("no/such/file.lammpstrj", 1, cloud, -1);
  REQUIRE(cloud.nop == 0);
}
#endif // SEAMS_HAS_CHEMFILES

namespace {

// Keeps what is written to a stream until the end of the scope.
class Heard {
public:
  explicit Heard(std::ostream &heard) : stream(heard), terminal(heard.rdbuf(kept.rdbuf())) {}
  ~Heard() { stream.rdbuf(terminal); }
  Heard(const Heard &) = delete;
  Heard &operator=(const Heard &) = delete;
  std::string text() const { return kept.str(); }

private:
  std::ostringstream kept;
  std::ostream &stream;
  std::streambuf *terminal;
};

// What a call writes to standard error.
std::string saidBy(const std::function<void()> &call) {
  const Heard said(std::cerr);
  call();
  return said.text();
}

std::string oneDump(const std::string &atoms, int declared, const std::string &tail = "") {
  return "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n" + std::to_string(declared) +
         "\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS id type x y z\n" +
         atoms + tail;
}

void writeText(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

void writeDumpLines(const fs::path &path, int declared, int lines) {
  std::ofstream out(path);
  out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n" << declared
      << "\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      << "ITEM: ATOMS id type x y z\n";
  for (int i = 0; i < lines; ++i) {
    out << i << " 1 0 0 0\n";
  }
}

// Every number of a frame follows from the frame's own: the edges of the
// cell, x and z name the frame, y and the atom ID name the row. The columns
// `id type x y z` are read a frame at a time, those with `mol` line by line.
void writeNamedFrames(const fs::path &path, int frames, int atoms, bool mol) {
  std::string text;
  char line[128];
  for (int frame = 1; frame <= frames; ++frame) {
    text += "ITEM: TIMESTEP\n" + std::to_string(frame) + "\nITEM: NUMBER OF ATOMS\n" +
            std::to_string(atoms) + "\nITEM: BOX BOUNDS pp pp pp\n";
    for (int axis = 0; axis < 3; ++axis) {
      text += "0 " + std::to_string(1000 + frame) + "\n";
    }
    text += mol ? "ITEM: ATOMS id mol type x y z\n" : "ITEM: ATOMS id type x y z\n";
    for (int row = 0; row < atoms; ++row) {
      std::snprintf(line, sizeof line, "%d %s1 %.6f %.6f %.6f\n", 3 * row + 1,
                    mol ? "7 " : "", static_cast<double>(frame),
                    static_cast<double>(row), 0.5 * frame);
      text += line;
    }
  }
  writeText(path, text);
}

bool isNamedFrame(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                  int frame, int atoms) {
  if (cloud.nop != atoms || cloud.pts.size() != static_cast<std::size_t>(atoms) ||
      cloud.box != std::vector<double>(3, 1000.0 + frame)) {
    return false;
  }
  for (int row = 0; row < atoms; ++row) {
    const auto &pt = cloud.pts[static_cast<std::size_t>(row)];
    if (pt.atomID != 3 * row + 1 || pt.x != frame || pt.y != row || pt.z != 0.5 * frame) {
      return false;
    }
  }
  return true;
}

#ifdef SEAMS_HAS_READCON
TEST_CASE("one open readcon iterator gives the clouds of single reads",
          "[seams_input]") {
  const std::string path = "eon/tiny_multi_cuh2.con";
  std::vector<int> seen;
  sinp::forEachConFrame(path, 1, 0,
                        [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
                          seen.push_back(frame);
                          molSys::PointCloud<molSys::Point<double>, double> one;
                          one = sinp::readCon(path, frame, one);
                          REQUIRE(cloud.nop > 0);
                          REQUIRE(cloud.nop == one.nop);
                          REQUIRE(cloud.box == one.box);
                          for (int i = 0; i < cloud.nop; ++i) {
                            REQUIRE(cloud.pts[static_cast<std::size_t>(i)].x ==
                                    one.pts[static_cast<std::size_t>(i)].x);
                            REQUIRE(cloud.pts[static_cast<std::size_t>(i)].atomID ==
                                    one.pts[static_cast<std::size_t>(i)].atomID);
                          }
                        });
  REQUIRE(seen.size() >= 2);
  std::vector<int> tail;
  sinp::forEachConFrame(path, 2, 2,
                        [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &) {
                          tail.push_back(frame);
                        });
  REQUIRE(tail == std::vector<int>{2});
  std::vector<int> past;
  sinp::forEachConFrame(path, 99, 99,
                        [&](int frame, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
                          past.push_back(frame);
                          REQUIRE(cloud.nop == 0);
                        });
  REQUIRE(past == std::vector<int>{99});
}
#endif

#ifdef SEAMS_HAS_READCON
std::string conText(const char *cell, const char *angles, const char *ids) {
  return std::string("Random Number Seed\n{\"con_spec_version\":2}\n") + cell +
         "\n" + angles +
         "\n0 0\n218 0 1\n1\n2\n63.546000\nCu\nCoordinates of Component 1\n" +
         ids;
}

// A file of three frames with two atoms each. One coordinate of the second
// frame is no number.
std::string tornCon() {
  const std::string path = dseams_test::freshFile("torn.con").string();
  const auto frame = [](const char *atoms) {
    return conText("10.0\t10.0\t10.0", "90.0\t90.0\t90.0", atoms);
  };
  const auto whole = frame("   1.0    2.0    3.0 1    0\n   4.0    5.0    6.0 1    1\n");
  const auto torn = frame("   1.0    two    3.0 1    0\n   4.0    5.0    6.0 1    1\n");
  writeText(path, whole + torn + whole);
  return path;
}

// A CON frame that isNamedFrame knows. Behind the atoms stand the named
// sections, "Velocities" or "Forces", with the numbers of the atoms.
std::string namedConFrame(int frame, int atoms, const std::vector<std::string> &sections = {}) {
  std::string named;
  for (const std::string &section : sections) {
    named += named.empty() ? ",\"sections\":[" : ",";
    named += section == "Forces" ? "\"forces\"" : "\"velocities\"";
  }
  named += named.empty() ? "" : "]";
  std::string rows;
  char line[80];
  for (int row = 0; row < atoms; ++row) {
    std::snprintf(line, sizeof line, "%10.4f %10.4f %10.4f 0 %5d\n", 1.0 * frame, 1.0 * row,
                  0.5 * frame, 3 * row + 1);
    rows += line;
  }
  const std::string edge = std::to_string(1000 + frame) + ".0";
  std::string text = "Random Number Seed\n{\"con_spec_version\":2" + named + "}\n" + edge + " " +
                     edge + " " + edge + "\n90.0 90.0 90.0\n0 0\n218 0 1\n1\n" +
                     std::to_string(atoms) + "\n63.546000\nCu\nCoordinates of Component 1\n" + rows;
  for (const std::string &section : sections) {
    text += "\nCu\n" + section + " of Component 1\n" + rows;
  }
  return text;
}
#endif

} // namespace

TEST_CASE("dump and bond readers take the rejected inputs", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  molSys::PointCloud<molSys::Point<double>, double> cloud;

  const auto dup = dir / "dup.lammpstrj";
  writeText(dup, oneDump("1 1 0 0 0\n1 1 1 0 0\n", 2));
  cloud = sinp::readLammpsTrj(dup.string(), 1, cloud);
  REQUIRE(cloud.nop == 2);

  const auto junk = dir / "junk.lammpstrj";
  writeText(junk, oneDump("1 1 abc 0 0\n2 1 1 0 0\n", 2));
  cloud = sinp::readLammpsTrj(junk.string(), 1, cloud);

  const auto scaled = dir / "scaled.lammpstrj";
  writeText(scaled,
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type xu ys zs\n1 1 0.1 0.2 0.3\n");
  cloud = sinp::readLammpsTrj(scaled.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);

  int seen = 0;
  sinp::forEachLammpsFrame(dup.string(), 0, 0, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen++; });
  REQUIRE(seen == 1);
  sinp::forEachLammpsFrame(dup.string(), 4, 1, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen++; });
  REQUIRE(seen == 1);

  const auto empty = dir / "empty.lammpstrj";
  writeText(empty, "");
  REQUIRE(sinp::nLammpsFrames(empty.string()) == 0);
  const auto prose = dir / "prose.lammpstrj";
  writeText(prose, "hello\n");
  REQUIRE(sinp::nLammpsFrames(prose.string()) == 0);
  cloud = sinp::readLammpsTrj(prose.string(), 0, cloud);
  cloud = sinp::readLammpsTrj(prose.string(), 1, cloud);

  const auto tail = dir / "tail.lammpstrj";
  writeText(tail, oneDump("1 1 0 0 0\n", 1, "not a timestep\n"));
  cloud = sinp::readLammpsTrj(tail.string(), 1, cloud);
  cloud = sinp::readLammpsTrj(tail.string(), 2, cloud);

  const auto grow = dir / "grow.lammpstrj";
  writeText(grow, oneDump("1 1 0 0 0\n", 1));
  cloud = sinp::readLammpsTrj(grow.string(), 1, cloud);
  {
    std::ofstream extra(grow, std::ios::app);
    extra << "\n";
  }
  cloud = sinp::readLammpsTrj(grow.string(), 1, cloud);

  const auto flipped = dir / "flip.lammpstrj";
  writeText(flipped, oneDump("1 1 0 0 0\n", 1));
  cloud = sinp::readLammpsTrj(flipped.string(), 1, cloud);
  const auto stamp = fs::last_write_time(flipped);
  {
    std::fstream edit(flipped, std::ios::in | std::ios::out | std::ios::binary);
    edit.seekp(0);
    edit.write("JTEM: TIMESTEP", 14);
  }
  fs::last_write_time(flipped, stamp);
  cloud = sinp::readLammpsTrj(flipped.string(), 1, cloud);

  const auto asDir = dir / "subdir";
  fs::create_directory(asDir);
  cloud = sinp::readLammpsTrj(asDir.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);

  const auto bonds = dir / "bonds.dat";
  writeText(bonds, "3 Bonds\n1 2 abc\n1 2 3 0\n4 5 6 1\n");
  const auto parsed = sinp::readBonds(bonds.string());
  REQUIRE(parsed.size() == 2);

  const auto xyz = dir / "odd.xyz";
  writeText(xyz, "nope\ncomment\n");
  REQUIRE_THROWS_AS(sinp::readXYZ(xyz.string()), std::runtime_error);
  writeText(xyz, "-1\ncomment\n");
  REQUIRE_THROWS_AS(sinp::readXYZ(xyz.string()), std::runtime_error);
  writeText(xyz, "3\ncomment\n\n1 0 0 0\nO 1 0 0\n");
  REQUIRE_THROWS_AS(sinp::readXYZ(xyz.string()), std::runtime_error);
  const auto tri = dir / "tri.lammpstrj";
  writeText(tri,
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS xy xz yz pp pp pp\n0 10 0.5\n0 10 0.2\n0 10 0.1\n"
            "ITEM: ATOMS id type x y z\n1 1 1 2 3\n");
  cloud = sinp::readLammpsTrj(tri.string(), 1, cloud);
  REQUIRE(cloud.box.size() >= 6);

  sinp::dropLammpsDumpIndex(dup.string());
  fs::remove_all(dir);
}

#ifdef SEAMS_HAS_READCON
TEST_CASE("an exception of the caller ends a con range", "[seams_input]") {
  const std::string path = "eon/tiny_multi_cuh2.con";
  std::vector<int> seen;
  const auto full = [&](int frame, Cloud &) {
    seen.push_back(frame);
    throw std::runtime_error("no space is left");
  };
  REQUIRE_THROWS_WITH(sinp::forEachConFrame(path, 1, 0, full), "no space is left");
  REQUIRE(seen == std::vector<int>{1});

  // One that is no std::exception goes the same way.
  struct Stop {
    int frame;
  };
  seen.clear();
  int stopped = 0;
  try {
    sinp::forEachConFrame(path, 1, 0, [&](int frame, Cloud &) {
      seen.push_back(frame);
      throw Stop{frame};
    });
  } catch (const Stop &stop) {
    stopped = stop.frame;
  }
  REQUIRE(stopped == 1);
  REQUIRE(seen == std::vector<int>{1});
}

TEST_CASE("a con reader names the frame it cannot read", "[seams_input]") {
  const std::string path = tornCon();
  // A frame and the number of its atoms
  using Seen = std::vector<std::pair<int, int>>;
  Seen seen;
  const auto walk = [&](int first, int last) {
    seen.clear();
    sinp::forEachConFrame(path, first, last, [&](int frame, Cloud &cloud) {
      seen.emplace_back(frame, cloud.nop);
    });
  };
  REQUIRE_THROWS_WITH(walk(1, 0), Catch::Matchers::StartsWith("cannot read frame 2 of " + path +
                                                              ": line "));
  REQUIRE(seen == Seen{{1, 2}});
  walk(1, 1);
  REQUIRE(seen == Seen{{1, 2}});
  walk(3, 0);
  REQUIRE(seen == Seen{{3, 2}});
  // The first frame of a range that does not parse is one empty cloud.
  const auto first = saidBy([&] { walk(2, 3); });
  REQUIRE(seen == Seen{{2, 0}});
  REQUIRE_THAT(first, Catch::Matchers::StartsWith("cannot read frame 2 of " + path + ": line "));

  // A single read tells a frame that does not parse from one past the end,
  // also when the frame before was refused.
  Cloud cloud;
  const auto refused = saidBy([&] { cloud = sinp::readCon(path, 2, cloud); });
  REQUIRE(cloud.nop == 0);
  REQUIRE_THAT(refused, Catch::Matchers::StartsWith("cannot read frame 2 of " + path +
                                                    ": line "));
  const auto past = saidBy([&] { cloud = sinp::readCon(path, 4, cloud); });
  REQUIRE(cloud.nop == 0);
  REQUIRE(past == "Frame 4 not found in " + path + "\n");
  const auto quiet = saidBy([&] { cloud = sinp::readCon(path, 3, cloud); });
  REQUIRE(cloud.nop == 2);
  REQUIRE(quiet.empty());
}

TEST_CASE("a con frame opens or the reason goes to the caller", "[seams_input]") {
  const std::string path = tornCon();
  REQUIRE(sinp::openFrame(path, 1, -1).nop == 2);
  REQUIRE_THROWS_WITH(sinp::openFrame(path, 2, -1),
                      Catch::Matchers::StartsWith("cannot read frame 2 of " + path + ": line "));
  REQUIRE(sinp::openFrame(path, 3, -1).nop == 2);
  REQUIRE_THROWS_WITH(sinp::openFrame(path, 4, -1), "frame 4 is past the last frame in this file");
  const std::string absent = path + ".absent.con";
  REQUIRE_THROWS_WITH(sinp::openFrame(absent, 1, -1),
                      Catch::Matchers::StartsWith("cannot read frame 1 of " + absent + ": "));
  // Frames count from 1, and a number below gives an empty cloud.
  REQUIRE(sinp::openFrame(path, 0, -1).nop == 0);

  // Blank lines behind the last frame are none, also behind one that names its
  // sections.
  const std::string blank = dseams_test::freshFile("blank.con").string();
  for (const std::string tail : {"\n", "\n\n\n"}) {
    writeText(blank, namedConFrame(1, 2) + namedConFrame(2, 2, {"Velocities", "Forces"}) + tail);
    REQUIRE(isNamedFrame(sinp::openFrame(blank, 1, -1), 1, 2));
    REQUIRE(isNamedFrame(sinp::openFrame(blank, 2, -1), 2, 2));
    for (const int past : {3, 4, 7}) {
      REQUIRE_THROWS_WITH(sinp::openFrame(blank, past, -1),
                          "frame " + std::to_string(past) + " is past the last frame in this file");
    }
  }
  // A frame that the end of the file cuts off is another matter.
  writeText(blank, namedConFrame(1, 2) + namedConFrame(2, 2).substr(0, 60));
  REQUIRE_THROWS_WITH(sinp::openFrame(blank, 4, -1),
                      Catch::Matchers::StartsWith("cannot read frame 4 of " + blank + ": "));
}

TEST_CASE("a con file has the whole frames that its headers count", "[seams_input]") {
  const std::string path = dseams_test::freshFile("counted.con").string();
  const auto count = [&](const std::string &text) {
    writeText(path, text);
    const int frames = sinp::nConFrames(path);
    // Every frame that counts can be read, and none behind them.
    for (int frame = 1; frame <= frames; ++frame) {
      REQUIRE(sinp::openFrame(path, frame, -1).nop == 2);
    }
    REQUIRE_THROWS_AS(sinp::openFrame(path, frames + 1, -1), std::runtime_error);
    return frames;
  };
  const auto plain = conText("10.0\t10.0\t10.0", "90.0\t90.0\t90.0",
                             "   1.0    2.0    3.0 1    0\n   4.0    5.0    6.0 1    1\n");
  auto pushed = plain;
  pushed.insert(pushed.find("}"), ",\"sections\":[\"forces\"]");
  pushed += "\nCu\nForces of Component 1\n"
            "   0.1    0.2    0.3 1    0\n   0.4    0.5    0.6 1    1\n";
  REQUIRE(count(plain) == 1);
  REQUIRE(count(plain + pushed + plain) == 3);
  // The last frame is still being written: the file ends in its header, in its
  // atoms and in its forces.
  REQUIRE(count(plain + plain.substr(0, plain.find("218"))) == 1);
  REQUIRE(count(plain + plain.substr(0, plain.find("   4.0"))) == 1);
  REQUIRE(count(plain + pushed + pushed.substr(0, pushed.find("Forces of"))) == 2);
  // Blank lines behind the last frame.
  REQUIRE(count(plain + plain + "\n\n\n") == 2);
  REQUIRE(count(plain + pushed + "\n\n\n") == 2);
  // Atoms that cannot be read stand in a frame that counts.
  REQUIRE(sinp::nConFrames(tornCon()) == 3);
}

TEST_CASE("a con file that cannot be counted says why", "[seams_input]") {
  const std::string path = dseams_test::freshFile("uncounted.con").string();
  const auto whole = conText("10.0\t10.0\t10.0", "90.0\t90.0\t90.0",
                             "   1.0    2.0    3.0 1    0\n   4.0    5.0    6.0 1    1\n");
  auto damaged = whole;
  damaged.replace(damaged.find("2\n63.546"), 1, "two");
  writeText(path, whole + damaged + whole);
  REQUIRE_THROWS_WITH(sinp::nConFrames(path),
                      Catch::Matchers::StartsWith("cannot read frame 2 of " + path + ": line "));
  writeText(path, whole + damaged);
  REQUIRE_THROWS_WITH(sinp::nConFrames(path),
                      Catch::Matchers::StartsWith("cannot read frame 2 of " + path + ": line "));
  writeText(path, whole.substr(0, whole.find("   4.0")));
  REQUIRE_THROWS_WITH(sinp::nConFrames(path),
                      Catch::Matchers::StartsWith("cannot read frame 1 of " + path + ": "));
  writeText(path, "");
  REQUIRE_THROWS_WITH(sinp::nConFrames(path),
                      "cannot read frame 1 of " + path + ": the file has no frames");
  const std::string absent = path + ".absent.con";
  REQUIRE_THROWS_WITH(sinp::nConFrames(absent),
                      Catch::Matchers::StartsWith("cannot read frame 1 of " + absent + ": "));
}

namespace {

using dseams_test::mapsOf;
using dseams_test::settledFiles;

// A CON file with these frames, all of the same size. With 100 atoms in each it
// takes 16 of them to 64 KiB, from where on readcon maps a file.
std::string conFile(const fs::path &path, int first, int frames, int atoms) {
  std::string text;
  for (int frame = first; frame < first + frames; ++frame) {
    text += namedConFrame(frame, atoms);
  }
  writeText(path, text);
  return path.string();
}

// Whether this process has a CON file mapped so many times. A readcon with a pool
// of threads leaves none, and not every system tells.
bool mapped(const std::string &path, int times) {
  const int maps = mapsOf(path);
  return maps < 0 || maps == (readcon::rkr_has_parallel_support() == 0 ? times : 0);
}

// A frame, or the message without the name of the file.
struct Opened {
  Cloud cloud;
  std::string message;
};

Opened opened(const std::string &path, int frame) {
  Opened out;
  try {
    out.cloud = sinp::openFrame(path, frame, -1);
  } catch (const std::runtime_error &e) {
    out.message = e.what();
    if (const auto at = out.message.find(path); at != std::string::npos) {
      out.message.replace(at, path.size(), "FILE");
    }
  }
  return out;
}

std::string swapped(std::string text, const std::string &from, const std::string &to) {
  return text.replace(text.find(from), from.size(), to);
}

} // namespace

TEST_CASE("a con frame is the same whichever way its file is read", "[seams_input]") {
  constexpr int kFrames = 40;
  constexpr int kAtoms = 100;
  const std::string next = namedConFrame(41, kAtoms);
  const std::string last = namedConFrame(42, kAtoms);
  const std::string forces = namedConFrame(41, kAtoms, {"Forces"});
  const std::string both = namedConFrame(41, kAtoms, {"Velocities", "Forces"});
  std::string returns;
  for (const char letter : next) {
    returns += letter == '\n' ? "\r\n" : std::string(1, letter);
  }
  const auto persistent = [](const std::string &text) {
    return swapped(text, "}", ",\"ids_persistent\":true}");
  };
  // What stands behind the first frames, and what the next three are: a frame
  // (f), the end of the file (e) or damaged (r)
  struct Tail {
    const char *name;
    std::string text;
    const char *kinds;
  };
  const std::vector<Tail> tails = {
      {"nothing", "", "eee"},
      {"a blank line", "\n", "eee"},
      {"two frames, the first with forces", forces + last, "ffe"},
      {"two frames, the first with velocities and forces", both + last, "ffe"},
      {"a last line that does not end", next.substr(0, next.size() - 1), "fee"},
      {"blank lines behind a frame", next + "\n\n\n", "fee"},
      {"a blank line behind forces", forces + "\n", "fee"},
      {"blank lines behind forces", forces + "\n\n\n", "fee"},
      {"a coordinate that is no number", swapped(next, "   50.0000", "       two") + last, "rfe"},
      {"a frame that is still being written", next.substr(0, 2000), "rrr"},
      {"a header without its count", swapped(next, "\n100\n", "\nmany\n") + last, "rrr"},
      {"carriage returns", returns + last, "ffe"},
      {"atom IDs that do not persist as they say",
       persistent(next) + persistent(swapped(last, " 298\n", " 299\n")), "ffe"}};
  std::size_t whole = 0;
  for (const Tail &tail : tails) {
    INFO(tail.name);
    const auto dir = dseams_test::freshDir();
    const std::string path = conFile(dir / "frames.con", 1, kFrames, kAtoms);
    std::ofstream(path, std::ios::binary | std::ios::app) << tail.text;
    settledFiles({path});
    // An iterator passes more text here than the file holds, so readcon looks up
    // the frames for the next read.
    REQUIRE(isNamedFrame(sinp::openFrame(path, kFrames, -1), kFrames, kAtoms));
    REQUIRE(mapped(path, 0));
    std::string kinds;
    for (const int frame : {1, 41, 42, 43, 44, 2, kFrames}) {
      INFO("frame " << frame);
      const Opened got = opened(path, frame);
      // The first read of a file is that of an iterator.
      const std::string copy = (dir / "copy.con").string();
      fs::copy_file(path, copy);
      const Opened want = opened(copy, frame);
      fs::remove(copy);
      CHECK(got.message == want.message);
      CHECK(sameCloud(got.cloud, want.cloud));
      if (frame <= kFrames) {
        CHECK(isNamedFrame(got.cloud, frame, kAtoms));
      } else if (frame <= kFrames + 3) {
        const bool past = got.message.find("past the last frame") != std::string::npos;
        kinds += got.cloud.nop == kAtoms ? 'f' : past ? 'e' : 'r';
      }
    }
    CHECK(kinds == tail.kinds);
    // readcon refuses some of them as a whole.
    bool takes = true;
    try {
      const readcon::Trajectory frames(path, false);
      takes = frames.size() >= static_cast<std::size_t>(kFrames);
    } catch (const std::runtime_error &) {
      takes = false;
    }
    CHECK(mapped(path, takes ? 1 : 0));
    whole += takes ? 1 : 0;
    fs::remove_all(dir);
  }
  REQUIRE(whole > 0);
  REQUIRE(whole < tails.size());
}

TEST_CASE("a con frame read by number costs no pass over the file", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  // readcon reads a file of this size, and the bytes show.
  const std::string small = conFile(dir / "small.con", 1, 40, 20);
  const auto size = static_cast<long long>(fs::file_size(small));
  REQUIRE(size < 65536);
  settledFiles({small});
  const long long before = bytesRead();
  for (int k = 0; k < 50; ++k) {
    const int frame = 1 + (7 + 17 * k) % 40;
    REQUIRE(isNamedFrame(sinp::openFrame(small, frame, -1), frame, 20));
  }
  if (before >= 0 && readcon::rkr_has_parallel_support() == 0) {
    CHECK(bytesRead() - before < 5 * size);
  }

  // Of a larger one the map shows. The first frames cost no pass over a long
  // file, so none stays there.
  const std::string large = conFile(dir / "large.con", 1, 400, 100);
  settledFiles({large});
  for (int frame = 1; frame <= 10; ++frame) {
    REQUIRE(isNamedFrame(sinp::openFrame(large, frame, -1), frame, 100));
    REQUIRE(mapped(large, 0));
  }
  REQUIRE(isNamedFrame(sinp::openFrame(large, 400, -1), 400, 100));
  for (int k = 0; k < 50; ++k) {
    const int frame = 1 + (97 + 173 * k) % 400;
    REQUIRE(isNamedFrame(sinp::openFrame(large, frame, -1), frame, 100));
    // A second opening would leave a second map.
    REQUIRE(mapped(large, 1));
  }
  // readcon can write the places it found into a file beside the frames.
  CHECK_FALSE(fs::exists(large + ".rcidx"));
  CHECK_FALSE(fs::exists(small + ".rcidx"));

  // A read behind the end passes every frame.
  const std::string ended = conFile(dir / "ended.con", 1, 40, 100);
  settledFiles({ended});
  REQUIRE(opened(ended, 99).message == "frame 99 is past the last frame in this file");
  REQUIRE(isNamedFrame(sinp::openFrame(ended, 3, -1), 3, 100));
  REQUIRE(mapped(ended, 1));

  // readcon refuses a file as a whole when its last frame is cut. That costs one
  // pass, and each frame is found by its own.
  const std::string cut = conFile(dir / "cut.con", 1, 40, 20);
  fs::resize_file(cut, fs::file_size(cut) - 100);
  settledFiles({cut});
  const long long others = bytesRead();
  for (int k = 0; k < 50; ++k) {
    const int frame = 1 + (7 + 17 * k) % 39;
    REQUIRE(isNamedFrame(sinp::openFrame(cut, frame, -1), frame, 20));
  }
  if (others >= 0) {
    CHECK(bytesRead() - others < 55 * size);
  }
  fs::remove_all(dir);
}

TEST_CASE("a con file that changes on disk is opened anew", "[seams_input]") {
  constexpr int kFrames = 20;
  constexpr int kAtoms = 100;
  const auto dir = dseams_test::freshDir();
  const fs::path file = dir / "frames.con";
  const std::string path = file.string();
  const auto holds = [&](int first, int frames) {
    bool right = true;
    for (int k = 0; k < frames; ++k) {
      right = isNamedFrame(opened(path, k + 1).cloud, first + k, kAtoms) && right;
    }
    const std::string past = std::to_string(frames + 1);
    return opened(path, frames + 1).message ==
               "frame " + past + " is past the last frame in this file" &&
           right;
  };
  // The file has these frames, and one reader waits with it.
  const auto waits = [&](int first) {
    settledFiles({path});
    return holds(first, kFrames) && mapped(path, 1);
  };

  conFile(file, 100, kFrames, kAtoms);
  REQUIRE(waits(100));
  const auto size = fs::file_size(file);
  const auto time = fs::last_write_time(file);
  conFile(file, 200, kFrames, kAtoms);
  fs::last_write_time(file, time);
  REQUIRE(fs::file_size(file) == size);
  REQUIRE(holds(200, kFrames));

  REQUIRE(waits(200));
  conFile(dir / "next.con", 300, kFrames, kAtoms);
  fs::last_write_time(dir / "next.con", time);
  fs::rename(dir / "next.con", file);
  REQUIRE(holds(300, kFrames));

  REQUIRE(waits(300));
  std::ofstream(file, std::ios::binary | std::ios::app) << namedConFrame(320, kAtoms);
  REQUIRE(holds(300, kFrames + 1));

  settledFiles({path});
  REQUIRE(holds(300, kFrames + 1));
  REQUIRE(mapped(path, 1));
  fs::resize_file(file, namedConFrame(300, kAtoms).size());
  REQUIRE(holds(300, 1));

  conFile(file, 400, kFrames, kAtoms);
  REQUIRE(waits(400));
  fs::remove(file);
  REQUIRE(opened(path, 1).message.starts_with("cannot read frame 1 of FILE: "));
  REQUIRE(mapped(path, 0));

  // Two versions that follow each other at once can have the same stamp.
  int stale = 0;
  for (int k = 0; k < 50; ++k) {
    const int first = k % 2 == 0 ? 500 : 600;
    conFile(file, first, kFrames, kAtoms);
    stale += holds(first, kFrames) ? 0 : 1;
  }
  REQUIRE(stale == 0);
  fs::remove_all(dir);
}

TEST_CASE("forked readers of a con file get the frames they ask for", "[seams_input]") {
  constexpr int kFrames = 60;
  constexpr int kAtoms = 100;
  const auto dir = dseams_test::freshDir();
  const std::string path = conFile(dir / "frames.con", 1, kFrames, kAtoms);
  settledFiles({path});
  const auto wrongReads = [&](int first) {
    int wrong = 0;
    for (int k = 0; k < 200; ++k) {
      const int frame = 1 + (first + 37 * k) % kFrames;
      wrong += isNamedFrame(sinp::openFrame(path, frame, -1), frame, kAtoms) ? 0 : 1;
    }
    return wrong;
  };
  REQUIRE(wrongReads(0) == 0);
  REQUIRE(mapped(path, 1));
  std::vector<pid_t> children;
  for (int child = 1; child <= 4; ++child) {
    const pid_t pid = ::fork();
    REQUIRE(pid >= 0);
    if (pid == 0) {
      // A child that waits for a thread or a lock of its parent ends by the signal.
      ::alarm(60);
      int wrong = 255;
      try {
        wrong = mapped(path, 0) ? 0 : 1;
        wrong += wrongReads(11 * child);
        wrong = std::min(wrong + (mapped(path, 1) ? 0 : 1), 100);
      } catch (...) {
      }
      ::_exit(wrong);
    }
    children.push_back(pid);
  }
  // The parent closed its reader before the first of them.
  CHECK(mapped(path, 0));
  CHECK(wrongReads(5) == 0);
  for (const pid_t pid : children) {
    int status = 0;
    REQUIRE(::waitpid(pid, &status, 0) == pid);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
  }
  fs::remove_all(dir);
}

TEST_CASE("threads read frames of one con file side by side", "[seams_input]") {
  constexpr int kFrames = 60;
  constexpr int kAtoms = 100;
  const auto dir = dseams_test::freshDir();
  const std::string path = conFile(dir / "frames.con", 1, kFrames, kAtoms);
  settledFiles({path});
  std::atomic<int> wrong{0};
  std::vector<std::thread> team;
  for (int t = 0; t < 4; ++t) {
    team.emplace_back([&, t] {
      for (int k = 0; k < 2 * kFrames; ++k) {
        const int frame = 1 + (7 * t + 37 * k) % kFrames;
        wrong += isNamedFrame(opened(path, frame).cloud, frame, kAtoms) ? 0 : 1;
      }
    });
  }
  for (std::thread &one : team) {
    one.join();
  }
  CHECK(wrong.load() == 0);
  CHECK(mapsOf(path) <= static_cast<int>(team.size()));
  fs::remove_all(dir);
}

TEST_CASE("a packed con file does not stay unpacked", "[seams_input]") {
  constexpr int kFrames = 40;
  constexpr int kAtoms = 100;
  const auto dir = dseams_test::freshDir();
  const std::string path = (dir / "packed.con").string();
  {
    readcon::ConFrameWriter out(path, readcon::ConFrameWriter::Compression::Gzip);
    out.extend(readcon::read_all_frames(conFile(dir / "plain.con", 1, kFrames, kAtoms)));
  }
  const auto size = static_cast<long long>(fs::file_size(path));
  REQUIRE(size < static_cast<long long>(fs::file_size(dir / "plain.con")) / 2);
  settledFiles({path});
  const long long before = bytesRead();
  for (int k = 0; k < 50; ++k) {
    const int frame = 1 + (7 + 17 * k) % kFrames;
    REQUIRE(isNamedFrame(sinp::openFrame(path, frame, -1), frame, kAtoms));
  }
  // Every read unpacks the file again.
  if (before >= 0) {
    CHECK(bytesRead() - before > 40 * size);
  }
  fs::remove_all(dir);
}

TEST_CASE("con cells and the corpus errors", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const char *atoms = "   1.0    2.0    3.0 1    0\n   4.0    5.0    6.0 1    1\n";
  const auto good = dir / "good.con";
  writeText(good, conText("10.0\t10.0\t10.0", "90.0\t90.0\t90.0", atoms));
  cloud = sinp::readCon(good.string(), 0, cloud);
  REQUIRE(cloud.nop == 0);
  cloud = sinp::readCon(good.string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  cloud = sinp::readCon(good.string(), 9, cloud);
  REQUIRE(cloud.nop == 0);
  cloud = sinp::readCon((dir / "missing.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  writeText(dir / "zero.con", conText("0.0\t0.0\t0.0", "90.0\t90.0\t90.0", atoms));
  cloud = sinp::readCon((dir / "zero.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  writeText(dir / "bzero.con", conText("10.0\t0.0\t10.0", "90.0\t90.0\t90.0", atoms));
  cloud = sinp::readCon((dir / "bzero.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  writeText(dir / "czero.con", conText("10.0\t10.0\t0.0", "90.0\t90.0\t90.0", atoms));
  cloud = sinp::readCon((dir / "czero.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  writeText(dir / "empty.con",
            "Random Number Seed\n{\"con_spec_version\":2}\n10.0\t10.0\t10.0\n"
            "90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n0\n63.546000\nCu\n"
            "Coordinates of Component 1\n");
  cloud = sinp::readCon((dir / "empty.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  writeText(dir / "one.con",
            "Random Number Seed\n{\"con_spec_version\":2}\n10.0\t10.0\t10.0\n"
            "90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n1\n63.546000\nCu\n"
            "Coordinates of Component 1\n   1.0    2.0    3.0 1    0\n");
  cloud = sinp::readCon((dir / "one.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE(cloud.pts[0].x == 1.0);
  writeText(dir / "flat.con", conText("10.0\t10.0\t10.0", "90.0\t90.0\t0.0", atoms));
  cloud = sinp::readCon((dir / "flat.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  writeText(dir / "shear.con", conText("10.0\t10.0\t10.0", "90.0\t0.0\t90.0", atoms));
  cloud = sinp::readCon((dir / "shear.con").string(), 1, cloud);
  REQUIRE(cloud.nop == 2);
  writeText(dir / "tilt.con", conText("10.0\t10.0\t10.0", "80.0\t75.0\t70.0", atoms));
  cloud = sinp::readCon((dir / "tilt.con").string(), 1, cloud);
  REQUIRE(cloud.box.size() >= 6);

#ifdef SEAMS_HAS_READCON_DB
  const auto corpus = dir / "corpus";
  fs::create_directories(corpus);
  REQUIRE(sinp::ingestConCorpus(corpus.string(), 1, good.string()) > 0);
  REQUIRE(sinp::ingestConCorpus(corpus.string(), 2, good.string()) > 0);
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  REQUIRE(cloud.nop == 2);
  cloud = sinp::readConCorpus(corpus.string(), "Cu", "", 2, cloud);
  cloud = sinp::readConCorpus(corpus.string(), "", "", 9, cloud);
  REQUIRE(cloud.nop == 0);
  REQUIRE(sinp::ingestConCorpus(corpus.string(), 3, (dir / "missing.con").string()) < 0);
  const auto blocker = dir / "not-a-dir";
  writeText(blocker, "x");
  REQUIRE(sinp::ingestConCorpus(blocker.string(), 1, good.string()) < 0);
  cloud = sinp::readConCorpus(blocker.string(), "", "", 1, cloud);
  cloud = sinp::readConCorpus((dir / "no-such-corpus").string(), "", "", 1, cloud);
  cloud = sinp::readConCorpus(corpus.string(), "", "", 0, cloud);
  cloud = sinp::readConCorpus(corpus.string(), "Cu", "", 1, cloud);
  writeText(corpus / "shards.json", "{}\n");
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  writeText(corpus / "shards.json", "{\"n_shards\"}\n");
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  writeText(corpus / "shards.json", "{\"n_shards\": 0}\n");
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  writeText(corpus / "shards.json", "{\"n_shards\": 9000}\n");
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  writeText(corpus / "shards.json", "{\"n_shards\": 1}\n");
  fs::create_directories(corpus / "shard_0000");
  writeText(corpus / "shard_0000" / "data.mdb", "");
  cloud = sinp::readConCorpus(corpus.string(), "", "H2", 4, cloud);
#endif
  fs::remove_all(dir);
}
#endif

TEST_CASE("a dump without a timestep and a raced missing frame",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const auto blank = dir / "blank.lammpstrj";
  writeText(blank, "this file has no timestep header\n");
  cloud = sinp::readLammpsTrj(blank.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  cloud = sinp::readLammpsTrj((dir / "as-dir").string(), 1, cloud);
  fs::create_directories(dir / "as-dir");
  cloud = sinp::readLammpsTrj((dir / "as-dir").string(), 1, cloud);
  cloud = sinp::readLammpsTrj("/proc/self/mem", 1, cloud);
  const auto empty = dir / "empty.lammpstrj";
  writeText(empty, "");
  cloud = sinp::readLammpsTrj(empty.string(), 1, cloud);

  const auto dump = dir / "race.lammpstrj";
  std::string body =
      "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3000\n"
      "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      "ITEM: ATOMS id type x y z\n";
  body.reserve(body.size() + 3000 * 16);
  for (int i = 0; i < 3000; ++i) {
    body += std::to_string(i);
    body += " 1 0 0 0\n";
  }
  writeText(dump, body);
  std::atomic<bool> go{true};
  std::thread worker([&] {
    // A raced dump may throw. The exception has to stay in this thread.
    try {
      molSys::PointCloud<molSys::Point<double>, double> local;
      while (go.load()) {
        local = sinp::readLammpsTrj(dump.string(), 1, local);
      }
    } catch (const std::exception &) {
    }
  });
  try {
    for (int i = 0; i < 200; ++i) {
      cloud = sinp::readLammpsTrj(dump.string(), 0, cloud);
      cloud = sinp::readLammpsTrj(dump.string(), 9, cloud);
    }
    fs::remove(dump);
    for (int i = 0; i < 50; ++i) {
      cloud = sinp::readLammpsTrj(dump.string(), 1, cloud);
    }
  } catch (const std::exception &) {
  }
  go.store(false);
  worker.join();
  REQUIRE(cloud.nop == 0);
  const auto flicker = dir / "flicker.lammpstrj";
  writeText(flicker, body);
  std::atomic<bool> spin{true};
  std::thread remover([&] {
    try {
      while (spin.load()) {
        fs::remove(flicker);
        writeText(flicker, body);
      }
    } catch (const std::exception &) {
    }
  });
  try {
    for (int i = 0; i < 2000; ++i) {
      cloud = sinp::readLammpsTrj(flicker.string(), 1, cloud);
    }
  } catch (const std::exception &) {
  }
  spin.store(false);
  remover.join();
  std::atomic<bool> spinFrames{true};
  std::thread frameRemover([&] {
    try {
      while (spinFrames.load()) {
        fs::remove(flicker);
        writeText(flicker, body);
      }
    } catch (const std::exception &) {
    }
  });
  for (int i = 0; i < 2000; ++i) {
    sinp::dropLammpsDumpIndex(flicker.string());
    REQUIRE(sinp::nLammpsFrames(flicker.string()) >= 0);
  }
  spinFrames.store(false);
  frameRemover.join();
  REQUIRE(sinp::nLammpsFrames("/proc/kcore") == 0);
  REQUIRE(sinp::nLammpsFrames("/proc/self/pagemap") == 0);
  std::atomic<bool> hold{true};
  std::thread holder([&] {
    try {
      molSys::PointCloud<molSys::Point<double>, double> local;
      while (hold.load()) {
        local = sinp::readLammpsTrj(dump.string(), 1, local);
      }
    } catch (const std::exception &) {
    }
  });
  writeText(dump, body);
  try {
    for (int i = 0; i < 4000; ++i) {
      if (i == 50) {
        fs::remove(dump);
      }
      cloud = sinp::readLammpsTrj(dump.string(), 9, cloud);
    }
  } catch (const std::exception &) {
  }
  hold.store(false);
  holder.join();
  fs::remove_all(dir);
}

TEST_CASE("a signal during the index is retried and a short read stops",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "alarm.lammpstrj";
  writeDumpLines(dump, 80000, 80000);
  const auto path = dump.string();
  struct Handler {
    static void onAlarm(int) {}
  };
  const auto previous = std::signal(SIGALRM, &Handler::onAlarm);
  struct itimerval tick {};
  tick.it_interval.tv_usec = 200;
  tick.it_value.tv_usec = 200;
  REQUIRE(::setitimer(ITIMER_REAL, &tick, nullptr) == 0);
  std::atomic<bool> go{true};
  std::thread shrinker([&] {
    while (go.load()) {
      // The alarm can interrupt the call; the next round empties the file then.
      if (::truncate(path.c_str(), 0) == 0) {
        writeDumpLines(dump, 40, 40);
      }
    }
  });
  int frames = -1;
  for (int i = 0; i < 40; ++i) {
    frames = sinp::nLammpsFrames(path);
    REQUIRE(frames >= 0);
    REQUIRE(frames <= 1);
  }
  go.store(false);
  shrinker.join();
  tick = {};
  REQUIRE(::setitimer(ITIMER_REAL, &tick, nullptr) == 0);
  std::signal(SIGALRM, previous);
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a file with no timestep is not a dump", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "note.lammpstrj";
  writeText(dump, "not a dump\n");
  REQUIRE(sinp::nLammpsFrames(dump.string()) == 0);
  sinp::dropLammpsDumpIndex(dump.string());
  fs::remove_all(dir);
}

TEST_CASE("a dump truncated to nothing reports no frames", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "tail.lammpstrj";
  writeDumpLines(dump, 4, 4);
  const auto path = dump.string();
  REQUIRE(sinp::nLammpsFrames(path) == 1);
  REQUIRE(::truncate(path.c_str(), 0) == 0);
  REQUIRE(sinp::nLammpsFrames(path) == 0);
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("an empty dump reports no frames", "[seams_input]") {
  const auto path = dseams_test::freshFile("empty.lammpstrj");
  {
    std::ofstream out(path);
  }
  REQUIRE(sinp::nLammpsFrames(path.string()) == 0);
}

TEST_CASE("replacing a dump during the index does not fault",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "replace.lammpstrj";
  std::string body =
      "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n40\n"
      "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
      "ITEM: ATOMS id type x y z\n";
  for (int i = 0; i < 40; ++i) {
    body += std::to_string(i);
    body += " 1 0 0 0\n";
  }
  writeText(dump, body);
  std::atomic<bool> go{true};
  std::thread indexer([&] {
    while (go.load()) {
      sinp::dropLammpsDumpIndex(dump.string());
      REQUIRE(sinp::nLammpsFrames(dump.string()) >= 0);
      molSys::PointCloud<molSys::Point<double>, double> local;
      local = sinp::readLammpsTrj(dump.string(), 1, local);
    }
  });
  for (int i = 0; i < 300; ++i) {
    fs::remove(dump);
    writeText(dump, body);
  }
  go.store(false);
  indexer.join();
  sinp::dropLammpsDumpIndex(dump.string());
  const int frames = sinp::nLammpsFrames(dump.string());
  REQUIRE(frames >= 0);
  fs::remove_all(dir);
}

TEST_CASE("a short dump unlinked during the read is not finished",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "short.lammpstrj";
  writeDumpLines(dump, 200000, 80000);
  const auto path = dump.string();
  std::atomic<bool> saw{false};
  std::thread unlinker([&] {
    for (int i = 0; i < 2000000 && !saw.load(); ++i) {
      if (fdsForPath(path).size() >= 1) {
        fs::remove(dump);
        saw.store(true);
        return;
      }
    }
  });
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  unlinker.join();
  REQUIRE(saw);
  REQUIRE(cloud.nop == 80000);
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a finished short dump names the missing atoms", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "short.lammpstrj";
  writeDumpLines(dump, 4, 1);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  REQUIRE_THROWS_WITH(
      sinp::readLammpsTrj(dump.string(), 1, cloud),
      "LAMMPS dump frame is truncated: expected 4 atoms, read 1.");
  sinp::dropLammpsDumpIndex(dump.string());
  fs::remove_all(dir);
}

TEST_CASE("an atom row past the field cap is still one row", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "wide.lammpstrj";
  std::string row = "1 1";
  for (int i = 0; i < 40; ++i) {
    row += " 0";
  }
  writeText(dump,
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z\n" +
                row + "\n");
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(dump.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE(cloud.pts.size() == 1);
  sinp::dropLammpsDumpIndex(dump.string());
  fs::remove_all(dir);
}

TEST_CASE("readers survive a dump rewritten under them", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "stress.lammpstrj";
  writeDumpLines(dump, 2000, 2000);
  const auto path = dump.string();
  std::atomic<bool> go{true};
  std::atomic<int> reads{0};
  std::vector<std::thread> readers;
  for (int n = 0; n < 4; ++n) {
    readers.emplace_back([&] {
      try {
        molSys::PointCloud<molSys::Point<double>, double> local;
        while (go.load()) {
          local = sinp::readLammpsTrj(path, 1, local);
          reads.fetch_add(1);
        }
      } catch (const std::exception &) {
        reads.fetch_add(1);
      }
    });
  }
  const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(200);
  while (std::chrono::steady_clock::now() < until) {
    writeDumpLines(dump, 2000, 2000);
  }
  go.store(false);
  for (auto &th : readers) {
    th.join();
  }
  REQUIRE(reads.load() > 0);
  const auto finished = dir / "finished.lammpstrj";
  writeDumpLines(finished, 3, 1);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  REQUIRE_THROWS_WITH(
      sinp::readLammpsTrj(finished.string(), 1, cloud),
      "LAMMPS dump frame is truncated: expected 3 atoms, read 1.");
  sinp::dropLammpsDumpIndex(path);
  sinp::dropLammpsDumpIndex(finished.string());
  fs::remove_all(dir);
}

TEST_CASE("a second reader closes a clone that is no longer a timestep",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "clone.lammpstrj";
  writeDumpLines(dump, 180000, 180000);
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 180000);
  struct stat st {};
  REQUIRE(::stat(path.c_str(), &st) == 0);
  std::atomic<bool> go{true};
  std::thread holder([&] {
    try {
      molSys::PointCloud<molSys::Point<double>, double> local;
      while (go.load()) {
        local = sinp::readLammpsTrj(path, 1, local);
      }
    } catch (const std::exception &) {
    }
  });
  std::this_thread::sleep_for(std::chrono::milliseconds(30));
  const int w = ::open(path.c_str(), O_WRONLY);
  REQUIRE(w >= 0);
  const char junk[] = "NOT A TIMESTEP!\n";
  REQUIRE(::pwrite(w, junk, sizeof junk - 1, 0) ==
          static_cast<ssize_t>(sizeof junk - 1));
  ::close(w);
  struct timespec ts[2];
#ifdef __APPLE__
  ts[0] = st.st_atimespec;
  ts[1] = st.st_mtimespec;
#else
  ts[0] = st.st_atim;
  ts[1] = st.st_mtim;
#endif
  REQUIRE(::utimensat(AT_FDCWD, path.c_str(), ts, 0) == 0);
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 0);
  go.store(false);
  holder.join();
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("forked readers of one dump get the frames they ask for",
          "[seams_input]") {
  constexpr int kFrames = 60;
  constexpr int kAtoms = 300;
  constexpr int kReads = 400;
  const auto dir = dseams_test::freshDir();
  for (const bool mol : {false, true}) {
    INFO((mol ? "id mol type x y z" : "id type x y z"));
    const auto dump = dir / (mol ? "mol.lammpstrj" : "plain.lammpstrj");
    writeNamedFrames(dump, kFrames, kAtoms, mol);
    const auto path = dump.string();
    const auto wrongReads = [&path](int first) {
      molSys::PointCloud<molSys::Point<double>, double> own;
      int wrong = 0;
      for (int k = 0; k < kReads; ++k) {
        const int frame = 1 + (first + 37 * k) % kFrames;
        own = sinp::readLammpsTrj(path, frame, own);
        wrong += isNamedFrame(own, frame, kAtoms) ? 0 : 1;
      }
      return wrong;
    };
    // The first read opens the dump, so every child inherits it open.
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    cloud = sinp::readLammpsTrj(path, 1, cloud);
    REQUIRE(isNamedFrame(cloud, 1, kAtoms));
    std::vector<pid_t> children;
    for (int child = 1; child <= 4; ++child) {
      const pid_t pid = ::fork();
      REQUIRE(pid >= 0);
      if (pid == 0) {
        int wrong = 255;
        try {
          wrong = std::min(wrongReads(11 * child), 100);
        } catch (...) {
        }
        ::_exit(wrong);
      }
      children.push_back(pid);
    }
    CHECK(wrongReads(0) == 0);
    for (const pid_t pid : children) {
      int status = 0;
      REQUIRE(::waitpid(pid, &status, 0) == pid);
      REQUIRE(WIFEXITED(status));
      CHECK(WEXITSTATUS(status) == 0);
    }
    sinp::dropLammpsDumpIndex(path);
  }
  fs::remove_all(dir);
}

TEST_CASE("a frame read by number costs its own bytes", "[seams_input]") {
  constexpr int kFrames = 400;
  constexpr int kAtoms = 600;
  const auto dir = dseams_test::freshDir();
  for (const bool mol : {false, true}) {
    INFO((mol ? "id mol type x y z" : "id type x y z"));
    const auto dump = dir / (mol ? "mol.lammpstrj" : "plain.lammpstrj");
    writeNamedFrames(dump, kFrames, kAtoms, mol);
    const auto path = dump.string();
    const auto whole = static_cast<long long>(fs::file_size(dump));
    REQUIRE(whole > 8000000);
    // The count is one pass over the file and leaves the place of every
    // frame. What follows seeks.
    REQUIRE(sinp::nLammpsFrames(path) == kFrames);
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    long long before = bytesRead();
    for (int k = 0; k < 50; ++k) {
      const int frame = 1 + (97 + 173 * k) % kFrames;
      cloud = sinp::readLammpsTrj(path, frame, cloud);
      REQUIRE(isNamedFrame(cloud, frame, kAtoms));
    }
    if (before >= 0) {
      CHECK(bytesRead() - before < whole);
    }
    before = bytesRead();
    for (int frame = 1; frame <= kFrames; ++frame) {
      cloud = sinp::readLammpsTrj(path, frame, cloud);
      REQUIRE(isNamedFrame(cloud, frame, kAtoms));
    }
    if (before >= 0) {
      CHECK(bytesRead() - before < 2 * whole);
    }
    sinp::dropLammpsDumpIndex(path);
  }
  fs::remove_all(dir);
}

TEST_CASE("a frame is found wherever its first line falls in the file",
          "[seams_input]") {
  // The index looks at the file in windows of 2^20 bytes, and a first line
  // can begin in one window and end in the next.
  constexpr std::size_t kWindow = std::size_t{1} << 20;
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "border.lammpstrj";
  const auto path = dump.string();
  const std::string frame = oneDump("", 0);
  for (std::size_t back = 0; back <= 16; ++back) {
    INFO("the second frame begins " << back << " bytes before the border");
    std::string text = frame;
    text.append(kWindow - back - frame.size() - 1, 'x');
    writeText(dump, text + "\n" + frame);
    sinp::dropLammpsDumpIndex(path);
    CHECK(sinp::nLammpsFrames(path) == 2);
    // The same words inside a line are no frame.
    writeText(dump, text + "x" + frame);
    sinp::dropLammpsDumpIndex(path);
    CHECK(sinp::nLammpsFrames(path) == 1);
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a frame of uneven lines is read whole and once", "[seams_input]") {
  constexpr int kAtoms = 3000;
  struct Shape {
    const char *name;
    std::function<std::size_t(std::size_t)> blanks; // before the last number
    const char *newline;
  };
  const std::vector<Shape> shapes = {
      {"even lines", [](std::size_t) { return 0; }, "\n"},
      {"lines that grow", [](std::size_t row) { return row / 20; }, "\n"},
      {"long lines first", [](std::size_t row) { return row < 50 ? 1500 : 0; }, "\n"},
      {"one line longer than two pages",
       [](std::size_t row) { return row == 1700 ? 9000 : 0; }, "\n"},
      {"carriage returns", [](std::size_t row) { return row % 7; }, "\r\n"}};
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "uneven.lammpstrj";
  const auto path = dump.string();
  for (const Shape &shape : shapes) {
    INFO(shape.name);
    std::string frame = std::string("ITEM: TIMESTEP") + shape.newline + "0" + shape.newline +
                        "ITEM: NUMBER OF ATOMS" + shape.newline + std::to_string(kAtoms) +
                        shape.newline + "ITEM: BOX BOUNDS pp pp pp" + shape.newline;
    for (int axis = 0; axis < 3; ++axis) {
      frame += std::string("0 9000") + shape.newline;
    }
    frame += std::string("ITEM: ATOMS id type x y z") + shape.newline;
    for (std::size_t row = 0; row < static_cast<std::size_t>(kAtoms); ++row) {
      const auto at = std::to_string(row);
      frame += at + " 1 " + at + ".25 " + at + ".5";
      frame.append(shape.blanks(row), ' ');
      frame += " " + at + ".75" + shape.newline;
    }
    // The last line of the file has no newline.
    std::string text = frame + frame;
    text.resize(text.size() - std::string(shape.newline).size());
    writeText(dump, text);
    sinp::dropLammpsDumpIndex(path);
    for (int number = 1; number <= 2; ++number) {
      INFO("frame " << number);
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      const long long before = bytesRead();
      cloud = sinp::readLammpsTrj(path, number, cloud);
      // The file ends with the second frame, so nothing past the frame can
      // have been read with it. A reader that gives up and leaves the frame
      // to the next one reads it twice.
      if (before >= 0 && number == 2) {
        CHECK(2 * (bytesRead() - before) < 3 * static_cast<long long>(frame.size()));
      }
      REQUIRE(cloud.nop == kAtoms);
      REQUIRE(cloud.pts.size() == static_cast<std::size_t>(kAtoms));
      CHECK(cloud.box == std::vector<double>(3, 9000.0));
      int wrong = 0;
      for (int row = 0; row < kAtoms; ++row) {
        const auto &pt = cloud.pts[static_cast<std::size_t>(row)];
        wrong += pt.atomID == row && pt.type == 1 && pt.x == row + 0.25 && pt.y == row + 0.5 &&
                         pt.z == row + 0.75
                     ? 0
                     : 1;
      }
      CHECK(wrong == 0);
    }
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a line between two frames ends no trajectory", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "between.lammpstrj";
  const auto path = dump.string();
  for (const bool mol : {false, true}) {
    for (const std::string between : {"\n", "\n\n", "# continued\n"}) {
      INFO((mol ? "id mol type x y z" : "id type x y z") << ", between: " << between);
      writeNamedFrames(dump, 3, 20, mol);
      std::ifstream in(dump);
      std::string text((std::istreambuf_iterator<char>(in)), {});
      in.close();
      for (auto at = text.find("ITEM: TIMESTEP", 1); at != std::string::npos;
           at = text.find("ITEM: TIMESTEP", at + between.size() + 1)) {
        text.insert(at, between);
      }
      writeText(dump, text + between);
      sinp::dropLammpsDumpIndex(path);
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      for (int frame = 1; frame <= 3; ++frame) {
        INFO("frame " << frame);
        cloud = sinp::readLammpsTrj(path, frame, cloud);
        CHECK(isNamedFrame(cloud, frame, 20));
      }
      // There is no fourth one, and asking for it leaves the others in place.
      cloud = sinp::readLammpsTrj(path, 4, cloud);
      CHECK(cloud.nop == 0);
      CHECK(sinp::nLammpsFrames(path) == 3);
      cloud = sinp::readLammpsTrj(path, 3, cloud);
      CHECK(isNamedFrame(cloud, 3, 20));
    }
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("the atoms of a dump frame end at the next item", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "items.lammpstrj";
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  for (const bool mol : {false, true}) {
    // What dump_modify writes in front of a frame.
    for (const std::string item : {"ITEM: TIME\n0.5\n", "ITEM: UNITS\nmetal\n"}) {
      INFO((mol ? "id mol type x y z" : "id type x y z") << ", then " << item);
      writeNamedFrames(dump, 2, 20, mol);
      std::ifstream in(dump);
      std::string text((std::istreambuf_iterator<char>(in)), {});
      in.close();
      const auto second = text.find("ITEM: TIMESTEP", 1);
      text.insert(second, item);
      writeText(dump, text);
      sinp::dropLammpsDumpIndex(path);
      const auto said = saidBy([&] {
        for (int frame = 1; frame <= 2; ++frame) {
          cloud = sinp::readLammpsTrj(path, frame, cloud);
          CHECK(isNamedFrame(cloud, frame, 20));
        }
      });
      CHECK(said.empty());

      // The same file without the last atom of its first frame.
      const auto lastRow = text.rfind('\n', second - 2) + 1;
      writeText(dump, text.substr(0, lastRow) + text.substr(second));
      sinp::dropLammpsDumpIndex(path);
      const std::string reason = "LAMMPS dump frame is truncated: expected 20 atoms, read 19.";
      CHECK_THROWS_WITH(sinp::readLammpsTrj(path, 1, cloud), reason);
      CHECK_THROWS_WITH(sinp::readLammpsTrjO(path, 1, cloud, 1), reason);
      cloud = sinp::readLammpsTrj(path, 2, cloud);
      CHECK(isNamedFrame(cloud, 2, 20));
    }
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

namespace {

// What stands in a column of atom line `row`. The ID and the coordinates are
// those of frame 1 of writeNamedFrames.
std::string inColumn(const std::string &name, int row) {
  if (name == "id") {
    return std::to_string(3 * row + 1);
  }
  if (name == "type") {
    return std::to_string(1 + row % 2);
  }
  if (name == "mol") {
    return "7";
  }
  if (name == "element") {
    return row % 2 == 0 ? "O" : "2H";
  }
  if (name == "x") {
    return "1";
  }
  if (name == "y") {
    return std::to_string(row);
  }
  return name == "z" ? "0.5" : "-0.82";
}

// A frame with these columns. `atomLines` replaces its atom lines.
std::string columnFrame(const std::string &columns, int atoms,
                        const std::string &atomLines = "") {
  std::string text = "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n" + std::to_string(atoms) +
                     "\nITEM: BOX BOUNDS pp pp pp\n0 1001\n0 1001\n0 1001\nITEM: ATOMS " +
                     columns + " \n";
  for (int row = 0; atomLines.empty() && row < atoms; ++row) {
    std::istringstream names(columns);
    for (std::string name; names >> name;) {
      text += inColumn(name, row) + " ";
    }
    text += "\n";
  }
  return text + atomLines;
}

} // namespace

TEST_CASE("a dump column keeps its place whatever stands in front of it", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "columns.lammpstrj";
  const auto path = dump.string();
  const int atoms = 20;
  std::string wide = "id type";
  for (int i = 0; i < 40; ++i) {
    wide += " q";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  for (const std::string &columns :
       {std::string("id type element x y z"), std::string("id type element x y z q"),
        std::string("id element type x y z q"), std::string("element id type x y z q"),
        std::string("id mol type element x y z"), std::string("id type x y z element"),
        std::string("x y z element type id"), wide + " x y z"}) {
    INFO(columns);
    writeText(dump, columnFrame(columns, atoms));
    sinp::dropLammpsDumpIndex(path);
    const auto said = saidBy([&] { cloud = sinp::readLammpsTrj(path, 1, cloud); });
    CHECK(said == "");
    REQUIRE(isNamedFrame(cloud, 1, atoms));
    const bool mol = columns.find("mol") != std::string::npos;
    for (int row = 0; row < atoms; ++row) {
      const auto &pt = cloud.pts[static_cast<std::size_t>(row)];
      CHECK(pt.type == 1 + row % 2);
      CHECK(pt.molID == (mol ? 7 : pt.atomID));
    }
    cloud = sinp::readLammpsTrjO(path, 1, cloud, 2);
    REQUIRE(cloud.nop == atoms / 2);
    CHECK(cloud.pts[1].atomID == 10);
    CHECK(cloud.pts[1].y == 3.0);
  }

  // Other ways to write a number: with its sign, and a type with a point.
  for (const std::string row : {"+1 +1 +1.0 +0 +.5\n", "1 1.0 1 0 0.5\n"}) {
    INFO(row);
    writeText(dump, columnFrame("id type x y z", 1, row));
    sinp::dropLammpsDumpIndex(path);
    const auto said = saidBy([&] { cloud = sinp::readLammpsTrj(path, 1, cloud); });
    CHECK(said == "");
    REQUIRE(isNamedFrame(cloud, 1, 1));
    CHECK(cloud.pts[0].type == 1);
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("an atom line that lacks a number is left out and named", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "lines.lammpstrj";
  const auto path = dump.string();
  const std::string about = "Warning: frame 2 of " + path + ": ";
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  for (const bool mol : {false, true}) {
    const std::string columns = mol ? "id type x y z mol" : "id type x y z";
    const std::string behind = mol ? " 7\n" : "\n";
    const std::vector<std::pair<std::string, std::string>> bad = {
        {"4 1 1 five 0.5", "holds \"five\" in column y"},
        {"4 1 1 1 0.5abc", "holds \"0.5abc\" in column z"},
        {"4 O 1 1 0.5", "holds \"O\" in column type"},
        {"4.5 1 1 1 0.5", "holds \"4.5\" in column id"},
        {"3000000000 1 1 1 0.5", "holds \"3000000000\" in column id"},
        {"4 " + std::string(60, 'a') + " 1 1 0.5",
         "holds \"" + std::string(40, 'a') + "\" in column type"}};
    for (const auto &[line, reason] : bad) {
      INFO(columns << ", " << line);
      writeText(dump, columnFrame(columns, 4) +
                          columnFrame(columns, 4,
                                      "1 1 1 0 0.5" + behind + line + behind + "7 1 1 2 0.5" +
                                          behind + "10 1 1 3 0.5" + behind));
      sinp::dropLammpsDumpIndex(path);
      const std::string wanted =
          about + "expected 4 atoms, read 3. The first line left out " + reason + ".\n";
      CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 1, cloud); }) == "");
      CHECK(isNamedFrame(cloud, 1, 4));
      CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 2, cloud); }) == wanted);
      REQUIRE(cloud.nop == 3);
      CHECK(cloud.pts[1].atomID == 7);
      CHECK(cloud.pts[1].y == 2.0);
      CHECK(saidBy([&] { cloud = sinp::readLammpsTrjO(path, 2, cloud, 1); }) == wanted);
      CHECK(cloud.nop == 3);
    }

    INFO(columns << ", a line that ends early");
    writeText(dump, columnFrame(columns, 2) +
                        columnFrame(columns, 2, "1 1 1 0 0.5" + behind + "4 1 1 1\n"));
    sinp::dropLammpsDumpIndex(path);
    CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 2, cloud); }) ==
          about + "expected 2 atoms, read 1. The first line left out ends before column z.\n");
    CHECK(cloud.nop == 1);

    // The count is there, so a line behind the atoms takes nothing away.
    writeText(dump, columnFrame(columns, 2) + columnFrame(columns, 2) + "# the end\n");
    sinp::dropLammpsDumpIndex(path);
    CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 2, cloud); }) == "");
    CHECK(isNamedFrame(cloud, 1, 2));
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a dump that lacks a column of its atoms is refused by its name", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "lacks.lammpstrj";
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const std::vector<std::pair<std::string, std::string>> lacking = {
      {"id element x y z", "type"}, {"id type y z", "x"}, {"id type x z", "y"},
      {"id type x y", "z"}};
  for (const auto &[columns, name] : lacking) {
    INFO(columns);
    const std::string reason =
        "cannot read frame 1 of " + path + ": its ITEM: ATOMS line names no " + name + " column";
    writeText(dump, columnFrame(columns, 4));
    sinp::dropLammpsDumpIndex(path);
    CHECK_THROWS_WITH(sinp::readLammpsTrj(path, 1, cloud), reason);
    CHECK_THROWS_WITH(sinp::readLammpsTrjO(path, 1, cloud, 1), reason);
    // A frame without atoms has nothing to read from them.
    writeText(dump, columnFrame(columns, 0));
    sinp::dropLammpsDumpIndex(path);
    CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 1, cloud); }) == "");
    CHECK(cloud.nop == 0);
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

namespace {

using Triple = std::array<double, 3>;
using Edges = std::array<Triple, 3>; // a, b and c

// A cell as LAMMPS runs with it: a along x, b in the xy plane.
const Edges kRunCell = {{{20, 0, 0}, {3, 18, 0}, {-4, 5, 16}}};
const Triple kOrigin = {-1, 2, 3};

// The place at these fractions of the edges, as seen from the origin.
Triple along(const Edges &edges, const Triple &fractions) {
  Triple r{};
  for (std::size_t edge = 0; edge < 3; ++edge) {
    for (std::size_t axis = 0; axis < 3; ++axis) {
      r[axis] += fractions[edge] * edges[edge][axis];
    }
  }
  return r;
}

// A rotation about an axis that no edge has. Its entries are thirds.
Triple turned(const Triple &r) {
  return {(2 * r[0] - r[1] + 2 * r[2]) / 3, (2 * r[0] + 2 * r[1] - r[2]) / 3,
          (2 * r[1] + 2 * r[2] - r[0]) / 3};
}

Edges turned(const Edges &edges) {
  return {turned(edges[0]), turned(edges[1]), turned(edges[2])};
}

// The box of dump_modify triclinic/general: an edge and one coordinate of the
// origin on each line.
std::string generalBox(const Edges &edges, const std::string &flags = "") {
  std::ostringstream text;
  text << std::setprecision(17) << "ITEM: BOX BOUNDS abc origin" << flags << "\n";
  for (std::size_t edge = 0; edge < 3; ++edge) {
    for (const double part : edges[edge]) {
      text << part << " ";
    }
    text << kOrigin[edge] << "\n";
  }
  return text.str();
}

// The box of kRunCell without that option: bounds and tilts.
std::string runBox() {
  return "ITEM: BOX BOUNDS xy xz yz pp pp pp\n-5 22 3\n2 25 -4\n3 19 5\n";
}

// A frame with this box and an atom at each of these coordinates.
std::string placedFrame(const std::string &box, const std::string &columns,
                        const std::vector<Triple> &coordinates, std::size_t idStep) {
  std::ostringstream text;
  text << std::setprecision(17) << "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n"
       << coordinates.size() << "\n"
       << box << "ITEM: ATOMS id type " << columns << "\n";
  for (std::size_t i = 0; i < coordinates.size(); ++i) {
    text << idStep * i + 1 << " " << 1 + i % 2;
    for (const double part : coordinates[i]) {
      text << " " << part;
    }
    text << "\n";
  }
  return text.str();
}

// The edges, the tilts and the origin of a frame.
std::vector<double> cellOf(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  const auto cell = gen::makeFracBox(cloud);
  REQUIRE(cell.ok);
  return {cell.lx, cell.ly, cell.lz, cell.xy, cell.xz, cell.yz, cell.ox, cell.oy, cell.oz};
}

} // namespace

TEST_CASE("a dump with a general cell is the frame of the run", "[seams_input]") {
  using Catch::Matchers::WithinAbs;
  const auto dir = dseams_test::freshDir();
  const auto run = dir / "run.lammpstrj";
  const auto general = dir / "general.lammpstrj";
  // The last three atoms have left the cell.
  const std::vector<Triple> fractions = {{0, 0, 0},           {0.25, 0.5, 0.75},
                                         {0.9, 0.1, 0.3},     {0.4, 0.7, 0.05},
                                         {1.25, -0.5, 0.625}, {-0.125, 2.5, 1.375},
                                         {0.5, 0.5, -1.25}};
  std::vector<Triple> runPlaces, generalPlaces;
  const Edges edges = turned(kRunCell);
  for (const auto &f : fractions) {
    runPlaces.push_back(along(kRunCell, f));
    generalPlaces.push_back(along(edges, f));
    for (std::size_t axis = 0; axis < 3; ++axis) {
      runPlaces.back()[axis] += kOrigin[axis];
      generalPlaces.back()[axis] += kOrigin[axis];
    }
  }
  const std::array<double, 3> low = {-100, -100, 4};
  const std::array<double, 3> high = {100, 100, 14};
  for (const std::size_t idStep : {std::size_t{1}, std::size_t{3}}) {
    writeText(run, placedFrame(runBox(), "x y z", runPlaces, idStep));
    sinp::dropLammpsDumpIndex(run.string());
    molSys::PointCloud<molSys::Point<double>, double> want;
    want = sinp::readLammpsTrj(run.string(), 1, want, true, low, high);
    REQUIRE(want.nop == static_cast<int>(fractions.size()));
    const auto cell = cellOf(want);
    REQUIRE(cell == std::vector<double>{20, 18, 16, 3, -4, 5, -1, 2, 3});
    const auto inside = std::count_if(want.pts.begin(), want.pts.end(),
                                      [](const auto &pt) { return pt.inSlice; });
    REQUIRE(inside > 0);
    REQUIRE(inside < want.nop);

    for (const std::string columns : {"x y z", "xu yu zu", "xs ys zs", "xsu ysu zsu"}) {
      INFO(columns << ", IDs in steps of " << idStep);
      const bool scaled = columns[1] == 's';
      writeText(general, placedFrame(generalBox(edges, idStep == 1 ? "" : " pp pp pp"), columns,
                                     scaled ? fractions : generalPlaces, idStep));
      const auto path = general.string();
      sinp::dropLammpsDumpIndex(path);
      molSys::PointCloud<molSys::Point<double>, double> got;
      const auto said =
          saidBy([&] { got = sinp::readLammpsTrj(path, 1, got, true, low, high); });
      CHECK(said == "");
      REQUIRE(got.nop == want.nop);
      const auto found = cellOf(got);
      for (std::size_t i = 0; i < cell.size(); ++i) {
        CHECK_THAT(found[i], WithinAbs(cell[i], 1e-10));
      }
      for (std::size_t i = 0; i < got.pts.size(); ++i) {
        INFO("atom " << i);
        CHECK(got.pts[i].atomID == want.pts[i].atomID);
        CHECK(got.pts[i].type == want.pts[i].type);
        CHECK(got.pts[i].inSlice == want.pts[i].inSlice);
        CHECK_THAT(got.pts[i].x, WithinAbs(want.pts[i].x, 1e-10));
        CHECK_THAT(got.pts[i].y, WithinAbs(want.pts[i].y, 1e-10));
        CHECK_THAT(got.pts[i].z, WithinAbs(want.pts[i].z, 1e-10));
      }
      // The reader of any format gives the same frame.
      CHECK(sameCloud(sinp::openFrame(path, 1, -1), got));
    }
  }
  sinp::dropLammpsDumpIndex(run.string());
  sinp::dropLammpsDumpIndex(general.string());
  fs::remove_all(dir);
}

TEST_CASE("the general cell of a dump has the edges of its shape", "[seams_input]") {
  using Catch::Matchers::WithinAbs;
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "shapes.lammpstrj";
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;

  // The primitive cell of an fcc crystal, with edges of half a face diagonal.
  const double h = 2;
  const double root2 = std::sqrt(2.0), root6 = std::sqrt(6.0);
  writeText(dump, placedFrame(generalBox({{{0, h, h}, {h, 0, h}, {h, h, 0}}}), "x y z",
                              {{kOrigin[0] + 1.25 * h, kOrigin[1] + h, kOrigin[2] + 0.75 * h}},
                              1));
  sinp::dropLammpsDumpIndex(path);
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 1);
  const double lx = h * root2, ly = h * std::sqrt(1.5), lz = 2 * h / std::sqrt(3.0);
  const double tilt = h / root2, yz = h / root6;
  const std::vector<double> want = {lx,        ly,         lz,        tilt, tilt, yz,
                                    kOrigin[0], kOrigin[1], kOrigin[2]};
  const auto cell = cellOf(cloud);
  for (std::size_t i = 0; i < want.size(); ++i) {
    INFO("number " << i << " of the cell");
    CHECK_THAT(cell[i], WithinAbs(want[i], 1e-12));
  }
  CHECK_THAT(cell[0] * cell[1] * cell[2], WithinAbs(2 * h * h * h, 1e-12));
  // The atom stands at a quarter of a, half of b and three quarters of c.
  CHECK_THAT(cloud.pts[0].x, WithinAbs(kOrigin[0] + 0.25 * lx + 1.25 * tilt, 1e-12));
  CHECK_THAT(cloud.pts[0].y, WithinAbs(kOrigin[1] + 0.5 * ly + 0.75 * yz, 1e-12));
  CHECK_THAT(cloud.pts[0].z, WithinAbs(kOrigin[2] + 0.75 * lz, 1e-12));

  // A right-angled cell stays one, whatever its direction. In the second box
  // the digits of the file leave 4e-13 of the tilt between a and b.
  for (const auto &box : {generalBox(turned(Edges{{{10, 0, 0}, {0, 12, 0}, {0, 0, 14}}})),
                          std::string("ITEM: BOX BOUNDS abc origin\n"
                                      "6.666666666667 6.666666666667 -3.333333333333 -1\n"
                                      "-4 8 8 2\n"
                                      "9.333333333333 -4.666666666667 9.333333333333 3\n")}) {
    INFO(box);
    writeText(dump, placedFrame(box, "xs ys zs", {{0.5, 0.25, 0.125}}, 1));
    sinp::dropLammpsDumpIndex(path);
    cloud = sinp::readLammpsTrj(path, 1, cloud);
    REQUIRE(cloud.box.size() == 3);
    CHECK(cloud.boxEdges.empty());
    CHECK_THAT(cloud.box[0], WithinAbs(10, 1e-12));
    CHECK_THAT(cloud.box[1], WithinAbs(12, 1e-12));
    CHECK_THAT(cloud.box[2], WithinAbs(14, 1e-12));
    REQUIRE(cloud.nop == 1);
    CHECK_THAT(cloud.pts[0].x, WithinAbs(kOrigin[0] + 5, 1e-12));
    CHECK_THAT(cloud.pts[0].y, WithinAbs(kOrigin[1] + 3, 1e-12));
    CHECK_THAT(cloud.pts[0].z, WithinAbs(kOrigin[2] + 1.75, 1e-12));
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a general dump that gives no cell or no places is refused", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "refused.lammpstrj";
  const auto path = dump.string();
  const std::string about = "cannot read frame 1 of " + path + ": ";
  const std::string noCell = about + "the edges of its box are no right-handed cell";
  const Edges edges = turned(kRunCell);
  Triple flat = along(edges, {0.5, 0.5, 0});
  const std::string whole = generalBox(edges);
  const std::vector<std::pair<std::string, std::string>> boxes = {
      {"left-handed", generalBox({edges[1], edges[0], edges[2]})},
      {"flat", generalBox({edges[0], edges[1], flat})},
      {"two edges along one line", generalBox({edges[0], edges[0], edges[2]})},
      {"no length", generalBox({Triple{}, edges[1], edges[2]})},
      {"without an origin", "ITEM: BOX BOUNDS abc origin\n20 0 0\n3 18 0\n-4 5 16\n"},
      {"two lines", whole.substr(0, whole.rfind('\n', whole.size() - 2) + 1)}};
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  for (const auto &[what, box] : boxes) {
    INFO(what);
    writeText(dump, placedFrame(box, "x y z", {{1, 2, 3}}, 1));
    sinp::dropLammpsDumpIndex(path);
    CHECK_THROWS_WITH(sinp::readLammpsTrj(path, 1, cloud), noCell);
    CHECK_THROWS_WITH(sinp::openFrame(path, 1, -1), noCell);
  }
  for (const std::string columns : {"x ys zs", "xs y z", "xu yu zsu"}) {
    INFO(columns);
    writeText(dump, placedFrame(whole, columns, {{0.1, 0.2, 0.3}}, 1));
    sinp::dropLammpsDumpIndex(path);
    CHECK_THROWS_WITH(sinp::readLammpsTrj(path, 1, cloud),
                      about + "its ITEM: ATOMS line mixes scaled and unscaled coordinates in a "
                              "general triclinic box");
    writeText(dump, placedFrame(whole, columns, {}, 1));
    sinp::dropLammpsDumpIndex(path);
    CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(path, 1, cloud); }) == "");
    CHECK(cloud.nop == 0);
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

namespace {

// An atom by its type and by the name that an element column gives it.
struct NamedAtom {
  int type;
  std::string name;
};

const std::string kSquareBox = "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n";

// A frame of these atoms with these columns. x tells the row of an atom, and
// every place lies inside kSquareBox and inside runBox().
std::string namedFrame(const std::string &box, const std::string &columns,
                       const std::vector<NamedAtom> &atoms, std::size_t idStep) {
  std::string text = "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n" +
                     std::to_string(atoms.size()) + "\n" + box + "ITEM: ATOMS " + columns + "\n";
  for (std::size_t row = 0; row < atoms.size(); ++row) {
    std::istringstream names(columns);
    for (std::string name; names >> name;) {
      if (name == "id") {
        text += std::to_string(idStep * row + 1);
      } else if (name == "type") {
        text += std::to_string(atoms[row].type);
      } else if (name == "element") {
        text += atoms[row].name;
      } else if (name == "x") {
        text += std::to_string(row) + ".5";
      } else {
        text += name == "y" ? "5" : "4";
      }
      text += " ";
    }
    text += "\n";
  }
  return text;
}

// The rows of the atoms that a read kept.
std::vector<int> rowsOf(const Cloud &cloud) {
  std::vector<int> rows;
  for (const auto &pt : cloud.pts) {
    rows.push_back(static_cast<int>(pt.x));
  }
  return rows;
}

} // namespace

TEST_CASE("the oxygens of a dump are the atoms with their names", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "named.lammpstrj";
  const auto path = dump.string();
  struct Frame {
    std::vector<NamedAtom> atoms;
    std::vector<int> byName; // the rows that stay with an element column
    std::vector<int> byType; // and those without one
  };
  const std::vector<Frame> frames = {
      {{{1, "O"}, {2, "H"}, {2, "H"}, {1, "O"}}, {0, 3}, {1, 2}},
      {{{2, "OW"}, {1, "HW"}, {1, "HW"}, {2, "ow"}}, {0, 3}, {0, 3}},
      {{{3, "O_3"}, {1, "H_"}, {2, "C_3"}, {3, "oh"}}, {0, 3}, {2}},
      {{{8, "O"}, {1, "H"}, {2, "C"}, {8, "O"}}, {0, 3}, {2}},
      // No name is one of oxygen, so the types decide.
      {{{1, "H"}, {2, "Cu"}, {2, "Cu"}, {8, "Os"}}, {1, 2}, {1, 2}},
      {{{1, "C"}, {8, "C"}, {8, "C"}, {1, "C"}}, {0, 3}, {0, 3}},
      {{{3, "OM"}, {4, "C"}, {8, "C"}, {3, "C"}}, {}, {}}};
  for (const bool tilted : {false, true}) {
    for (const std::size_t idStep : {std::size_t{1}, std::size_t{2}}) {
      for (const std::string columns :
           {"id type element x y z", "element id x y z type", "id type x y z"}) {
        const bool named = columns.find("element") != std::string::npos;
        for (std::size_t k = 0; k < frames.size(); ++k) {
          INFO(columns << ", IDs in steps of " << idStep << ", frame " << k
                       << (tilted ? ", tilted" : ""));
          const auto &atoms = frames[k].atoms;
          writeText(dump, namedFrame(tilted ? runBox() : kSquareBox, columns, atoms, idStep));
          sinp::dropLammpsDumpIndex(path);
          Cloud cloud;
          bool found = false;
          CHECK(saidBy([&] { found = sinp::readDefaultOxygen(path, 1, cloud); }) == "");
          CHECK(found);
          const auto rows = rowsOf(cloud);
          CHECK(rows == (named ? frames[k].byName : frames[k].byType));
          CHECK(cloud.nop == static_cast<int>(rows.size()));
          CHECK(cloud.idIndexMap.size() == rows.size());
          for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto row = static_cast<std::size_t>(rows[i]);
            const auto &pt = cloud.pts[i];
            CHECK(pt.type == atoms[row].type);
            CHECK(pt.atomID == static_cast<int>(idStep * row + 1));
            CHECK(cloud.idIndexMap.at(pt.atomID) == static_cast<int>(i));
          }
          Cloud whole;
          whole = sinp::readLammpsTrj(path, 1, whole);
          CHECK(whole.nop == 4);
          CHECK(cloud.box == whole.box);
          CHECK(cloud.boxLow == whole.boxLow);
          // The reader of any format gives the same oxygens.
          CHECK(sameCloud(sinp::openFrame(path, 1, 0), cloud));
        }
      }
    }
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("named oxygens of several types are refused with their types", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "several.lammpstrj";
  const auto path = dump.string();
  const std::string reason = "cannot read frame 1 of " + path +
                             ": the atoms named oxygen have the types 1, 4; ask for one type";
  for (const bool tilted : {false, true}) {
    for (const std::size_t idStep : {std::size_t{1}, std::size_t{2}}) {
      INFO("IDs in steps of " << idStep << (tilted ? ", tilted" : ""));
      writeText(dump, namedFrame(tilted ? runBox() : kSquareBox, "id type element x y z",
                                 {{1, "O"}, {4, "O_3"}, {2, "H"}, {1, "O"}}, idStep));
      sinp::dropLammpsDumpIndex(path);
      Cloud cloud;
      CHECK_THROWS_WITH(sinp::readDefaultOxygen(path, 1, cloud), reason);
      CHECK_THROWS_WITH(sinp::openFrame(path, 1, 0), reason);
      // A type that is asked for needs no guess.
      CHECK(rowsOf(sinp::openFrame(path, 1, 1)) == std::vector<int>{0, 3});
      CHECK(rowsOf(sinp::openFrame(path, 1, 4)) == std::vector<int>{1});
      CHECK(sinp::openFrame(path, 1, -1).nop == 4);
    }
  }
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("each frame of a dump tells whether it names its atoms", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "some.lammpstrj";
  const auto path = dump.string();
  const std::vector<NamedAtom> atoms = {{1, "O"}, {2, "H"}, {2, "H"}};
  writeText(dump, namedFrame(kSquareBox, "id type element x y z", atoms, 1) +
                      namedFrame(kSquareBox, "id type x y z", atoms, 1) +
                      namedFrame(kSquareBox, "id type x y z element", atoms, 1));
  sinp::dropLammpsDumpIndex(path);
  Cloud cloud;
  for (const int frame : {2, 1, 3, 2, 3, 1}) {
    INFO("frame " << frame);
    CHECK(sinp::dumpNamesElements(path, frame) == (frame != 2));
    CHECK(sinp::readDefaultOxygen(path, frame, cloud));
    CHECK(cloud.currentFrame == frame);
    CHECK(rowsOf(cloud) == (frame == 2 ? std::vector<int>{1, 2} : std::vector<int>{0}));
  }

  // There is no such frame, and no such file.
  bool found = true;
  CHECK(saidBy([&] { found = sinp::readDefaultOxygen(path, 4, cloud); }) ==
        "You entered a frame that doesn't exist.\n");
  CHECK_FALSE(found);
  CHECK(cloud.nop == 0);
  CHECK(cloud.pts.empty());
  CHECK_FALSE(sinp::dumpNamesElements(path, 0));
  CHECK_FALSE(sinp::dumpNamesElements(path, 4));
  CHECK_FALSE(sinp::dumpNamesElements((dir / "none.lammpstrj").string(), 1));

  // A line that ends in front of its name is an atom without one.
  writeText(dump, "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n3\n" + kSquareBox +
                      "ITEM: ATOMS id type x y z element\n"
                      "1 1 0.5 5 4 O\n2 2 1.5 5 4\n3 2 2.5 5 4 H\n");
  sinp::dropLammpsDumpIndex(path);
  CHECK(saidBy([&] { found = sinp::readDefaultOxygen(path, 1, cloud); }) == "");
  CHECK(found);
  CHECK(rowsOf(cloud) == std::vector<int>{0});
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a dump replaced by one of the same size and time is read anew",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  for (const bool mol : {false, true}) {
    INFO((mol ? "id mol type x y z" : "id type x y z"));
    const auto dump = dir / (mol ? "mol.lammpstrj" : "plain.lammpstrj");
    const auto other = dir / "other.lammpstrj";
    writeNamedFrames(dump, 2, 20, mol);
    writeNamedFrames(other, 3, 20, mol);
    // Frames 2 and 3 of the other file, which has the length of the first.
    std::ifstream in(other);
    std::string text((std::istreambuf_iterator<char>(in)), {});
    in.close();
    writeText(other, text.substr(text.find("ITEM: TIMESTEP", 1)));
    REQUIRE(fs::file_size(other) == fs::file_size(dump));
    fs::last_write_time(other, fs::last_write_time(dump));

    molSys::PointCloud<molSys::Point<double>, double> cloud;
    cloud = sinp::readLammpsTrj(dump.string(), 1, cloud);
    REQUIRE(isNamedFrame(cloud, 1, 20));
    fs::rename(other, dump);
    cloud = sinp::readLammpsTrj(dump.string(), 1, cloud);
    CHECK(isNamedFrame(cloud, 2, 20));
    cloud = sinp::readLammpsTrj(dump.string(), 2, cloud);
    CHECK(isNamedFrame(cloud, 3, 20));
    sinp::dropLammpsDumpIndex(dump.string());
  }
  fs::remove_all(dir);
}

TEST_CASE("a dump atom row without coordinates is not an atom",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto noType = dir / "notype.lammpstrj";
  writeText(noType,
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id y z\n"
            "1 0 0\n");
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(noType.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  const auto noX = dir / "nox.lammpstrj";
  writeText(noX,
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type z\n"
            "1 1 0\n");
  cloud = sinp::readLammpsTrj(noX.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(noType.string());
  sinp::dropLammpsDumpIndex(noX.string());
  fs::remove_all(dir);
}

TEST_CASE("a dump that grows during the read keeps the atoms it has",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "grow.lammpstrj";
  writeDumpLines(dump, 80000, 20000);
  const auto path = dump.string();
  std::atomic<bool> reading{true};
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  std::thread reader([&] {
    try {
      cloud = sinp::readLammpsTrj(path, 1, cloud);
    } catch (const std::exception &) {
    }
    reading.store(false);
  });
  bool grew = false;
  for (int i = 0; i < 2000000 && reading.load(); ++i) {
    if (fdsForPath(path).size() >= 1) {
      std::ofstream out(path, std::ios::app);
      for (int n = 0; n < 20; ++n) {
        out << "1 1 0 0 0\n";
      }
      grew = true;
      break;
    }
  }
  reader.join();
  REQUIRE(grew);
  REQUIRE(cloud.nop > 0);
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a blocked reader rejects a frame the index cannot hold",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "block.lammpstrj";
  writeDumpLines(dump, 120000, 120000);
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 120000);
  std::atomic<bool> go{true};
  std::thread holder([&] {
    try {
      molSys::PointCloud<molSys::Point<double>, double> local;
      while (go.load()) {
        local = sinp::readLammpsTrj(path, 1, local);
      }
    } catch (const std::exception &) {
    }
  });
  const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(200);
  while (std::chrono::steady_clock::now() < until) {
    cloud = sinp::readLammpsTrj(path, 0, cloud);
    cloud = sinp::readLammpsTrj(path, 50, cloud);
  }
  REQUIRE(cloud.nop == 0);
  go.store(false);
  holder.join();
  sinp::dropLammpsDumpIndex(path);
  fs::remove_all(dir);
}

TEST_CASE("a short dump that grows during the wait is kept",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  for (int attempt = 0; attempt < 8; ++attempt) {
    const auto dump = dir / ("w" + std::to_string(attempt) + ".lammpstrj");
    writeDumpLines(dump, 40, 6);
    const auto path = dump.string();
    std::atomic<bool> reading{true};
    std::thread reader([&] {
      try {
        molSys::PointCloud<molSys::Point<double>, double> local;
        local = sinp::readLammpsTrj(path, 1, local);
      } catch (const std::exception &) {
      }
      reading.store(false);
    });
    for (int i = 0; i < 2000000 && reading.load(); ++i) {
      if (fdsForPath(path).size() >= 1) {
        // The parse of six lines is over before this wait ends, so the
        // append lands in the reader's short stability wait.
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
        std::ofstream out(path, std::ios::app);
        out << "9 1 0 0 0\n";
        break;
      }
    }
    reader.join();
    sinp::dropLammpsDumpIndex(path);
  }
  fs::remove_all(dir);
}

TEST_CASE("a second open fails when the process is out of descriptors",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto dump = dir / "nofile.lammpstrj";
  writeDumpLines(dump, 220000, 220000);
  const auto path = dump.string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 220000);
  // The session keeps the descriptor from the first read. A later read
  // then serves the frame without opening, so the descriptor limit never
  // applies. Drop the session before the limit is set.
  sinp::dropLammpsDumpIndex(path);
  struct rlimit saved {};
  REQUIRE(::getrlimit(RLIMIT_NOFILE, &saved) == 0);
  std::vector<int> held;
  int maxfd = 0;
  while (held.size() < 128) {
    const int fd = ::open("/dev/null", O_RDONLY);
    if (fd < 0) {
      break;
    }
    maxfd = std::max(maxfd, fd);
    held.push_back(fd);
  }
  // No free descriptor remains, so the next open fails. The limit is
  // restored before the directory is removed: remove_all needs a
  // descriptor, and the tight limit is still in force until this block
  // ends.
  { struct Restore {
    struct rlimit saved;
    std::vector<int> *held;
    bool armed = false;
    ~Restore() {
      if (armed) {
        ::setrlimit(RLIMIT_NOFILE, &saved);
      }
      if (held != nullptr) {
        for (const int fd : *held) {
          ::close(fd);
        }
      }
    }
  } restore{saved, &held, false};
  REQUIRE(!held.empty());
  struct rlimit tight = saved;
  tight.rlim_cur = static_cast<rlim_t>(maxfd + 1);
  REQUIRE(::setrlimit(RLIMIT_NOFILE, &tight) == 0);
  restore.armed = true;
  cloud = sinp::readLammpsTrj(path, 1, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(path);
  }
  fs::remove_all(dir);
}

#ifdef SEAMS_HAS_READCON
#ifdef SEAMS_HAS_READCON_DB
TEST_CASE("a corpus that cannot be opened or holds a long frame",
          "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto locked = dir / "locked";
  fs::create_directories(locked);
  fs::permissions(locked, fs::perms::owner_read | fs::perms::owner_exec);
  REQUIRE(sinp::ingestConCorpus(locked.string(), 1, "missing.con") < 0);
  fs::permissions(locked, fs::perms::owner_all);

  const int nAtoms = 50000;
  std::string atoms;
  atoms.reserve(static_cast<std::size_t>(nAtoms) * 32);
  for (int i = 0; i < nAtoms; ++i) {
    atoms += "   1.0    2.0    3.0 1    ";
    atoms += std::to_string(i);
    atoms += "\n";
  }
  const auto huge = dir / "huge.con";
  std::string text = "Random Number Seed\n{\"con_spec_version\":2}\n"
                     "10.0\t10.0\t10.0\n90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n";
  text += std::to_string(nAtoms);
  text += "\n63.546000\nCu\nCoordinates of Component 1\n";
  text += atoms;
  writeText(huge, text);
  const auto corpus = dir / "corpus";
  fs::create_directories(corpus);
  REQUIRE(sinp::ingestConCorpus(corpus.string(), 7, huge.string()) > 0);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readConCorpus(corpus.string(), "", "", 1, cloud);
  REQUIRE(cloud.nop == nAtoms);
  const auto bare = dir / "bare.con";
  writeText(bare,
            "Random Number Seed\n{\"con_spec_version\":2}\n"
            "10.0\t10.0\t10.0\n90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n0\n"
            "63.546000\nCu\nCoordinates of Component 1\n");
  const auto bareCorpus = dir / "bare-corpus";
  fs::create_directories(bareCorpus);
  if (sinp::ingestConCorpus(bareCorpus.string(), 1, bare.string()) > 0) {
    cloud = sinp::readConCorpus(bareCorpus.string(), "", "", 1, cloud);
  }
  cloud = sinp::readCon(bare.string(), 1, cloud);
  const auto cut = dir / "cut.con";
  writeText(cut,
            "Random Number Seed\n{\"con_spec_version\":2}\n"
            "10.0\t10.0\t10.0\n90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n1\n"
            "63.546000\nCu\nCoordinates of Component 1\n");
  cloud = sinp::readCon(cut.string(), 1, cloud);
  const auto nanCon = dir / "nan.con";
  writeText(nanCon,
            "Random Number Seed\n{\"con_spec_version\":2}\n"
            "10.0\t10.0\t10.0\n90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n2\n"
            "63.546000\nCu\nCoordinates of Component 1\n"
            "   nan    2.0    3.0 1    0\n"
            "   nan    5.0    6.0 1    1\n");
  cloud = sinp::readCon(nanCon.string(), 1, cloud);
  fs::remove_all(dir);
}
#endif
#endif

TEST_CASE("readers say on standard error what they did not find", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  const std::string absent = (dir / "absent").string();
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const Heard out(std::cout);
  CHECK(saidBy([&] { cloud = sinp::readLammpsTrj(absent, 1, cloud); }) ==
        "Fatal Error: " + absent + " does not exist or you gave the wrong path.\n");
  CHECK(saidBy([&] {
          cloud = sinp::readLammpsTrj("traj/nucleation_three.lammpstrj", 4, cloud);
        }) == "You entered a frame that doesn't exist.\n");
  CHECK(saidBy([&] { sinp::readBonds(absent); }) ==
        "Fatal Error: The bond file does not exist or you gave the wrong path.\n");
  CHECK(saidBy([&] {
          try {
            sinp::readXYZ(absent);
          } catch (const std::runtime_error &) {
            // The case at the top of this file asks for the exception.
          }
        }) == "Fatal Error: The file does not exist or you gave the wrong path.\n");
  CHECK(out.text().empty());
  fs::remove_all(dir);
}

TEST_CASE("a directory and a truncated timestep header", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(dir.string(), 1, cloud);
  const auto trunc = dir / "trunc.lammpstrj";
  writeText(trunc, "ITEM: TIMESTEP");
  cloud = sinp::readLammpsTrj(trunc.string(), 2, cloud);
  const auto junk = dir / "junk.con";
  writeText(junk, "not a con\n");
  const auto junkCorpus = dir / "junk-corpus";
  fs::create_directories(junkCorpus);
#ifdef SEAMS_HAS_READCON
  if (sinp::ingestConCorpus(junkCorpus.string(), 1, junk.string()) > 0) {
    cloud = sinp::readConCorpus(junkCorpus.string(), "", "", 1, cloud);
  }
#endif
  fs::remove_all(dir);
}

TEST_CASE("an xyz names a truncated body or a bad header", "[seams_input]") {
  struct Row {
    const char *bytes;
    const char *sentence;
  };
  const Row rows[] = {
      {"3\ncomment\nO 0 0 0\n", "XYZ frame is truncated: expected 3 atoms, read 1."},
      {"", "XYZ header is not an atom count."},
      {"this is not an xyz file\n", "XYZ header is not an atom count."},
  };
  for (const Row &row : rows) {
    const auto path = dseams_test::freshFile("dseams_xyz_header.xyz");
    {
      std::ofstream out(path);
      out << row.bytes;
    }
    try {
      sinp::readXYZ(path.string());
      FAIL(std::string("xyz must not come back as a frame: ") + row.sentence);
    } catch (const std::runtime_error &err) {
      REQUIRE(std::string(err.what()) == row.sentence);
    }
    fs::remove(path);
  }
}

TEST_CASE("an xyz header past the reader limit is refused", "[seams_input][reader_limit]") {
  const auto path = dseams_test::freshFile("dseams_huge.xyz");
  {
    std::ofstream out(path, std::ios::binary);
    const char bytes[] = "666666666\x14" "666666666\n";
    out.write(bytes, sizeof bytes - 1);
  }
  try {
    sinp::readXYZ(path.string());
    FAIL("a huge xyz header must not allocate the declared count");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ header is not an atom count.");
  }
  fs::remove(path);
}

TEST_CASE("a dump header past the reader limit is refused", "[seams_input][reader_limit]") {
  const auto path = dseams_test::freshFile("dseams_huge.lammpstrj");
  {
    std::ofstream out(path);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n666666666\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\n"
        << "ITEM: ATOMS id type x y z\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  REQUIRE_THROWS_AS(sinp::readLammpsTrj(path.string(), 1, cloud), std::runtime_error);
  fs::remove(path);
}

TEST_CASE("a multi-frame xyz returns the first frame", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_multi.xyz");
  {
    std::ofstream out(path);
    out << "1\nframe\nO 1 2 3\n1\nframe\nO 4 5 6\n";
  }
  auto cloud = sinp::readXYZ(path.string());
  REQUIRE(cloud.nop == 1);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(1.0, 1e-9));
  fs::remove(path);
}

TEST_CASE("a short lammps dump names the missing atoms", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_short.lammpstrj");
  {
    std::ofstream out(path);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  try {
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    (void)sinp::readLammpsTrj(path.string(), 1, cloud);
    FAIL("a short dump must not come back as a frame");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) ==
            "LAMMPS dump frame is truncated: expected 3 atoms, read 1.");
  }
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());
}

TEST_CASE("an orthogonal lattice keeps three lengths", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_ortho.xyz");
  {
    std::ofstream out(path);
    out << "1\nLattice=\"20 0 0 0 18 0 0 0 16\"\nO 1 1 1\n";
  }
  auto cloud = sinp::readXYZ(path.string());
  REQUIRE(cloud.box.size() == 3);
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(20.0, 1e-9));
  REQUIRE_THAT(cloud.box[1], Catch::Matchers::WithinAbs(18.0, 1e-9));
  REQUIRE_THAT(cloud.box[2], Catch::Matchers::WithinAbs(16.0, 1e-9));
  REQUIRE_THAT(cloud.boxLow[0], Catch::Matchers::WithinAbs(0.0, 1e-9));
  fs::remove(path);
}

TEST_CASE("a broken lattice is named", "[seams_input]") {
  const auto bare = dseams_test::freshFile("dseams_bare.xyz");
  {
    std::ofstream out(bare);
    out << "1\nLattice=10 0 0 0 10 0 0 0 10\nO 0 0 0\n";
  }
  try {
    sinp::readXYZ(bare.string());
    FAIL("a lattice without quotes must fail");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ Lattice is not a cell.");
  }
  fs::remove(bare);
  const auto shear = dseams_test::freshFile("dseams_shear.xyz");
  {
    std::ofstream out(shear);
    out << "1\nLattice=\"10 1 0 0 10 0 0 0 10\"\nO 0 0 0\n";
  }
  try {
    sinp::readXYZ(shear.string());
    FAIL("a non-reduced lattice must fail");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ Lattice is not a reduced cell.");
  }
  fs::remove(shear);
}

TEST_CASE("scaled dump columns and a parallel short frame", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_scaled_cols.lammpstrj");
  {
    std::ofstream out(path);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z xu xsu yu ysu zu zsu\n"
        << "1 1 0.1 0.2 0.3 1 2 3 4 5 6\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj(path.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(0.1, 1e-9));
  fs::remove(path);
  sinp::dropLammpsDumpIndex(path.string());

  const auto only = dseams_test::freshFile("dseams_xsu.lammpstrj");
  {
    std::ofstream out(only);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type xsu ysu zsu\n"
        << "1 1 4 5 6\n";
  }
  cloud = sinp::readLammpsTrj(only.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(4.0, 1e-9));
  fs::remove(only);
  sinp::dropLammpsDumpIndex(only.string());
}

TEST_CASE("reader edges on real files", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);

  auto expectThrow = [](const fs::path &path, const char *message) {
    try {
      sinp::readXYZ(path.string());
      FAIL("expected a named xyz failure");
    } catch (const std::runtime_error &err) {
      REQUIRE(std::string(err.what()) == message);
    }
  };

  const auto unclosed = dir / "unclosed.xyz";
  {
    std::ofstream out(unclosed);
    out << "1\nLattice=\"10 0 0 0 10 0 0 0 10\nO 0 0 0\n";
  }
  expectThrow(unclosed, "XYZ Lattice is not a cell.");

  const auto shortCell = dir / "shortcell.xyz";
  {
    std::ofstream out(shortCell);
    out << "1\nLattice=\"1 2 3\"\nO 0 0 0\n";
  }
  expectThrow(shortCell, "XYZ Lattice is not a cell.");

  const auto negative = dir / "neg.xyz";
  {
    std::ofstream out(negative);
    out << "1\nLattice=\"-1 0 0 0 10 0 0 0 10\"\nO 0 0 0\n";
  }
  expectThrow(negative, "XYZ Lattice is not a reduced cell.");

  const auto az = dir / "az.xyz";
  {
    std::ofstream out(az);
    out << "1\nLattice=\"10 0 1 0 10 0 0 0 10\"\nO 0 0 0\n";
  }
  expectThrow(az, "XYZ Lattice is not a reduced cell.");

  const auto bz = dir / "bz.xyz";
  {
    std::ofstream out(bz);
    out << "1\nLattice=\"10 0 0 0 10 1 0 0 10\"\nO 0 0 0\n";
  }
  expectThrow(bz, "XYZ Lattice is not a reduced cell.");

  const auto tiny = dir / "tiny.xyz";
  {
    std::ofstream out(tiny);
    out << "1\nLattice=\"0.5 0 0 0 0.5 0 0 0 0.5\"\nO 0 0 0\n";
  }
  auto cloud = sinp::readXYZ(tiny.string());
  REQUIRE(cloud.box.size() == 3);
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(0.5, 1e-9));

  const auto asDir = dir / "adir.xyz";
  fs::create_directories(asDir);
  expectThrow(asDir, "XYZ header is not an atom count.");

  const auto cr = dir / "cr.lammpstrj";
  {
    std::ofstream out(cr, std::ios::binary);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n\t1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\r\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z xu xs xsu yu ys ysu zu zs zsu\n"
        << "1 1 0.1 0.2 0.3 1 2 3 4 5 6 7 8 9\n";
  }
  molSys::PointCloud<molSys::Point<double>, double> dump;
  dump = sinp::readLammpsTrj(cr.string(), 1, dump);
  REQUIRE(dump.nop == 1);
  REQUIRE_THAT(dump.pts[0].x, Catch::Matchers::WithinAbs(0.1, 1e-9));
  sinp::dropLammpsDumpIndex(cr.string());

  const auto junkTok = dir / "junk.lammpstrj";
  {
    std::ofstream out(junkTok);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10 extra\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  dump = sinp::readLammpsTrj(junkTok.string(), 1, dump);
  REQUIRE(dump.nop == 1);
  sinp::dropLammpsDumpIndex(junkTok.string());

  const auto empty = dir / "empty.lammpstrj";
  {
    std::ofstream out(empty);
    out << "";
  }
  REQUIRE(sinp::nLammpsFrames(empty.string()) == 0);
  // Two threads call the visitor at once. A plain int would race.
  std::atomic<int> seen{0};
  sinp::forEachLammpsFrame(empty.string(), 1, 2, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           1, -1, 1);
  REQUIRE(seen.load() == 0);
  sinp::dropLammpsDumpIndex(empty.string());

  const auto two = dir / "two.lammpstrj";
  {
    std::ofstream out(two);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
        << "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 1 0 0\n";
  }
  seen.store(0);
  sinp::forEachLammpsFrame(two.string(), 1, 2, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           2, 0, 1);
  REQUIRE(seen.load() == 2);
  seen.store(0);
  sinp::forEachLammpsFrame(two.string(), 1, 2, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           1, 5, 2);
  REQUIRE(seen.load() == 0);
  sinp::dropLammpsDumpIndex(two.string());

  {
    std::ofstream out(two, std::ios::app);
    out << " \n";
  }
  dump = sinp::readLammpsTrj(two.string(), 1, dump);
  REQUIRE(dump.nop == 1);
  sinp::dropLammpsDumpIndex(two.string());

  const auto bonds = dir / "rings.txt";
  {
    std::ofstream out(bonds);
    out << "2 Bonds\n1 2 3 0\nabc\n1 2\n4 5 6 7\n";
  }
  auto rings = sinp::readBonds(bonds.string());
  REQUIRE(rings.size() >= 1);

  const auto missing = dir / "no-such.lammpstrj";
  dump = sinp::readLammpsTrj(missing.string(), 1, dump);
  REQUIRE(dump.nop == 0);

  fs::remove_all(dir);
}

TEST_CASE("one tilt axis is still a reduced cell", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const char *lattices[] = {"10 0 0 1 8 0 0 0 9", "10 0 0 0 8 0 1 0 9",
                            "10 0 0 0 8 0 0 1 9"};
  for (const char *lattice : lattices) {
    const auto path = dir / "one.xyz";
    {
      std::ofstream out(path);
      out << "1\nLattice=\"" << lattice << "\"\nO 0 0 0\n";
    }
    auto cloud = sinp::readXYZ(path.string());
    REQUIRE(cloud.box.size() == 6);
  }
  fs::remove_all(dir);
}

TEST_CASE("a lattice axis that is not positive is rejected", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  auto expectThrow = [](const fs::path &path) {
    try {
      sinp::readXYZ(path.string());
      FAIL("expected a reduced-cell failure");
    } catch (const std::runtime_error &err) {
      REQUIRE(std::string(err.what()) == "XYZ Lattice is not a reduced cell.");
    }
  };
  const char *bad[] = {"10 0 0 0 0 0 0 0 10", "10 1 0 0 10 0 0 0 10",
                       "10 0 0 0 10 0 0 0 0"};
  for (const char *lattice : bad) {
    const auto path = dir / "bad.xyz";
    {
      std::ofstream out(path);
      out << "1\nLattice=\"" << lattice << "\"\nO 0 0 0\n";
    }
    expectThrow(path);
  }
  fs::remove_all(dir);
}

TEST_CASE("an unreadable xyz and a partial symbol", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);

  const auto locked = dir / "locked.xyz";
  {
    std::ofstream out(locked);
    out << "1\ncomment\nO 0 0 0\n";
  }
  fs::permissions(locked, fs::perms::none);
  auto cloud = sinp::readXYZ(locked.string());
  REQUIRE(cloud.nop == 0);
  fs::permissions(locked, fs::perms::owner_all);

  const auto partial = dir / "partial.xyz";
  {
    std::ofstream out(partial);
    out << "1\ncomment\n1O 0 0 0\n";
  }
  cloud = sinp::readXYZ(partial.string());
  REQUIRE(cloud.nop == 1);

  const auto words = dir / "words.xyz";
  {
    std::ofstream out(words);
    out << "1\ncomment\nO x 0 0\n";
  }
  try {
    sinp::readXYZ(words.string());
    FAIL("expected a coordinate failure");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ coordinate is not a number.");
  }
  fs::remove_all(dir);
}

TEST_CASE("dump lines cover the field scanner", "[seams_input]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  molSys::PointCloud<molSys::Point<double>, double> cloud;

  const auto spaced = dir / "spaced.lammpstrj";
  {
    std::ofstream out(spaced);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n 1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0\t10\t0\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0.2 0 0\n";
  }
  cloud = sinp::readLammpsTrj(spaced.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(0.2, 1e-9));
  sinp::dropLammpsDumpIndex(spaced.string());

  const auto blankCount = dir / "blank.lammpstrj";
  {
    std::ofstream out(blankCount);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  cloud = sinp::readLammpsTrj(blankCount.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(blankCount.string());

  const auto shortBox = dir / "shortbox.lammpstrj";
  {
    std::ofstream out(shortBox);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n5\nzz\t10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  cloud = sinp::readLammpsTrj(shortBox.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(shortBox.string());

  const auto noCount = dir / "nocount.lammpstrj";
  {
    std::ofstream out(noCount);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM:\nITEM: FOO bar\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  cloud = sinp::readLammpsTrj(noCount.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(noCount.string());

  const auto noZ = dir / "noz.lammpstrj";
  {
    std::ofstream out(noZ);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y\n1 1 0 0\n";
  }
  cloud = sinp::readLammpsTrj(noZ.string(), 1, cloud);
  REQUIRE(cloud.pts.empty());
  sinp::dropLammpsDumpIndex(noZ.string());

  const auto crlf = dir / "crlf.lammpstrj";
  {
    std::ofstream out(crlf, std::ios::binary);
    out << "ITEM: TIMESTEP\r\n0\r\nITEM: NUMBER OF ATOMS\r\n1\r\n"
        << "note ITEM: TIMESTEP embedded\r\n"
        << "ITEM: BOX BOUNDS pp pp pp\r\n0 10\r\n0 10\r\n0 10\r\n"
        << "ITEM: ATOMS id type x y z\r\n1 1 0 0 0\r\n"
        << "ITEM: TIMESTEP\r\n1\r\nITEM: NUMBER OF ATOMS\r\n1\r\n"
        << "ITEM: BOX BOUNDS pp pp pp\r\n0 10\r\n0 10\r\n0 10\r\n"
        << "ITEM: ATOMS id type x y z\r\n1 1 1 0 0\r\n"
        << "ITEM: TIME";
  }
  REQUIRE(sinp::nLammpsFrames(crlf.string()) >= 1);
  cloud = sinp::readLammpsTrj(crlf.string(), 2, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(crlf.string());

  const auto gap = dir / "gap.lammpstrj";
  {
    std::ofstream out(gap);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
        << "\n";
  }
  cloud = sinp::readLammpsTrj(gap.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  cloud = sinp::readLammpsTrj(gap.string(), 2, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(gap.string());

  const auto flipped = dir / "flip.lammpstrj";
  {
    std::ofstream out(flipped);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  cloud = sinp::readLammpsTrj(flipped.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  const auto stamp = fs::last_write_time(flipped);
  {
    std::fstream io(flipped, std::ios::in | std::ios::out | std::ios::binary);
    io.seekp(0);
    io << "XXXX: TIMESTEP";
  }
  fs::last_write_time(flipped, stamp);
  cloud = sinp::readLammpsTrj(flipped.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(flipped.string());

  std::atomic<int> seen{0};
  sinp::forEachLammpsFrame(spaced.string(), 1, 1, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           1, -1, 1);
  REQUIRE(seen.load() == 0);
  seen.store(0);
  sinp::forEachLammpsFrame(spaced.string(), 1, 1, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           2, 0, 1);
  REQUIRE(seen.load() == 1);
  sinp::dropLammpsDumpIndex(spaced.string());

  const auto bonds = dir / "rings.txt";
  {
    std::ofstream out(bonds);
    out << "2 Bonds\n\n1 2 3\n";
  }
  auto rings = sinp::readBonds(bonds.string());
  REQUIRE(rings.size() == 1);
  fs::permissions(bonds, fs::perms::none);
  rings = sinp::readBonds(bonds.string());
  REQUIRE(rings.empty());
  fs::permissions(bonds, fs::perms::owner_all);

  seen.store(0);
  sinp::forEachLammpsFrame(spaced.string(), 1, 9, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           1, 0, 1);
  REQUIRE(seen.load() == 1);
  for (int n = 0; n < 64; ++n) {
    cloud = sinp::readLammpsTrj(noZ.string(), 1, cloud);
  }
  sinp::dropLammpsDumpIndex(noZ.string());

  const auto noType = dir / "notype.lammpstrj";
  {
    std::ofstream out(noType);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id y z\n1 0 0\n"
        << "ITEM: ATOMS id type y z\n1 1 0 0\n"
        << "ITEM: ATOMS id type x z\n1 1 0 0\n"
        << "ITEM: ATOMS id type x y z\n1\n";
  }
  cloud = sinp::readLammpsTrj(noType.string(), 1, cloud);
  REQUIRE(cloud.pts.empty());
  sinp::dropLammpsDumpIndex(noType.string());

  const auto tabs = dir / "tabs.lammpstrj";
  {
    std::ofstream out(tabs);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n";
    for (int n = 0; n < 200; ++n) {
      out << "0\t10\t0\n";
    }
    out << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  cloud = sinp::readLammpsTrj(tabs.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(tabs.string());

  const auto proseCount = dir / "prosecount.lammpstrj";
  {
    std::ofstream out(proseCount);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n"
        << "ITEM: BOX BOUNDS pp pp pp\nnotanumber\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 3 0 0\n";
  }
  const auto blanks = dir / "blanks.lammpstrj";
  {
    std::ofstream out(blanks);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n";
    for (int n = 0; n < 80; ++n) {
      out << " \n";
    }
  }
  cloud = sinp::readLammpsTrj(blanks.string(), 1, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(blanks.string());

  cloud = sinp::readLammpsTrj(proseCount.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(3.0, 1e-9));
  sinp::dropLammpsDumpIndex(proseCount.string());

  const auto follow = dir / "follow.lammpstrj";
  {
    std::ofstream out(follow);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
        << "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 1 0 0\n";
  }
  cloud = sinp::readLammpsTrj(follow.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  {
    const auto followStamp = fs::last_write_time(follow);
    std::fstream io(follow, std::ios::in | std::ios::out | std::ios::binary);
    std::string bytes((std::istreambuf_iterator<char>(io)), {});
    const auto at = bytes.find("\nITEM: TIMESTEP\n1\n");
    REQUIRE(at != std::string::npos);
    const auto pos = at + 1;
    io.clear();
    io.seekp(static_cast<std::streamoff>(pos));
    io << "XXXX: TIMESTEP";
    io.close();
    fs::last_write_time(follow, followStamp);
  }
  cloud = sinp::readLammpsTrj(follow.string(), 2, cloud);
  REQUIRE(cloud.nop == 0);
  sinp::dropLammpsDumpIndex(follow.string());

  const auto bare = dir / "bare.xyz";
  {
    std::ofstream out(bare);
    out << "1\ncomment\n0 0 0\n";
  }
  cloud = sinp::readXYZ(bare.string());
  REQUIRE(cloud.nop == 1);
  {
    std::ofstream out(bare);
    out << "2\ncomment\nO 0 0 0\nO 1\n";
  }
  try {
    sinp::readXYZ(bare.string());
    FAIL("expected a short xyz");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()).find("XYZ frame is truncated") == 0);
  }

  const auto negativeCount = dir / "negcount.lammpstrj";
  {
    std::ofstream out(negativeCount);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n-1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS type x y z\n1 0 0 0\n1\n";
  }
  cloud = sinp::readLammpsTrj(negativeCount.string(), 1, cloud);
  REQUIRE(cloud.nop == 1);
  sinp::dropLammpsDumpIndex(negativeCount.string());

  seen.store(0);
  sinp::forEachLammpsFrame(spaced.string(), 1, 1, -1,
                           [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { seen.fetch_add(1); },
                           1, 0, 1);
  REQUIRE(seen.load() == 1);

  const auto cut = dir / "cut.lammpstrj";
  {
    std::ofstream out(cut);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
        << "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 1 0 0\n";
  }
  try {
    sinp::forEachLammpsFrame(cut.string(), 1, 2, -1,
                             [&](int, molSys::PointCloud<molSys::Point<double>, double> &) {},
                             2, 0, 1);
    FAIL("expected a truncated dump");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()).find("LAMMPS dump frame is truncated") == 0);
  }
  sinp::dropLammpsDumpIndex(cut.string());

  fs::remove_all(dir);
}

TEST_CASE("a triclinic lattice is bounds plus tilt", "[seams_input]") {
  const auto path = dseams_test::freshFile("dseams_tilt.xyz");
  {
    std::ofstream out(path);
    // a=(10,0,0) b=(-2,8,0) c=(-1,-3,9)
    // xy=-2 xz=-1 yz=-3
    // xmin=-3 xmax=0 ymin=-3 ymax=0
    // span = (13, 11, 9), origin = (-3, -3, 0)
    out << "1\nLattice=\"10 0 0 -2 8 0 -1 -3 9\"\nO 1 1 1\n";
  }
  auto cloud = sinp::readXYZ(path.string());
  REQUIRE(cloud.box.size() == 6);
  REQUIRE(cloud.boxLow.size() == 3);
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(13.0, 1e-9));
  REQUIRE_THAT(cloud.box[1], Catch::Matchers::WithinAbs(11.0, 1e-9));
  REQUIRE_THAT(cloud.box[2], Catch::Matchers::WithinAbs(9.0, 1e-9));
  REQUIRE_THAT(cloud.box[3], Catch::Matchers::WithinAbs(-2.0, 1e-9));
  REQUIRE_THAT(cloud.box[4], Catch::Matchers::WithinAbs(-1.0, 1e-9));
  REQUIRE_THAT(cloud.box[5], Catch::Matchers::WithinAbs(-3.0, 1e-9));
  REQUIRE_THAT(cloud.boxLow[0], Catch::Matchers::WithinAbs(-3.0, 1e-9));
  REQUIRE_THAT(cloud.boxLow[1], Catch::Matchers::WithinAbs(-3.0, 1e-9));
  REQUIRE_THAT(cloud.boxLow[2], Catch::Matchers::WithinAbs(0.0, 1e-9));
  fs::remove(path);
}

TEST_CASE("a triclinic lattice keeps the edges of the file", "[seams_input]") {
  // In doubles 12 + 5.1 - 5.1 is more than 12 and 12 + 4.9 - 4.9 is less, so
  // the bounds alone do not give this cell back.
  const auto path = dseams_test::freshFile("dseams_edges.xyz");
  {
    std::ofstream out(path);
    out << "1\nLattice=\"12 0 0 5.1 12 0 0 -4.9 12\"\nO 1 1 1\n";
  }
  auto cloud = sinp::readXYZ(path.string());
  fs::remove(path);
  const gen::FracBox bounds = gen::makeFracBox(cloud.box, cloud.boxLow);
  REQUIRE(bounds.lx > 12.0);
  REQUIRE(bounds.ly < 12.0);
  const gen::FracBox cell = gen::makeFracBox(cloud);
  REQUIRE(cell.lx == 12.0);
  REQUIRE(cell.ly == 12.0);
  REQUIRE(cell.lz == 12.0);
  REQUIRE(cell.xy == 5.1);
  REQUIRE(cell.xz == 0.0);
  REQUIRE(cell.yz == -4.9);
  REQUIRE(cell.ox == 0.0);
  REQUIRE(cell.oy == 0.0);
  REQUIRE(cell.oz == 0.0);

  // A dump gives the bounds, and they define its edges. Nothing of the frame
  // that the cloud held stays behind.
  REQUIRE_FALSE(cloud.boxEdges.empty());
  cloud = sinp::readLammpsTrj("traj/genice_sH.lammpstrj", 1, cloud);
  REQUIRE(cloud.nop == 136);
  REQUIRE(cloud.box.size() == 6);
  REQUIRE(cloud.boxEdges.empty());
}

TEST_CASE("lengths and angles keep the edge along x", "[seams_input]") {
  int rounded = 0;
  for (int gamma = 40; gamma <= 140; gamma += 5) {
    INFO("gamma " << gamma);
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    REQUIRE(nneigh::setBoxFromLengthsAngles(cloud, 12, 12, 12, 90, 90, gamma));
    std::vector<double> box;
    std::vector<double> boxLow;
    REQUIRE(nneigh::setBoxFromLengthsAngles(box, boxLow, 12, 12, 12, 90, 90, gamma));
    REQUIRE(cloud.box == box);
    REQUIRE(cloud.boxLow == boxLow);
    REQUIRE(cloud.boxEdges.empty() == (gamma == 90));
    REQUIRE(gen::makeFracBox(cloud).lx == 12.0);
    rounded += gen::makeFracBox(box, boxLow).lx != 12.0 ? 1 : 0;
  }
  REQUIRE(rounded > 0);

  molSys::PointCloud<molSys::Point<double>, double> flat;
  REQUIRE(nneigh::setBoxFromLengthsAngles(flat, 12, 12, 12, 90, 90, 60));
  REQUIRE_FALSE(nneigh::setBoxFromLengthsAngles(flat, 12, 12, 0, 90, 90, 60));
  REQUIRE(flat.box.empty());
  REQUIRE(flat.boxLow.empty());
  REQUIRE(flat.boxEdges.empty());
}

TEST_CASE("genice sH recovers the cell edge and the tilts", "[seams_input]") {
  // BOX BOUNDS is the bounding box. xy = -6.2106057 pads x, so the
  // edge is 24.8424228 rather than the 31.053 span of the bounds.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj("traj/genice_sH.lammpstrj", 1, cloud);
  REQUIRE(cloud.nop == 136);
  REQUIRE(cloud.box.size() >= 6);
  double cell[3][3];
  double origin[3];
  nneigh::dumpBoundsToH(cloud.box, cloud.boxLow, cell, origin);
  REQUIRE_THAT(cell[0][0], Catch::Matchers::WithinAbs(24.8424228, 1e-6));
  REQUIRE_THAT(cell[1][1], Catch::Matchers::WithinAbs(10.7570846, 1e-6));
  REQUIRE_THAT(cell[2][2], Catch::Matchers::WithinAbs(20.1312910, 1e-6));
  REQUIRE_THAT(cell[1][0], Catch::Matchers::WithinAbs(-6.2106057, 1e-6));
  REQUIRE_THAT(cell[2][0], Catch::Matchers::WithinAbs(0.0, 1e-9));
  REQUIRE_THAT(cell[2][1], Catch::Matchers::WithinAbs(0.0, 1e-9));
  REQUIRE_THAT(origin[0], Catch::Matchers::WithinAbs(0.0, 1e-6));
}

TEST_CASE("a dump stream does not throw ios_base::failure", "[seams_input]") {
  // loadLammpsFrame calls parseLammpsFrameBody on an ifstream or an
  // OwnedFdStream. Neither enables exceptions(), and the body throws
  // std::runtime_error for a finished short frame. ios_base::failure
  // is therefore not a reachable catch around that call.
  std::ifstream bare;
  REQUIRE((bare.exceptions() & std::ios_base::badbit) == std::ios_base::goodbit);
  REQUIRE_NOTHROW(bare.exceptions(std::ios_base::goodbit));
  const auto dir = dseams_test::freshDir();
  const auto dump = dir / "short.lammpstrj";
  writeDumpLines(dump, 4, 1);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  REQUIRE_THROWS_AS(sinp::readLammpsTrj(dump.string(), 1, cloud), std::runtime_error);
  fs::remove_all(dir);
}

TEST_CASE("a second xyz frame is past the one native frame", "[seams_input]") {
  const auto path = dseams_test::freshFile("one-frame.xyz");
  {
    std::ofstream out(path);
    out << "1\ncomment\nO 0 0 0\n";
  }
  REQUIRE_THROWS_AS(sinp::openFrame(path.string(), 2, -1), std::runtime_error);
  fs::remove(path);
}

namespace {

Cloud xyzOf(const std::string &text) {
  const auto path = dseams_test::freshFile("columns.xyz").string();
  std::ofstream(path, std::ios::binary) << text;
  return sinp::readXYZ(path);
}

} // namespace

TEST_CASE("readXYZ takes name and place from the columns of the comment", "[seams_input]") {
  const Cloud usual = xyzOf("3\nProperties=species:S:1:pos:R:3\nO 1 2 3\nH 4.5 5 6\nO 7 8 9\n");
  REQUIRE(usual.nop == 3);
  REQUIRE(usual.pts[1].x == 4.5);
  REQUIRE(usual.pts[1].type == 2);
  REQUIRE(usual.pts[2].type == 1);
  for (const char *text : {
           "3\nProperties=species:S:1:id:I:1:pos:R:3\nO 7 1 2 3\nH 8 4.5 5 6\nO 9 7 8 9\n",
           "3\nProperties=species:S:1:forces:R:3:pos:R:3\nO 0 0 0 1 2 3\nH 0 0 0 4.5 5 6\n"
           "O 0 0 0 7 8 9\n",
           "3\nProperties=\"id:I:1:species:S:1:pos:R:3\"\n7 O 1 2 3\n8 H 4.5 5 6\n9 O 7 8 9\n",
           "3\nProperties=pos:R:3:species:S:1\n1 2 3 O\n4.5 5 6 H\n7 8 9 O\n",
           "3\nProperties=id:I:1:name:S:1:tag:I:1:pos:R:3\n7 O 0 1 2 3\n8 H 0 4.5 5 6\n"
           "9 O 0 7 8 9\n",
       }) {
    INFO(text);
    CHECK(sameCloud(xyzOf(text), usual));
  }
  // A number that counts the atoms names no element, and neither does nothing.
  for (const char *text : {"2\nProperties=id:I:1:pos:R:3\n7 1 2 3\n8 4 5 6\n",
                           "2\nProperties=pos:R:3\n1 2 3\n4 5 6\n"}) {
    INFO(text);
    const Cloud cloud = xyzOf(text);
    REQUIRE(cloud.nop == 2);
    CHECK((cloud.pts[0].type == 1 && cloud.pts[1].type == 1));
    CHECK((cloud.pts[1].x == 4.0 && cloud.pts[1].y == 5.0 && cloud.pts[1].z == 6.0));
  }
  CHECK_THROWS_WITH(xyzOf("1\nProperties=species:S:1:velo:R:3\nO 1 2 3\n"),
                    "XYZ Properties=\"species:S:1:velo:R:3\" names no column pos:R:3.");
  CHECK_THROWS_WITH(xyzOf("1\nProperties=species:S:1:pos\nO 1 2 3\n"),
                    "XYZ Properties=\"species:S:1:pos\" is not a list of name:type:count.");
}

TEST_CASE("readXYZ takes the cell of the comment with its corner", "[seams_input]") {
  const Cloud straight = xyzOf("1\nOrigin=\"-1 2 0.5\" Lattice = '20 0 0 0 18 0 0 0 16'\nO 1 2 3\n");
  CHECK(straight.box == std::vector<double>{20.0, 18.0, 16.0});
  CHECK(straight.boxLow == std::vector<double>{-1.0, 2.0, 0.5});
  const Cloud tilted = xyzOf("1\nLattice=\"20 0 0 4 18 0 0 0 16\" origin=\"-1 2 0.5\"\nO 1 2 3\n");
  CHECK(tilted.box == std::vector<double>{24.0, 18.0, 16.0, 4.0, 0.0, 0.0});
  CHECK(tilted.boxLow == std::vector<double>{-1.0, 2.0, 0.5});
  CHECK(tilted.boxEdges == std::vector<double>{20.0, 18.0, -1.0, 2.0});
  // Nine zeros are how some programs write a frame without a cell.
  const std::string atoms = "O 1 2 3\nO 4 6 8\n";
  CHECK(sameCloud(xyzOf("2\nLattice=\"0 0 0 0 0 0 0 0 0\"\n" + atoms), xyzOf("2\n\n" + atoms)));
}

TEST_CASE("readXYZ reads whole numbers", "[seams_input]") {
  const Cloud cloud =
      xyzOf("1\nLattice=\"2.0D+01 0 0 0 1.8d1 0 0 0 +16\"\nO 1.0D+01 -2.5d-1 +3\n");
  CHECK(cloud.box == std::vector<double>{20.0, 18.0, 16.0});
  REQUIRE(cloud.nop == 1);
  CHECK((cloud.pts[0].x == 10.0 && cloud.pts[0].y == -0.25 && cloud.pts[0].z == 3.0));
  CHECK_THROWS_WITH(xyzOf("1\n\nO 1.5abc 0 0\n"), "XYZ coordinate is not a number.");
}

TEST_CASE("readXYZ ends a frame at a line without a whole place", "[seams_input]") {
  // The atoms behind it belong to the next frame.
  CHECK_THROWS_WITH(xyzOf("2\n\nO 0 0 0\nO 1\n2\n\nO 5 5 5\nO 6 6 6\n"),
                    "XYZ frame is truncated: expected 2 atoms, read 1.");
  CHECK_THROWS_WITH(xyzOf("2\nProperties=species:S:1:pos:R:3\nO 0 0 0\n1 1 1\nO 2 2 2\n"),
                    "XYZ frame is truncated: expected 2 atoms, read 1.");
}

TEST_CASE("readXYZ passes over a box of three lines", "[seams_input]") {
  const auto boxed = xyzOf("2\n20\n30\n40\nO 1 2 3\nH 4 5 6\n");
  REQUIRE(boxed.nop == 2);
  CHECK(boxed.pts[0].z == 3.0);
  CHECK(boxed.pts[1].x == 4.0);
  CHECK(boxed.pts[1].type == 2);
  // A third line of one number and one behind another comment are no box.
  CHECK_THROWS_WITH(xyzOf("1\n20\n30\n40\n1\nO 5 5 5\n"),
                    "XYZ frame is truncated: expected 1 atoms, read 0.");
  CHECK_THROWS_WITH(xyzOf("1\nstep 1\n1\n\nO 5 5 5\n"),
                    "XYZ frame is truncated: expected 1 atoms, read 0.");
}
