// Copyright (c) d-SEAMS developers
// Every writer of a result file says that a file did not reach its place: when
// its directory cannot be made, when the file cannot be opened, and when the
// disk is full.

#include <catch2/catch_test_macros.hpp>

#include <bop.hpp>
#include <bulkTUM.hpp>
#include <cage.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <rdf2d.hpp>
#include <seams_output.hpp>

#include "fresh_temp.hpp"
#include "ice_ic.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#if !defined(_WIN32)
#include <unistd.h>
#endif

namespace fs = std::filesystem;

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Rows = std::vector<std::vector<int>>;

// The older writers know no other place, so every writer gets this one.
const std::string kOut = "../output/";

struct Writer {
  std::string name;
  std::function<int()> write;
  bool makesDirectory = true;
  std::string place = kOut;
};

// Two six-membered rings of water above each other, the lower one in the
// slice. The upper one is turned a little, so its two neighbours of a bonded
// atom are not equally far from the atom below.
Cloud twoRings() {
  Cloud cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  cloud.nop = 12;
  for (int i = 0; i < cloud.nop; ++i) {
    const double angle = (i % 6) * std::numbers::pi / 3.0 + (i < 6 ? 0.0 : 0.1);
    molSys::Point<double> point;
    point.type = 1;
    point.atomID = i + 1;
    point.molID = i + 1;
    point.x = 5.0 + 2.75 * std::cos(angle);
    point.y = 5.0 + 2.75 * std::sin(angle);
    point.z = i < 6 ? 2.0 : 4.75;
    point.inSlice = i < 6;
    cloud.pts.push_back(point);
    cloud.idIndexMap[point.atomID] = i;
  }
  return cloud;
}

std::vector<Writer> writers() {
  const Cloud cloud = twoRings();
  const Rows ids = {{1, 2, 3, 4, 5, 6}, {7, 8, 9, 10, 11, 12}};
  const Rows indices = {{0, 1, 2, 3, 4, 5}, {6, 7, 8, 9, 10, 11}};
  // Each atom is bonded to the one above or below it.
  Rows byIndex;
  Rows byID;
  for (int i = 0; i < cloud.nop; ++i) {
    byIndex.push_back({i, (i + 6) % 12});
    byID.push_back({i + 1, (i + 6) % 12 + 1});
  }
  const std::vector<int> types(12, 1);
  const std::vector<double> rmsd(12, 0.25);
  const std::vector<cage::iceType> cages(12, cage::iceType::hc);
  // Rings or prisms of three to six members.
  const std::vector<int> counts = {4, 3, 2, 1};
  const std::vector<double> share = {40.0, 30.0, 20.0, 10.0};
  const cage::Cage hexagonal{cage::cageType::HexC, {0, 1}};
  const cage::Cage diamond{cage::cageType::DoubleDiaC, {0, 1}};

  std::vector<Writer> all;
  auto add = [&all](const std::string &name, std::function<int()> write) {
    all.push_back({name, std::move(write)});
  };

  add("writeRings", [=] { return sout::writeRings(ids); });
  add("writeLAMMPSdata",
      [=] { return sout::writeLAMMPSdata(cloud, ids, {{1, 7}, {2, 8}}); });
  add("writeLAMMPSdataPrisms", [=] {
    return sout::writeLAMMPSdataPrisms(cloud, ids, false, "", {0, 1}, byIndex);
  });
  add("writeLAMMPSdataCages", [=] {
    std::vector<cage::Cage> list = {hexagonal};
    return sout::writeLAMMPSdataCages(cloud, ids, list, cage::cageType::HexC, 1);
  });
  add("writePrisms", [=] {
    Rows basal = indices;
    return sout::writePrisms(basal[0], basal[1], 1, cloud);
  });
  add("writeEachCage", [=] {
    return sout::writeEachCage({0, 1}, 1, cage::cageType::HexC, ids, cloud) +
           sout::writeEachCage({0, 1}, 1, cage::cageType::DoubleDiaC, ids, cloud);
  });
  add("writeBasalRingsHex",
      [=] { return sout::writeBasalRingsHex({0, 1}, 1, byID, ids); });
  for (const bool deformed : {false, true}) {
    add(deformed ? "writeBasalRingsPrism, deformed" : "writeBasalRingsPrism, perfect", [=] {
      Rows basal = indices;
      return sout::writeBasalRingsPrism(basal[0], basal[1], 1, byIndex, cloud, deformed);
    });
  }
  add("writeAllCages", [=] {
    std::vector<cage::Cage> list = {hexagonal, diamond};
    return sout::writeAllCages(kOut, list, ids, byID, cloud, 1);
  });

  add("writeClusterStats",
      [=] { return sout::writeClusterStats(kOut, 1, 100, 5, 10, 25.0, 1); });
  add("writePrismNum",
      [=] { return sout::writePrismNum(kOut, counts, counts, share, 6, 1, 1); });
  add("writeRingNum",
      [=] { return sout::writeRingNum(kOut, 1, counts, share, share, share, 6, 1); });
  add("writeRingNumBulk", [=] { return sout::writeRingNumBulk(kOut, 1, counts, 6, 1); });
  add("writeTopoBulkData",
      [=] { return sout::writeTopoBulkData(kOut, 1, 5, 4, 3, 2, 1, 1); });
  add("writeMoleculeIDsInSlice",
      [=] { return sout::writeMoleculeIDsInSlice(kOut, cloud); });
  add("writeMoleculeIDsExpressionSelectOVITO",
      [=] { return sout::writeMoleculeIDsExpressionSelectOVITO(kOut, cloud); });
  add("writeLAMMPSdumpSlice", [=] { return sout::writeLAMMPSdumpSlice(cloud, kOut); });
  add("writeLAMMPSdumpINT",
      [=] { return sout::writeLAMMPSdumpINT(cloud, rmsd, types, 6, kOut); });
  add("writeLAMMPSdumpCages",
      [=] { return sout::writeLAMMPSdumpCages(cloud, rmsd, types, kOut, 1); });
  add("writeLAMMPSdataAllPrisms",
      [=] { return sout::writeLAMMPSdataAllPrisms(cloud, byIndex, types, 6, kOut); });
  for (const bool monolayer : {true, false}) {
    add(monolayer ? "writeLAMMPSdataAllRings, monolayer" : "writeLAMMPSdataAllRings, bulk", [=] {
      return sout::writeLAMMPSdataAllRings(cloud, byIndex, types, 6, kOut, monolayer);
    });
  }
  add("writeLAMMPSdataTopoBulk",
      [=] { return sout::writeLAMMPSdataTopoBulk(cloud, byIndex, cages, kOut); });
  add("writeDump", [=] { return sout::writeDump(cloud, kOut, "ice.lammpstrj"); });
  add("writeXYZcluster", [=] {
    return sout::writeXYZcluster(kOut, cloud, {0, 1, 2}, 1, cage::cageType::HexC);
  });
  add("clusterCages", [=] {
    // Both cages have the lower ring, so they are one cluster.
    Cloud frame = cloud;
    return tum3::clusterCages(frame, kOut, indices, {hexagonal, hexagonal}, 2, 0);
  });
  add("rdf2Danalysis_AA", [=] {
    std::vector<double> values;
    return rdf2::rdf2Danalysis_AA(kOut, values, cloud, 4.0, 0.5, 1, 1);
  });

  Cloud ice = iceIc(64);
  ice.currentFrame = 1;
  const Rows bonds = nneigh::neighListO(3.5, ice, 1);
  add("getIceType", [=] {
    Cloud frame = ice;
    chill::getCorrel(frame, bonds, false);
    chill::getIceType(frame, bonds, kOut, 1);
    return 0;
  });
  add("getIceTypePlus", [=] {
    Cloud frame = ice;
    chill::getCorrelPlus(frame, bonds, false);
    chill::getIceTypePlus(frame, bonds, kOut, 1);
    return 0;
  });
  add("printIceType", [=] {
    Cloud frame = ice;
    return chill::printIceType(frame, kOut, 1);
  });

  // These take the name of a file, whose directory has to be there.
  all.push_back({"printRDF",
                 [=] {
                   std::vector<double> values = share;
                   return sout::printRDF(kOut + "rdf.dat", values, 0.5, 4);
                 },
                 false});
  all.push_back({"writeCluster",
                 [=] { return sout::writeCluster(cloud, kOut + "cluster.txt", false, 42); },
                 false});
  all.push_back({"prettyPrintYoda",
                 [=] { return gen::prettyPrintYoda(cloud, kOut + "yoda.dat"); }, false});
  all.push_back({"writeHisto",
                 [=] {
                   Cloud frame = cloud;
                   for (auto &point : frame.pts) {
                     point.c_ij.push_back({molSys::bond_type::staggered, 0.5});
                   }
                   return sout::writeHisto(frame, byIndex, rmsd);
                 },
                 false, "./"});
  return all;
}

// What a call reports by an exception, empty when it returns.
std::string saidBy(const std::function<int()> &call) {
  try {
    call();
  } catch (const std::runtime_error &failure) {
    return failure.what();
  }
  return {};
}

std::string because(std::errc code) {
  return ": " + std::make_error_code(code).message();
}

// The files below a place, each by the name its writer has for it.
std::vector<std::string> filesBelow(const std::string &place) {
  std::vector<std::string> files;
  if (fs::is_directory(place)) {
    for (const auto &entry : fs::recursive_directory_iterator(place)) {
      if (!entry.is_directory()) {
        files.push_back(entry.path().lexically_normal().string());
      }
    }
  }
  std::sort(files.begin(), files.end());
  return files;
}

} // namespace

TEST_CASE("Writers of result files name a directory that they cannot make", "[unwritten]") {
  for (const Writer &writer : writers()) {
    if (writer.place != kOut) {
      continue; // The working directory is always there.
    }
    dseams_test::PrivateCwd cwd;
    std::ofstream("../output") << "a file, not a directory\n";
    const std::string said = saidBy(writer.write);
    INFO(writer.name << " says: " << said);
    const std::string begin =
        writer.makesDirectory ? "cannot make directory ../output" : "cannot write ../output/";
    CHECK(said.starts_with(begin));
    // mkdir finds a file under the name of the directory itself.
    CHECK((said.ends_with(because(std::errc::not_a_directory)) ||
           said.ends_with(because(std::errc::file_exists))));
  }
}

TEST_CASE("Writers of result files name a place that is closed to them", "[unwritten]") {
#if defined(_WIN32)
  SKIP("no permission bits");
#else
  if (::geteuid() == 0) {
    SKIP("permission bits do not hold for this user");
  }
  for (const Writer &writer : writers()) {
    dseams_test::PrivateCwd cwd;
    fs::create_directories(writer.place);
    fs::permissions(writer.place, fs::perms::owner_read | fs::perms::owner_exec);
    const std::string said = saidBy(writer.write);
    INFO(writer.name << " says: " << said);
    CHECK((said.starts_with("cannot write ") || said.starts_with("cannot make directory ")));
    CHECK(said.ends_with(because(std::errc::permission_denied)));
    CHECK(filesBelow(writer.place).empty());
  }
#endif
}

TEST_CASE("Writers of result files name each file that a full disk cuts", "[unwritten]") {
  const bool full = fs::exists("/dev/full");
  for (const Writer &writer : writers()) {
    INFO(writer.name);
    std::vector<std::string> files;
    {
      dseams_test::PrivateCwd cwd;
      if (!writer.makesDirectory) {
        fs::create_directories(writer.place);
      }
      CHECK(writer.write() == 0);
      files = filesBelow(writer.place);
      for (const std::string &file : files) {
        INFO(file);
        CHECK(fs::file_size(file) > 0);
      }
    }
    CHECK_FALSE(files.empty());
    if (!full) {
      continue; // Only the way without a fault can be seen here.
    }
    for (const std::string &file : files) {
      dseams_test::PrivateCwd cwd;
      const auto directory = fs::path(file).parent_path();
      if (!directory.empty()) {
        fs::create_directories(directory);
      }
      fs::create_symlink("/dev/full", file);
      CHECK(saidBy(writer.write) ==
            "cannot write " + file + because(std::errc::no_space_on_device));
    }
  }
}

TEST_CASE("A write that fails before the end of a file keeps its reason", "[unwritten]") {
  if (!fs::exists("/dev/full")) {
    SKIP("no device that is always full");
  }
  // 512 lines are more than the buffer of a stream holds.
  const Cloud ice = iceIc(512);
  dseams_test::PrivateCwd cwd;
  REQUIRE(sout::writeDump(ice, "", "whole.lammpstrj") == 0);
  REQUIRE(fs::file_size("whole.lammpstrj") > 12000);
  fs::create_symlink("/dev/full", "cut.lammpstrj");
  CHECK(saidBy([&] { return sout::writeDump(ice, "", "cut.lammpstrj"); }) ==
        "cannot write cut.lammpstrj" + because(std::errc::no_space_on_device));
}

TEST_CASE("writeAllCages tells that a cage was left out", "[unwritten]") {
  const Cloud cloud = twoRings();
  const Rows ids = {{1, 2, 3, 4, 5, 6}, {7, 8, 9, 10, 11, 12}};
  Rows byID;
  for (int i = 0; i < cloud.nop; ++i) {
    byID.push_back({i + 1, (i + 6) % 12 + 1});
  }
  const cage::Cage whole{cage::cageType::HexC, {0, 1}};
  const cage::Cage diamond{cage::cageType::DoubleDiaC, {0, 1}};
  // No atom of the lower ring is bonded to another one of that ring.
  const cage::Cage unordered{cage::cageType::HexC, {0, 0}};
  const cage::Cage unknown{static_cast<cage::cageType>(7), {0, 1}};
  const std::string hexagons = kOut + "cages/hexCages/cage";
  const std::string rings = kOut + "cages/hexBasalRings/basalRings";
  const std::string diamonds = kOut + "cages/doubleDiaCages/cage";
  {
    dseams_test::PrivateCwd cwd;
    std::vector<cage::Cage> list = {unordered, whole, diamond};
    CHECK(sout::writeAllCages(kOut, list, ids, byID, cloud, 1) == 1);
    CHECK(fs::exists(hexagons + "1.dat"));
    CHECK_FALSE(fs::exists(rings + "1.dat"));
    CHECK(fs::exists(hexagons + "2.dat"));
    CHECK(fs::exists(rings + "2.dat"));
    CHECK(fs::exists(diamonds + "1.dat"));
  }
  {
    dseams_test::PrivateCwd cwd;
    std::vector<cage::Cage> list = {unknown, whole, diamond};
    CHECK(sout::writeAllCages(kOut, list, ids, byID, cloud, 1) == 1);
    CHECK(fs::exists(hexagons + "1.dat"));
    CHECK(fs::exists(rings + "1.dat"));
    CHECK(fs::exists(diamonds + "1.dat"));
  }
  {
    dseams_test::PrivateCwd cwd;
    std::vector<cage::Cage> list = {whole, diamond};
    CHECK(sout::writeAllCages(kOut, list, ids, byID, cloud, 1) == 0);
  }
}

TEST_CASE("Writers with nothing to write return 1 and leave no file", "[unwritten]") {
  const Cloud cloud = twoRings();
  const Rows ids = {{1, 2, 3, 4, 5, 6}, {7, 8, 9, 10, 11, 12}};
  Rows indices = {{0, 1, 2, 3, 4, 5}, {6, 7, 8, 9, 10, 11}};
  // No atom has a neighbour.
  Rows alone;
  for (int i = 0; i < cloud.nop; ++i) {
    alone.push_back({i});
  }
  std::vector<cage::Cage> none;
  dseams_test::PrivateCwd cwd;
  for (const char *directory : {"../output/cages/hexBasalRings", "../output/perfect/basalRings",
                                "../output/deformed/basalRings"}) {
    fs::create_directories(directory);
  }
  CHECK(sout::writeLAMMPSdata(cloud, {}, {}) == 1);
  CHECK(sout::writeLAMMPSdataPrisms(cloud, ids, false, "", {}, alone) == 1);
  CHECK(sout::writeLAMMPSdataCages(cloud, ids, none, cage::cageType::HexC, 0) == 1);
  CHECK(sout::writeAllCages(kOut, none, ids, alone, cloud, 1) == 1);
  CHECK(sout::writeBasalRingsHex({0, 1}, 1, alone, ids) == 1);
  CHECK(sout::writeBasalRingsPrism(indices[0], indices[1], 1, alone, cloud, false) == 1);
  CHECK(sout::writeBasalRingsPrism(indices[0], indices[1], 1, alone, cloud, true) == 1);
  CHECK(filesBelow(kOut).empty());
}
