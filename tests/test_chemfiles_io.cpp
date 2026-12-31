// Copyright (c) d-SEAMS developers
#include "fresh_temp.hpp"
#include "open_files.hpp"
#include "same_cloud.hpp"
#include "settled_files.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <Eigen/Dense>
#include <bop.hpp>
#include <chemfiles.hpp>
#include <franzblau.hpp>
#include <neighbours.hpp>
#include <seams_input.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

namespace {

namespace fs = std::filesystem;
using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

std::map<int, int> ringSizes(Cloud cloud, int type) {
  std::map<int, int> hist;
  if (cloud.nop <= 0) {
    return hist;
  }
  auto rows = nneigh::neighListO(3.5, cloud, type);
  auto index = nneigh::neighbourListByIndex(cloud, rows);
  for (const auto &ring : primitive::ringNetwork(index, 6)) {
    hist[static_cast<int>(ring.size())] += 1;
  }
  return hist;
}

std::map<int, int> iceCounts(Cloud cloud, int type) {
  std::map<int, int> hist;
  auto rows = nneigh::neighListO(3.5, cloud, type);
  chill::getCorrelPlus(cloud, rows, false);
  chill::getIceTypePlusNoPrint(cloud, rows, false);
  for (const auto &point : cloud.pts) {
    if (point.type == type) {
      hist[static_cast<int>(point.iceType)] += 1;
    }
  }
  return hist;
}

void writeAtoms(const fs::path &path, const std::string &format,
                const std::vector<std::array<double, 3>> &xyz,
                const std::array<double, 3> &lengths, const std::string &name) {
  chemfiles::Frame frame;
  frame.set_cell(chemfiles::UnitCell(
      chemfiles::Vector3D(lengths[0], lengths[1], lengths[2])));
  for (const auto &p : xyz) {
    frame.add_atom(chemfiles::Atom(name),
                   chemfiles::Vector3D(p[0], p[1], p[2]));
  }
  if (format == std::string("XTC")) {
    frame.set("xtc_precision", 1000000.0);
  }
  chemfiles::Trajectory out(path.string(), 'w', format);
  out.write(frame);
}

std::vector<std::array<double, 3>> oxygenCoords(const std::string &dump,
                                                int type) {
  Cloud native;
  native = sinp::readLammpsTrjO(dump, 1, native, type);
  std::vector<std::array<double, 3>> xyz;
  xyz.reserve(static_cast<std::size_t>(native.nop));
  for (const auto &point : native.pts) {
    xyz.push_back({point.x, point.y, point.z});
  }
  return xyz;
}

} // namespace

TEST_CASE("a caught exception keeps its text", "[chemfiles]") {
  try {
    throw std::runtime_error("XYZ header is not an atom count.");
  } catch (...) {
    REQUIRE(sinp::currentExceptionText() == "XYZ header is not an atom count.");
  }
  try {
    throw 1;
  } catch (...) {
    REQUIRE(sinp::currentExceptionText() == "unhandled error");
  }
}

TEST_CASE("chemfiles matches the native LAMMPS and XYZ readers",
          "[chemfiles]") {
  Cloud native;
  native = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, native, 2);
  Cloud via = sinp::openFrame("traj/exampleTraj.lammpstrj", 1, 2);
  REQUIRE(native.nop > 10);
  REQUIRE(via.nop == native.nop);
  REQUIRE(via.box.size() >= 3);
  for (int k = 0; k < 3; ++k) {
    REQUIRE_THAT(via.box[static_cast<std::size_t>(k)],
                 Catch::Matchers::WithinAbs(native.box[static_cast<std::size_t>(k)],
                                            1e-6));
  }
  for (int i = 0; i < native.nop; ++i) {
    REQUIRE(via.pts[static_cast<std::size_t>(i)].type ==
            native.pts[static_cast<std::size_t>(i)].type);
    REQUIRE(via.pts[static_cast<std::size_t>(i)].atomID ==
            native.pts[static_cast<std::size_t>(i)].atomID);
    REQUIRE_THAT(via.pts[static_cast<std::size_t>(i)].x,
                 Catch::Matchers::WithinAbs(native.pts[static_cast<std::size_t>(i)].x,
                                            1e-4));
    REQUIRE_THAT(via.pts[static_cast<std::size_t>(i)].y,
                 Catch::Matchers::WithinAbs(native.pts[static_cast<std::size_t>(i)].y,
                                            1e-4));
    REQUIRE_THAT(via.pts[static_cast<std::size_t>(i)].z,
                 Catch::Matchers::WithinAbs(native.pts[static_cast<std::size_t>(i)].z,
                                            1e-4));
  }
  REQUIRE(ringSizes(via, 2) == ringSizes(native, 2));
  REQUIRE(iceCounts(via, 2) == iceCounts(native, 2));

  const auto path = dseams_test::freshFile("dseams_chem_native.xyz");
  {
    std::ofstream out(path);
    out << native.nop << "\nbox\n";
    for (const auto &point : native.pts) {
      out << "O " << point.x << " " << point.y << " " << point.z << "\n";
    }
  }
  auto xyzNative = sinp::readXYZ(path.string());
  Cloud xyzChem;
  xyzChem = sinp::readChemfiles(path.string(), 1, xyzChem, -1);
  REQUIRE(xyzChem.nop == xyzNative.nop);
  REQUIRE(xyzChem.nop == native.nop);
  for (int i = 0; i < xyzNative.nop; ++i) {
    REQUIRE_THAT(xyzChem.pts[static_cast<std::size_t>(i)].x,
                 Catch::Matchers::WithinAbs(
                     xyzNative.pts[static_cast<std::size_t>(i)].x, 1e-4));
    REQUIRE_THAT(xyzChem.pts[static_cast<std::size_t>(i)].y,
                 Catch::Matchers::WithinAbs(
                     xyzNative.pts[static_cast<std::size_t>(i)].y, 1e-4));
    REQUIRE_THAT(xyzChem.pts[static_cast<std::size_t>(i)].z,
                 Catch::Matchers::WithinAbs(
                     xyzNative.pts[static_cast<std::size_t>(i)].z, 1e-4));
  }
  fs::remove(path);
}

TEST_CASE("XTC DCD and NetCDF carry the same census as the dump",
          "[chemfiles]") {
  const auto xyz = oxygenCoords("traj/exampleTraj.lammpstrj", 2);
  REQUIRE(xyz.size() > 10);
  Cloud native;
  native = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, native, 2);
  const std::array<double, 3> lengths = {
      native.box[0], native.box[1], native.box[2]};
  const auto nativeRings = ringSizes(native, 2);
  const auto dir = dseams_test::freshDir();
  const struct {
    const char *file;
    const char *format;
    double tol;
    bool census;
  } formats[] = {
      {"dseams_chem.dcd", "DCD", 1e-4, true},
      {"dseams_chem.xtc", "XTC", 1e-3, true},
      {"dseams_chem.nc", "Amber NetCDF", 1e-4, true},
      {"dseams_chem.gro", "GRO", 1e-2, false},
      {"dseams_chem.pdb", "PDB", 1e-2, false},
  };
  for (const auto &fmt : formats) {
    const auto path = dir / fmt.file;
    writeAtoms(path, fmt.format, xyz, lengths, "O");
    Cloud got = sinp::openFrame(path.string(), 1, -1);
    INFO(fmt.file);
    REQUIRE(got.nop == native.nop);
    for (int i = 0; i < got.nop; ++i) {
      REQUIRE_THAT(got.pts[static_cast<std::size_t>(i)].x,
                   Catch::Matchers::WithinAbs(
                       native.pts[static_cast<std::size_t>(i)].x, fmt.tol));
    }
    if (fmt.census) {
      REQUIRE(ringSizes(got, got.pts[0].type) == nativeRings);
      REQUIRE(iceCounts(got, got.pts[0].type) == iceCounts(native, 2));
    }
    fs::remove(path);
  }
}

TEST_CASE("water names and a selection split oxygen from hydrogen",
          "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_water.xyz");
  {
    std::ofstream out(path);
    out << "3\n\nO 0 0 0\nH 1 0 0\nHW 0 1 0\n";
  }
  Cloud all;
  sinp::ChemfilesRead request;
  request.frame = 1;
  request.typeFilter = -1;
  all = sinp::readChemfiles(path.string(), all, request);
  REQUIRE(all.nop == 3);
  REQUIRE(all.pts[0].type == 8);
  REQUIRE(all.pts[1].type == 1);
  REQUIRE(all.pts[2].type == 1);

  Cloud guessed = sinp::openFrame(path.string(), 1, 0);
  REQUIRE(guessed.nop == 1);
  REQUIRE(guessed.pts[0].type == 8);
  Cloud selected = sinp::openFrame(path.string(), 1, 8, "name O");
  REQUIRE(selected.nop == 1);
  REQUIRE(selected.pts[0].type == 8);

  request.selection = "name H";
  request.guessOxygen = false;
  Cloud hydrogens;
  hydrogens = sinp::readChemfiles(path.string(), hydrogens, request);
  REQUIRE(hydrogens.nop == 1);
  REQUIRE(hydrogens.pts[0].type == 1);

  request.selection = "name O";
  request.typeFilter = 8;
  Cloud both;
  both = sinp::readChemfiles(path.string(), both, request);
  REQUIRE(both.nop == 1);

  request.selection = "name Zz";
  Cloud none;
  none = sinp::readChemfiles(path.string(), none, request);
  REQUIRE(none.nop == 0);

  request.selection = "this is not a selection";
  request.typeFilter = -1;
  Cloud bad;
  bad = sinp::readChemfiles(path.string(), bad, request);
  REQUIRE(bad.nop == 0);

  request.selection.clear();
  request.frame = 0;
  Cloud early;
  early = sinp::readChemfiles(path.string(), early, request);
  REQUIRE(early.nop == 0);

  request.frame = 4;
  Cloud late;
  late = sinp::readChemfiles(path.string(), late, request);
  REQUIRE(late.nop == 0);
  fs::remove(path);
}

TEST_CASE("confined-fluid names filter residues and map force-field sites",
          "[chemfiles][confined]") {
  const std::string path = "traj/confined_water_40.gro";
  sinp::ChemfilesRead request;
  request.frame = 1;
  request.typeFilter = -1;
  request.load.excludedResidueNames = {"SOLX"};
  request.load.excludedAtomNames = {"MW"};
  request.load.typeMap = {
      {"O_2", 21}, {"N_2", 22}, {"C_3", 23},
      {"C_2", 24}, {"C_R", 25}, {"H_", 26},
  };
  Cloud cloud;
  cloud = sinp::readChemfiles(path, cloud, request);
  REQUIRE(cloud.nop == 1320);

  std::map<int, int> count;
  for (const auto &atom : cloud.pts) {
    count[atom.type] += 1;
  }
  REQUIRE(count[8] == 40);
  REQUIRE(count[1] == 80);
  REQUIRE(count[21] == 60);
  REQUIRE(count[22] == 60);
  REQUIRE(count[23] == 120);
  REQUIRE(count[24] == 120);
  REQUIRE(count[25] == 360);
  REQUIRE(count[26] == 480);

  request.load.typeMap.clear();
  Cloud fallback;
  fallback = sinp::readChemfiles(path, fallback, request);
  REQUIRE(fallback.nop == cloud.nop);
  for (const auto &atom : fallback.pts) {
    REQUIRE(atom.type > 0);
  }

  request.load.residueNames = {"SOL"};
  request.load.atomNames = {"OW", "HW1", "HW2"};
  Cloud water;
  water = sinp::readChemfiles(path, water, request);
  REQUIRE(water.nop == 120);
}

TEST_CASE("a numeric dump guesses type 2 and then type 1", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_types.xyz");
  {
    std::ofstream out(path);
    out << "3\n\n1 0 0 0\n1 1 0 0\n3 2 0 0\n";
  }
  Cloud guessed = sinp::openFrame(path.string(), 1, 0);
  REQUIRE(guessed.nop == 2);
  REQUIRE(guessed.pts[0].type == 1);

  {
    std::ofstream out(path);
    out << "2\n\n2 0 0 0\n1 3 0 0\n";
  }
  guessed = sinp::openFrame(path.string(), 1, 0);
  REQUIRE(guessed.nop == 1);
  REQUIRE(guessed.pts[0].type == 2);

  Cloud missing = sinp::openFrame("no/such/trajectory.lammpstrj", 1, -1);
  REQUIRE(missing.nop == 0);
  const auto junkDump = dseams_test::freshFile("dseams_chem_junk.lammpstrj");
  const auto junkXyz = dseams_test::freshFile("dseams_chem_junk.xyz");
  {
    std::ofstream out(junkDump);
    out << "this is not a dump\n";
    std::ofstream xyz(junkXyz);
    xyz << "not an xyz either\n";
  }
  REQUIRE(sinp::openFrame(junkDump.string(), 1, -1).nop == 0);
  REQUIRE(sinp::openFrame(junkDump.string(), 1, 2).nop == 0);
  REQUIRE(sinp::openFrame(junkDump.string(), 1, 0).nop == 0);
  // Ids are 1..N, so the early native path does not apply. The coordinate
  // is not a number, so chemfiles refuses the frame and the type filter
  // falls through to the native oxygen reader.
  const auto oneToN = dseams_test::freshFile("dseams_chem_oneton.lammpstrj");
  {
    std::ofstream out(oneToN);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id type x y z\n1 2 not-a-coordinate 0 0\n";
  }
  REQUIRE(sinp::openFrame(oneToN.string(), 1, 2).nop == 0);
  fs::remove(oneToN);
  REQUIRE_THROWS_AS(sinp::openFrame(junkXyz.string(), 1, -1), std::runtime_error);
  fs::remove(junkDump);
  fs::remove(junkXyz);
  REQUIRE(sinp::chemfilesSteps("no/such/trajectory.lammpstrj") == -1);
  REQUIRE_FALSE(sinp::forEachChemfilesFrame(
      "no/such/trajectory.lammpstrj", 1, 1, -1, "", 0, 1,
      [&](int, Cloud &) {}));
  REQUIRE_THROWS_AS(sinp::openFrame("noextension", 1, -1),
                    std::runtime_error);
  REQUIRE(sinp::chemfilesSteps(path.string()) == 1);
  fs::remove(path);
}

TEST_CASE("the guess takes the names of a LAMMPS file before its types", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const std::string dump = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n"
                           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n";
  const std::string bare = dump + "ITEM: ATOMS id type x y z\n1 1 1 5 4\n2 2 2 5 4\n3 4 3 5 4\n";
  const std::string named = dump + "ITEM: ATOMS id type element x y z\n"
                                   "1 1 OW 1 5 4\n2 2 HW 2 5 4\n3 2 HW 3 5 4\n";
  const std::string data = "three atoms\n\n3 atoms\n2 atom types\n\n"
                           "0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
                           "Masses\n\n1 15.9994\n2 1.00794\n\nAtoms # full\n\n";
  struct File {
    std::string name;
    std::string text; // chemfiles writes a file that has none here
    std::unordered_map<std::string, int> typeMap;
    std::string kept; // the place along x and the type of each atom that stays
  };
  const std::vector<File> files = {
      {"bare.lammpstrj", bare, {}, "2:2 "},
      // An atom that the type map makes an oxygen is one.
      {"mapped.lammpstrj", bare, {{"4", 8}}, "3:8 "},
      {"named.lammpstrj", named, {}, "1:1 "},
      {"renamed.lammpstrj", named, {{"OW", 5}}, "1:5 "},
      {"bare.lammpsdata", data + "1 1 1 0 1 5 4\n2 1 2 0 2 5 4\n3 1 2 0 3 5 4\n", {}, "2:2 3:2 "},
      // The comment behind an atom line is the name and the type of that atom.
      {"named.lammpsdata", data + "1 1 1 0 1 5 4 # O\n2 1 2 0 2 5 4 # H\n3 1 2 0 3 5 4 # H\n", {},
       "1:8 "},
      // An 8 is a type like any other there.
      {"eight.lammpsdata",
       "three atoms\n\n3 atoms\n8 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n"
       "Atoms # full\n\n1 1 1 0 1 5 4\n2 1 8 0 2 5 4\n3 1 8 0 3 5 4\n",
       {}, "1:1 "},
      // The names of an XYZ file may be atomic numbers.
      {"numbers.xyz", "3\n\n8 1 5 4\n1 2 5 4\n1 3 5 4\n", {}, "1:8 "},
      // Outside a LAMMPS file a type map can give the oxygens several types.
      {"mapped.xyz", "3\n\nO 1 5 4\nOW 2 5 4\nH 3 5 4\n", {{"O", 5}}, "1:5 2:8 "},
      // A file of elements without an oxygen keeps every atom.
      {"argon.xyz", "3\n\nAr 1 5 4\nAr 2 5 4\nAr 3 5 4\n", {}, "1:18 2:18 3:18 "},
      {"packed.lammpstrj.gz", "", {}, "1:1 "},
      {"packed.lammpstrj.bz2", "", {}, "1:1 "},
      {"packed.lammpstrj.xz", "", {}, "1:1 "}};
  for (const auto &file : files) {
    INFO(file.name);
    const std::string path = (dir / file.name).string();
    if (file.text.empty()) {
      chemfiles::Frame frame;
      frame.set_cell(chemfiles::UnitCell(chemfiles::Vector3D(10, 10, 10)));
      frame.add_atom(chemfiles::Atom("O", "1"), chemfiles::Vector3D(1, 5, 4));
      frame.add_atom(chemfiles::Atom("H", "2"), chemfiles::Vector3D(2, 5, 4));
      frame.add_atom(chemfiles::Atom("H", "2"), chemfiles::Vector3D(3, 5, 4));
      chemfiles::Trajectory(path, 'w').write(frame);
    } else {
      std::ofstream(path) << file.text;
    }
    sinp::ChemfilesLoadOptions options;
    options.typeMap = file.typeMap;
    CHECK(sinp::openFrame(path, 1, -1, "", options).nop == 3);
    std::string kept;
    for (const auto &pt : sinp::openFrame(path, 1, 0, "", options).pts) {
      kept += std::to_string(std::lround(pt.x)) + ":" + std::to_string(pt.type) + " ";
    }
    CHECK(kept == file.kept);
    sinp::dropLammpsDumpIndex(path);
  }
  fs::remove_all(dir);
}

TEST_CASE("an atom count after the ATOMS header stays inside the id scan",
          "[chemfiles]") {
  // capi_read_fuzzer: the id table was sized before NUMBER OF ATOMS grew.
  const auto late = dseams_test::freshFile("dseams_chem_late_count.lammpstrj");
  {
    std::ofstream out(late);
    out << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id type x y z\n"
           "ITEM: NUMBER OF ATOMS\n4\n"
           "3 1 1.0 1.0 1.0\n4 1 2.0 2.0 2.0\n";
  }
  for (const int frame : {1, 2}) {
    for (const int type : {-1, 0, 1}) {
      try {
        (void)sinp::openFrame(late.string(), frame, type);
      } catch (const std::exception &) {
      }
    }
  }
  fs::remove(late);
}

TEST_CASE("a MOL2 molecule with no counts line is an error", "[chemfiles]") {
  // capi_read_fuzzer: chemfiles 0.10.4 read counts[0] of an empty split.
  // The vendored copy is patched; an installed copy is refused by the
  // check in src/chemfiles_io.cpp.
  const auto mol2 = dseams_test::freshFile("dseams_chem_no_counts.mol2");
  {
    std::ofstream out(mol2);
    out << "@<TRIPOS>MOLECULE\nwater\n\n@<TRIPOS>ATOM\n";
  }
  REQUIRE(sinp::chemfilesSteps(mol2.string()) == -1);
  REQUIRE_THROWS_AS(sinp::openFrame(mol2.string(), 1, -1),
                    std::runtime_error);
  fs::remove(mol2);
}

namespace {

// What chemfiles 0.10.4 writes for an atom with no residue: label_seq_id
// "." and no label_entity_id column. Reading it back segfaults in
// mmCIFFormat::read of the stock library.
std::string mmcifAtomSite(const std::string &columns, const std::string &row) {
  return "data_test\n#\n_cell.length_a 10.0\n_cell.length_b 11.0\n"
         "_cell.length_c 12.0\n_cell.length_alpha 90.0\n"
         "_cell.length_beta 90.0\n_cell.length_gamma 90.0\n#\nloop_\n" +
         columns + row + "\n";
}

const char *const kSiteColumns =
    "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
    "_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
    "_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
    "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";

fs::path writeMmcif(const char *name, const std::string &text) {
  const auto path = dseams_test::freshFile(name);
  std::ofstream out(path);
  out << text;
  return path;
}

} // namespace

TEST_CASE("an mmCIF atom_site with no label_entity_id and an unset label_seq_id",
          "[chemfiles]") {
  // The vendored copy is patched to read these files. An installed copy
  // is refused by the check in src/chemfiles_io.cpp before chemfiles opens
  // the file, so the stock library never reaches the missing column.
  for (const char *unset : {".", "?"}) {
    const auto path = writeMmcif(
        "dseams_chem_unset_seq.mmcif",
        mmcifAtomSite(kSiteColumns, std::string("HETATM 1 O O HOH A ") + unset +
                                        " 1.000 2.000 3.000"));
#ifdef SEAMS_CHEMFILES_PATCHED
    REQUIRE(sinp::chemfilesSteps(path.string()) == 1);
    Cloud cloud = sinp::openFrame(path.string(), 1, -1);
    REQUIRE(cloud.nop == 1);
    REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(1.0, 1e-4));
#else
    REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
    REQUIRE(sinp::openFrame(path.string(), 1, -1).nop == 0);
    std::size_t seen = 0;
    sinp::forEachChemfilesStep(
        path.string(), 1, -1, -1,
        [&](int, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
          seen += cloud.pts.size();
        });
    REQUIRE(seen == 0);
#endif
    fs::remove(path);
  }
}

TEST_CASE("an unset label_seq_id after a numeric one is also refused",
          "[chemfiles]") {
  const auto path = writeMmcif(
      "dseams_chem_late_unset_seq.mmcif",
      mmcifAtomSite(kSiteColumns,
                    "ATOM 1 N N ALA A 1 1.000 2.000 3.000\n"
                    "HETATM 2 O O 'HO H' A . 4.000 5.000 6.000"));
#ifdef SEAMS_CHEMFILES_PATCHED
  REQUIRE(sinp::chemfilesSteps(path.string()) == 1);
#else
  REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
#endif
  fs::remove(path);
}

TEST_CASE("an mmCIF atom_site with a label_entity_id column is not refused",
          "[chemfiles]") {
  const auto path = writeMmcif(
      "dseams_chem_entity_seq.mmcif",
      mmcifAtomSite(std::string(kSiteColumns) + "_atom_site.label_entity_id\n",
                    "HETATM 1 O O HOH A . 1.000 2.000 3.000 1"));
  REQUIRE(sinp::chemfilesSteps(path.string()) == 1);
  fs::remove(path);
}

TEST_CASE("an mmCIF file without a data block is an error", "[chemfiles]") {
  const auto mmcif = dseams_test::freshFile("dseams_chem_no_data.mmcif");
  {
    std::ofstream out(mmcif);
    out << "loop_\n_atom_site.label_atom_id\nO1\n";
  }
  REQUIRE(sinp::chemfilesSteps(mmcif.string()) == -1);
  REQUIRE_THROWS_AS(sinp::openFrame(mmcif.string(), 1, -1),
                    std::runtime_error);
  fs::remove(mmcif);
}

namespace {

// The extensions cmake/patches/chemfiles-0.10.4-molfiles.patch adds.
// ABINIT, DL_POLY_4 HISTORY, VMD Tinker and Gaussian Logfile have none
// (.log is GAMESS, .arc is chemfiles' own Tinker).
const char *const molfileExtensions[] = {
    "bgf", "binpos", "car", "cor", "cpmd", "cube", "dlpolyconfig",
    "dlpolyhist", "dms", "dtr", "g96", "js", "log", "mae", "mdf", "coor",
    "out", "parm", "parm7", "pqr", "rst7", "OUTCAR", "POSCAR", "XDATCAR",
    "VASP_XDATCAR5", "xml", "vsf", "vtf", "xbgf", "xsf"};

std::string chemfilesOpenError(const fs::path &path) {
  try {
    chemfiles::Trajectory trajectory(path.string());
  } catch (const chemfiles::Error &err) {
    return err.what();
  }
  return {};
}

} // namespace

TEST_CASE("every VMD molfile reader is registered", "[chemfiles][molfile]") {
  std::set<std::string> names;
  for (const auto &format : chemfiles::formats_list()) {
    names.insert(format.get().name);
  }
  for (const char *name :
       {"TRJ", "PSF", "Molden", "ABINIT", "MSI Biograf Format",
        "Scripps Binpos", "InsightII car", "CHARMM Coordinates", "CPMD",
        "Gaussian Cube", "DL_POLY_C HISTORY", "DL_POLY_4 HISTORY",
        "DL_POLY CONFIG", "DESRES Trajectory", "GAMESS", "js",
        "Maestro File", "InsightII MDF", "NAMD Binary Coordinates",
        "AMBER7 Parm", "AMBER Parm", "PQR", "AMBER7 Restart", "VMD Tinker",
        "VASP_XDATCAR5", "VASP_OUTCAR", "VASP_POSCAR", "VASP_XDATCAR",
        "VASP_xml", "VTF structure format", "VTF trajectory format",
        "Internal Paratool Format", "(Animated) XCrySDen Structure File",
        "DESRES Molecular Structure", "Gromacs g96", "CPMD 3.x output",
        "Gaussian Logfile (g94,g98,g03)"}) {
    INFO(name);
    REQUIRE(names.count(name) == 1);
  }
}

TEST_CASE("PQR, cube and AMBER7 restart frames hold the water molecule",
          "[chemfiles][molfile]") {
  const double water[3][3] = {{0, 0, 0}, {0.957, 0, 0}, {-0.24, 0.927, 0}};
  for (const char *path :
       {"molfile/water.pqr", "molfile/water.cube", "molfile/water.rst7"}) {
    INFO(path);
    REQUIRE(sinp::chemfilesSteps(path) == 1);
    Cloud cloud = sinp::openFrame(path, 1, -1);
    REQUIRE(cloud.nop == 3);
    for (std::size_t i = 0; i < 3; ++i) {
      REQUIRE_THAT(cloud.pts[i].x, Catch::Matchers::WithinAbs(water[i][0], 1e-5));
      REQUIRE_THAT(cloud.pts[i].y, Catch::Matchers::WithinAbs(water[i][1], 1e-5));
      REQUIRE_THAT(cloud.pts[i].z, Catch::Matchers::WithinAbs(water[i][2], 1e-5));
    }
  }
}

TEST_CASE("an XSF frame carries its 10 A cell", "[chemfiles][molfile]") {
  REQUIRE(sinp::chemfilesSteps("molfile/water.xsf") == 1);
  Cloud cloud = sinp::openFrame("molfile/water.xsf", 1, -1);
  REQUIRE(cloud.nop == 3);
  REQUIRE(cloud.box.size() >= 3);
  for (std::size_t k = 0; k < 3; ++k) {
    REQUIRE_THAT(cloud.box[k], Catch::Matchers::WithinAbs(10.0, 1e-5));
  }
  REQUIRE_THAT(cloud.pts[1].x, Catch::Matchers::WithinAbs(0.957, 1e-5));
  // The plugin wraps the third atom, at x = -0.24, into the cell.
  REQUIRE_THAT(cloud.pts[2].x, Catch::Matchers::WithinAbs(9.76, 1e-5));
  REQUIRE_THAT(cloud.pts[2].y, Catch::Matchers::WithinAbs(0.927, 1e-5));
}

TEST_CASE("each molfile extension reaches its reader", "[chemfiles][molfile]") {
  // Only the molfile wrapper reports an empty file this way, so the
  // message proves the extension picked a molfile reader, and no plugin
  // runs on the empty file.
  const auto dir = dseams_test::freshDir();
  for (const char *ext : molfileExtensions) {
    const auto path = dir / (std::string("empty.") + ext);
    { std::ofstream out(path); }
    INFO(path.string());
    REQUIRE(chemfilesOpenError(path).find("is empty") != std::string::npos);
    REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
    REQUIRE(sinp::openFrame(path.string(), 1, -1).nop == 0);
  }
  const auto unknown = dir / "empty.zzz";
  { std::ofstream out(unknown); }
  REQUIRE(chemfilesOpenError(unknown).find("can not find a format") !=
          std::string::npos);
  fs::remove_all(dir);
}

TEST_CASE("a molfile plugin that finds no atoms is an error",
          "[chemfiles][molfile]") {
  // Unpatched, nsteps() hands rst7 a null timestep and an atom count of
  // zero sizes the frame from garbage; both crashed the process. With no
  // field on its second line, rst7 loops forever.
  const auto dir = dseams_test::freshDir();
  const auto write = [&](const char *name, const char *text) {
    const auto path = dir / name;
    std::ofstream out(path, std::ios::binary);
    out << text;
    return path;
  };
  const auto words = write("words.rst7", "a title\nno count here\n");
  REQUIRE(chemfilesOpenError(words).find("found no atoms") != std::string::npos);
  REQUIRE(sinp::chemfilesSteps(words.string()) == -1);
  REQUIRE(sinp::openFrame(words.string(), 1, -1).nop == 0);
  for (const auto &uncounted : {write("title.rst7", "a title and nothing else\n"),
                                write("spaces.rst7", "a title\n  \t ")}) {
    REQUIRE(chemfilesOpenError(uncounted).find("no atom count") != std::string::npos);
    REQUIRE(sinp::chemfilesSteps(uncounted.string()) == -1);
    REQUIRE(sinp::openFrame(uncounted.string(), 1, -1).nop == 0);
  }
  // A DESRES trajectory is a directory. An empty one is not "empty"; it
  // has no timekeys.
  const auto dtr = dir / "none.dtr";
  fs::create_directories(dtr);
  const auto dtrError = chemfilesOpenError(dtr);
  REQUIRE(dtrError.find("is not a DESRES trajectory: it has no timekeys file") !=
          std::string::npos);
  REQUIRE(dtrError.find("is empty") == std::string::npos);
  fs::remove_all(dir);
}

TEST_CASE("hostile molfile inputs fail instead of crashing or hanging",
          "[chemfiles][molfile]") {
  // Each input is a file that used to crash or spin inside a plugin:
  // mdf truncated on @molecule, an AMBER7 parm token longer than the
  // scan buffer, a VTF line past the old 255-byte buffer, a negative VTF
  // id, a multi-billion VTF id, a VTF name longer than the 16-byte field,
  // an AMBER7 restart whose atom count does not fit in the file, and a
  // VMD Tinker file with the same kind of count. .arc is chemfiles' own
  // Tinker, so that one is opened by format name.
  const auto dir = dseams_test::freshDir();
  const auto write = [&](const char *name, const std::string &text) {
    const auto path = dir / name;
    std::ofstream out(path, std::ios::binary);
    out << text;
    return path;
  };
  const auto refuse = [&](const fs::path &path) {
    INFO(path.string());
    const auto error = chemfilesOpenError(path);
    REQUIRE(error.find("could not open") != std::string::npos);
    REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
    REQUIRE(sinp::openFrame(path.string(), 1, -1).nop == 0);
  };
  refuse(write("trunc.mdf", "@molecule test\n"));
  refuse(write("huge.parm7", std::string(4096, 'X')));
  refuse(write("long.vtf", std::string(4000, 'A') + "\n"));
  refuse(write("neg.vtf", "atom -5:-1 name O\n"));
  refuse(write("hugeid.vtf", "atom 0:999999999 name O\n"));
  refuse(write("widename.vtf", "atom 0 name " + std::string(64, 'N') + "\n"));
  refuse(write("huge.rst7", "title\n2000000000\n"));
  const auto tinker = write("huge.arc", "  99999999 water\n   1 O 0.0 0.0 0.0\n");
  std::string tinkerError;
  try {
    chemfiles::Trajectory trajectory(tinker.string(), 'r', "VMD Tinker");
    (void)trajectory.nsteps();
  } catch (const chemfiles::Error &err) {
    tinkerError = err.what();
  }
  REQUIRE(tinkerError.find("could not open") != std::string::npos);
  fs::remove_all(dir);
}

TEST_CASE("a header count or a truncated text file is an error",
          "[chemfiles][molfile]") {
  // A second pass over every format. These used to crash, spin, or
  // allocate until the process died. Each one has to say why it failed.
  const auto dir = dseams_test::freshDir();
  const auto write = [&](const char *name, const std::string &text) {
    const auto path = dir / name;
    std::ofstream out(path, std::ios::binary);
    out << text;
    return path;
  };
  const auto refuseAs = [&](const fs::path &path, const char *format, const char *needle) {
    INFO(path.string() << " as " << format);
    std::string error;
    try {
      chemfiles::Trajectory trajectory(path.string(), 'r', format);
      // nsteps() only counts. Several of these fail while reading a frame.
      if (trajectory.nsteps() > 0) {
        (void)trajectory.read();
      }
    } catch (const chemfiles::Error &err) {
      error = err.what();
    }
    REQUIRE(error.find(needle) != std::string::npos);
    REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
    REQUIRE(sinp::openFrame(path.string(), 1, -1).nop == 0);
  };
  refuseAs(write("spaces.mmcif", " \r\n \t\r\n"), "mmCIF", "_atom_site");
  refuseAs(write("notdata.data", "3\nwater\nO 0 0 0\n"), "LAMMPS Data",
           "expected section name");
  refuseAs(write("huge.data", "title\n\n2000000000 atoms\n1 atom types\n\nAtoms\n\n"),
           "LAMMPS Data", "does not fit");
  refuseAs(write("rand.tpr", std::string(512, '\x5a')), "TPR", "does not fit");
  refuseAs(write("huge.psf", "PSF\n\n       1 !NTITLE\n REMARKS\n\n  2000000000 !NATOM\n"),
           "PSF", "does not fit");
  refuseAs(write("trunc.POSCAR", "title\n2000000000\n"), "VASP_POSCAR",
           "could not open");
  refuseAs(write("huge.POSCAR", "title\n1.0\n1 0 0\n0 1 0\n0 0 1\n2000000000\n"),
           "VASP_POSCAR", "does not fit");
  refuseAs(write("huge.VASP_XDATCAR5", "title\n2000000000\n"), "VASP_XDATCAR5",
           "does not fit");
  refuseAs(write("huge.parm7",
                 "%VERSION  VERSION_STAMP = V0001.000  DATE = 01/01/00  00:00:00\n"
                 "%FLAG TITLE\n%FORMAT(20a4)\nwater\n"
                 "%FLAG POINTERS\n%FORMAT(10I8)\n"
                 "2000000000       1       0       0       0       0       0       0       0       0\n"
                 "       0       1       0       0       0       0       0       0       0       0\n"
                 "       0       0       0       0       0       0       0       0       0       0\n"
                 "       0\n"),
           "AMBER7 Parm", "could not open");
  std::string js = "JS Binary Structure and Trajectory File Format";
  const uint32_t words[] = {0x31337u, 0x12345678u, 2u, 15u, 2000000000u, 0u};
  for (uint32_t word : words) {
    for (int byte = 0; byte < 4; ++byte) {
      js.push_back(static_cast<char>((word >> (8 * byte)) & 0xffu));
    }
  }
  refuseAs(write("huge.js", js), "js", "does not fit");
  refuseAs(write("huge.cor", "  99999999 water\n   1 O 0.0 0.0 0.0\n"),
           "CHARMM Coordinates", "does not fit");
  fs::remove_all(dir);
}

TEST_CASE("one open chemfiles trajectory gives the clouds of single reads",
          "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_live.xyz");
  {
    std::ofstream out(path);
    out << "2\n\nO 0 0 0\nH 1 0 0\n2\n\nO 1 0 0\nH 2 0 0\n2\n\nO 2 0 0\nH 3 0 0\n";
  }
  for (const int type : {-1, 8}) {
    std::vector<int> seen;
    sinp::forEachChemfilesStep(path.string(), 2, 3, type, [&](int frame, Cloud &cloud) {
      seen.push_back(frame);
      Cloud one;
      one = sinp::readChemfiles(path.string(), frame, one, type);
      REQUIRE(cloud.nop == one.nop);
      REQUIRE(cloud.currentFrame == frame);
      for (int i = 0; i < cloud.nop; ++i) {
        REQUIRE(cloud.pts[static_cast<std::size_t>(i)].type ==
                one.pts[static_cast<std::size_t>(i)].type);
        REQUIRE(cloud.pts[static_cast<std::size_t>(i)].x ==
                one.pts[static_cast<std::size_t>(i)].x);
      }
    });
    REQUIRE(seen == std::vector<int>{2, 3});
  }
  std::vector<int> toEnd;
  sinp::forEachChemfilesStep(path.string(), 1, 0, -1,
                             [&](int frame, Cloud &) { toEnd.push_back(frame); });
  REQUIRE(toEnd == std::vector<int>{1, 2, 3});
  std::vector<int> missing;
  sinp::forEachChemfilesStep((path.string() + ".absent.xyz"), 1, 2, -1,
                             [&](int frame, Cloud &cloud) {
                               missing.push_back(frame);
                               REQUIRE(cloud.nop == 0);
                             });
  REQUIRE(missing == std::vector<int>{1});
}

TEST_CASE("an exception of the caller ends a chemfiles range", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_stop.xyz").string();
  {
    std::ofstream out(path);
    out << "1\n\nO 0 0 0\n1\n\nO 1 0 0\n1\n\nO 2 0 0\n";
  }
  dseams_test::settledFiles({path});
  std::vector<int> seen;
  const auto full = [&](int frame, Cloud &) {
    seen.push_back(frame);
    throw std::runtime_error("no space is left");
  };
  REQUIRE_THROWS_WITH(sinp::forEachChemfilesStep(path, 1, 0, -1, full), "no space is left");
  REQUIRE(seen == std::vector<int>{1});
  // The trajectory is in order and serves the next read.
  REQUIRE(sinp::openFrame(path, 3, -1).pts.at(0).x == 2.0);
  REQUIRE(dseams_test::fdsForPath(path).size() == 1);

  // One that is no std::exception goes the same way.
  struct Stop {
    int frame;
  };
  seen.clear();
  int stopped = 0;
  try {
    sinp::forEachChemfilesStep(path, 1, 0, -1, [&](int frame, Cloud &) {
      seen.push_back(frame);
      if (frame == 2) {
        throw Stop{frame};
      }
    });
  } catch (const Stop &stop) {
    stopped = stop.frame;
  }
  REQUIRE(stopped == 2);
  REQUIRE(seen == std::vector<int>{1, 2});
}

TEST_CASE("a chemfiles range names the step it cannot read", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_torn.xyz").string();
  {
    std::ofstream out(path);
    out << "1\n\nO 0 0 0\n1\n\nO one 0 0\n1\n\nO 2 0 0\n";
  }
  // A frame and the number of its atoms
  using Seen = std::vector<std::pair<int, int>>;
  Seen seen;
  const auto walk = [&](int first, int last) {
    seen.clear();
    sinp::forEachChemfilesStep(path, first, last, -1, [&](int frame, Cloud &cloud) {
      seen.emplace_back(frame, cloud.nop);
    });
  };
  REQUIRE_THROWS_WITH(walk(1, 0), Catch::Matchers::StartsWith("cannot read frame 2 of " + path +
                                                              ": "));
  REQUIRE(seen == Seen{{1, 1}});
  walk(1, 1);
  REQUIRE(seen == Seen{{1, 1}});
  walk(3, 3);
  REQUIRE(seen == Seen{{3, 1}});
  // The first step of a range that does not parse is one empty cloud.
  walk(2, 3);
  REQUIRE(seen == Seen{{2, 0}});
}

TEST_CASE("a chemfiles frame opens or the reason goes to the caller", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_broken.xyz").string();
  {
    std::ofstream out(path);
    out << "1\n\nO 0 0 0\n1\n\nO one 0 0\n1\n\nO 2 0 0\n";
  }
  REQUIRE(sinp::openFrame(path, 1, -1).nop == 1);
  REQUIRE_THROWS_WITH(sinp::openFrame(path, 2, -1),
                      Catch::Matchers::StartsWith("cannot read frame 2 of " + path + ": "));
  REQUIRE(sinp::openFrame(path, 3, -1).nop == 1);
  REQUIRE_THROWS_WITH(sinp::openFrame(path, 4, -1), "frame 4 is past the last frame in this file");
  const auto absent = dseams_test::freshFile("dseams_chem_absent.gro").string();
  REQUIRE_THROWS_WITH(sinp::openFrame(absent, 1, -1),
                      Catch::Matchers::StartsWith("cannot read frame 1 of " + absent + ": "));
}

TEST_CASE("a range walks every chemfiles step and skips CON", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_range.xyz");
  {
    std::ofstream out(path);
    out << "1\n\nO 0 0 0\n1\n\nO 1 0 0\n1\n\nO 2 0 0\n";
  }
  std::vector<int> seen;
  const bool walked = sinp::forEachChemfilesFrame(
      path.string(), 1, 3, -1, "", 0, 1,
      [&](int frame, Cloud &cloud) {
        seen.push_back(frame);
        REQUIRE(cloud.nop == 1);
      });
  REQUIRE(walked);
  REQUIRE(seen.size() == 3);
  seen.clear();
  REQUIRE(sinp::forEachChemfilesFrame(
      path.string(), 1, 0, -1, "", 0, 1,
      [&](int frame, Cloud &) { seen.push_back(frame); }));
  REQUIRE(seen.size() == 3);

  seen.clear();
  REQUIRE(sinp::forEachChemfilesFrame(
      path.string(), 1, 3, -1, "", 1, 2,
      [&](int frame, Cloud &) { seen.push_back(frame); }));
  REQUIRE(seen.size() == 1);
  REQUIRE(seen[0] == 2);

  int calls = 0;
  REQUIRE(sinp::forEachChemfilesFrame(
      path.string(), 1, 1, -1, "", 3, 2,
      [&](int, Cloud &) { calls += 1; }));
  REQUIRE(calls == 0);
  calls = 0;
  REQUIRE(sinp::forEachChemfilesFrame(
      path.string(), 1, 1, -1, "", 0, 0,
      [&](int, Cloud &) { calls += 1; }));
  REQUIRE(calls == 1);

  REQUIRE_FALSE(sinp::forEachChemfilesFrame(
      "eon/tiny_multi_cuh2.con", 1, 1, -1, "", 0, 1,
      [&](int, Cloud &) {}));
#ifdef SEAMS_HAS_READCON
  Cloud via = sinp::openFrame("eon/tiny_multi_cuh2.con", 1, -1);
  Cloud direct;
  direct = sinp::readCon("eon/tiny_multi_cuh2.con", 1, direct);
  REQUIRE(via.nop == direct.nop);
  REQUIRE(via.nop > 0);
#endif
  fs::remove(path);
}

TEST_CASE("a triclinic cell is stored with three tilt factors", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_tilt.pdb");
  chemfiles::Frame frame;
  frame.set_cell(chemfiles::UnitCell(chemfiles::Vector3D(10, 10, 10),
                                     chemfiles::Vector3D(90, 90, 60)));
  frame.add_atom(chemfiles::Atom("O"), chemfiles::Vector3D(1, 1, 1));
  chemfiles::Trajectory out(path.string(), 'w', "PDB");
  out.write(frame);
  out.close();
  Cloud cloud = sinp::openFrame(path.string(), 1, -1);
  REQUIRE(cloud.nop == 1);
  REQUIRE(cloud.box.size() == 6);
  REQUIRE(gen::makeFracBox(cloud).lx == 10.0);
  fs::remove(path);

  // The bounds of some of these cells round the edge along x.
  int rounded = 0;
  for (int gamma = 40; gamma <= 140; gamma += 5) {
    INFO("gamma " << gamma);
    chemfiles::Frame sheared;
    sheared.set_cell(chemfiles::UnitCell(chemfiles::Vector3D(12, 12, 12),
                                         chemfiles::Vector3D(90, 90, gamma)));
    sheared.add_atom(chemfiles::Atom("O"), chemfiles::Vector3D(1, 1, 1));
    const auto one = dseams_test::freshFile("dseams_chem_gamma.pdb");
    chemfiles::Trajectory writer(one.string(), 'w', "PDB");
    writer.write(sheared);
    writer.close();
    const Cloud back = sinp::openFrame(one.string(), 1, -1);
    fs::remove(one);
    REQUIRE(back.box.size() == (gamma == 90 ? 3 : 6));
    REQUIRE(gen::makeFracBox(back).lx == 12.0);
    rounded += gen::makeFracBox(back.box, back.boxLow).lx != 12.0 ? 1 : 0;
  }
  REQUIRE(rounded > 0);

  const auto pdb = dseams_test::freshFile("dseams_chem_res.pdb");
  {
    std::ofstream pdbOut(pdb);
    pdbOut << "ATOM      1  OW  SOL     7       1.000   2.000   3.000  1.00  0.00\n"
           << "END\n";
  }
  Cloud residue;
  residue = sinp::openFrame(pdb.string(), 1, -1);
  REQUIRE(residue.nop == 1);
  REQUIRE(residue.pts[0].molID == 7);
  fs::remove(pdb);
}

namespace {

// Twelve atoms in a cell with three tilts, a along x and b in the xy plane. A
// matrix of edges has them as its columns.
struct Leaning {
  Eigen::Matrix3d edges;
  Eigen::Matrix3Xd atoms;

  Leaning() : atoms(3, 12) {
    edges << 20, 4, -3, 0, 18, 2, 0, 0, 16;
    for (Eigen::Index i = 0; i < atoms.cols(); ++i) {
      const double k = static_cast<double>(i + 1);
      atoms.col(i) = edges * Eigen::Vector3d(std::fmod(0.37 * k, 1.0), std::fmod(0.61 * k, 1.0),
                                             std::fmod(0.83 * k, 1.0));
    }
  }

  // The rotation that makes the matrix of edges a symmetric one, as CHARMM does.
  Eigen::Matrix3d symmetric() const {
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> metric(edges.transpose() * edges);
    return metric.operatorSqrt() * edges.inverse();
  }
};

Eigen::Matrix3d diagonal(double x, double y, double z) {
  return Eigen::Vector3d(x, y, z).asDiagonal();
}

// One step for each rotation of the cell and its atoms, in the format that the
// name of the file tells.
void writeTurned(const fs::path &path, const Eigen::Matrix3d &edges,
                 const Eigen::Matrix3Xd &atoms, const std::vector<Eigen::Matrix3d> &turns) {
  chemfiles::Trajectory out(path.string(), 'w');
  for (const Eigen::Matrix3d &turn : turns) {
    const Eigen::Matrix3d e = turn * edges;
    const Eigen::Matrix3Xd places = turn * atoms;
    chemfiles::Frame frame;
    frame.set("xtc_precision", 1000000.0);
    frame.set_cell(chemfiles::UnitCell(chemfiles::Matrix3D(
        e(0, 0), e(0, 1), e(0, 2), e(1, 0), e(1, 1), e(1, 2), e(2, 0), e(2, 1), e(2, 2))));
    for (Eigen::Index i = 0; i < places.cols(); ++i) {
      frame.add_atom(chemfiles::Atom("O"),
                     chemfiles::Vector3D(places(0, i), places(1, i), places(2, i)));
    }
    out.write(frame);
  }
}

// A DCD file as CHARMM writes it since version 26, one step for each matrix of
// edges, which is a symmetric one there. No writer of chemfiles gives this cell.
void writeCharmm(const fs::path &path, const std::vector<Eigen::Matrix3d> &cells,
                 const std::vector<Eigen::Matrix3Xd> &steps) {
  std::ofstream out(path, std::ios::binary);
  const auto raw = [&out](const auto &value) {
    out.write(reinterpret_cast<const char *>(&value), sizeof value);
  };
  // The length of a record stands in front of it and behind it.
  const auto record = [&](const auto &values) {
    const auto bytes = static_cast<std::int32_t>(values.size() * sizeof values[0]);
    raw(bytes);
    for (const auto &value : values) {
      raw(value);
    }
    raw(bytes);
  };
  std::array<std::int32_t, 21> control{};
  std::memcpy(control.data(), "CORD", 4);
  control[1] = static_cast<std::int32_t>(steps.size());
  control[2] = control[3] = 1;
  control[4] = static_cast<std::int32_t>(steps.size());
  control[11] = 1;  // every step has a cell
  control[20] = 40; // the version of CHARMM
  record(control);
  std::vector<char> title(84, ' ');
  title[0] = 1; // one line of 80 characters behind a count of four bytes
  title[1] = title[2] = title[3] = 0;
  record(title);
  record(std::array<std::int32_t, 1>{static_cast<std::int32_t>(steps.front().cols())});
  for (std::size_t step = 0; step < steps.size(); ++step) {
    const Eigen::Matrix3d &s = cells[step];
    record(std::array<double, 6>{s(0, 0), s(0, 1), s(1, 1), s(0, 2), s(1, 2), s(2, 2)});
    for (Eigen::Index axis = 0; axis < 3; ++axis) {
      std::vector<float> places;
      for (Eigen::Index i = 0; i < steps[step].cols(); ++i) {
        places.push_back(static_cast<float>(steps[step](axis, i)));
      }
      record(places);
    }
  }
}

// The largest difference of an edge, a tilt or a place from the given ones.
double farthest(const Cloud &cloud, const Eigen::Matrix3d &edges,
                const Eigen::Matrix3Xd &atoms) {
  const gen::FracBox cell = gen::makeFracBox(cloud);
  REQUIRE(cell.ok);
  REQUIRE(cloud.nop == static_cast<int>(atoms.cols()));
  Eigen::Matrix3d got;
  got << cell.lx, cell.xy, cell.xz, 0, cell.ly, cell.yz, 0, 0, cell.lz;
  double most = std::max({(got - edges).cwiseAbs().maxCoeff(), std::abs(cell.ox),
                          std::abs(cell.oy), std::abs(cell.oz)});
  for (Eigen::Index i = 0; i < atoms.cols(); ++i) {
    const auto &point = cloud.pts[static_cast<std::size_t>(i)];
    most = std::max(
        most, (Eigen::Vector3d(point.x, point.y, point.z) - atoms.col(i)).cwiseAbs().maxCoeff());
  }
  return most;
}

} // namespace

TEST_CASE("a cell that lies turned in its file is turned with its atoms", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const Leaning crystal;
  const Eigen::Matrix3d any =
      Eigen::AngleAxisd(0.7, Eigen::Vector3d(1, -2, 3).normalized()).toRotationMatrix();
  const std::vector<Eigen::Matrix3d> turns = {crystal.symmetric(), any, diagonal(1, -1, -1),
                                              diagonal(1, 1, 1)};
  // The files hold six digits, or seven as floating-point numbers.
  constexpr double kDigits = 2e-4;

  for (const char *const suffix : {"trr", "xtc", "xyz.gz"}) {
    const fs::path path = dir / (std::string("turned.") + suffix);
    INFO(path.string());
    writeTurned(path, crystal.edges, crystal.atoms, turns);
    REQUIRE(sinp::chemfilesSteps(path.string()) == 4);
    for (int frame = 1; frame <= 4; ++frame) {
      INFO("frame " << frame);
      CHECK(farthest(sinp::openFrame(path.string(), frame, -1), crystal.edges, crystal.atoms) <
            kDigits);
    }
    int walked = 0;
    sinp::forEachChemfilesStep(path.string(), 1, 0, -1, [&](int frame, Cloud &cloud) {
      INFO("step " << frame);
      CHECK(farthest(cloud, crystal.edges, crystal.atoms) < kDigits);
      ++walked;
    });
    CHECK(walked == 4);
    // chemfiles selects in the frame of the file, where every atom of the third
    // step lies below z = 0.
    CHECK(sinp::openFrame(path.string(), 3, -1, "z < 0").nop == 12);
    CHECK(sinp::openFrame(path.string(), 3, -1, "z > 0").nop == 0);
  }

  // The turn of one step does not reach the next one, whose edges lie along the
  // axes.
  const fs::path charmm = dir / "charmm.dcd";
  const Eigen::Matrix3d turn = crystal.symmetric();
  const Eigen::Matrix3d straight = diagonal(20, 18, 16);
  writeCharmm(charmm, {turn * crystal.edges, straight}, {turn * crystal.atoms, crystal.atoms});
  REQUIRE(sinp::chemfilesSteps(charmm.string()) == 2);
  CHECK(farthest(sinp::openFrame(charmm.string(), 1, -1), crystal.edges, crystal.atoms) < kDigits);
  const Cloud second = sinp::openFrame(charmm.string(), 2, -1);
  CHECK(second.box == std::vector<double>{20, 18, 16});
  CHECK(farthest(second, straight, crystal.atoms.cast<float>().cast<double>()) == 0.0);

  // Right angles, with a and b against their axes
  const fs::path against = dir / "against.trr";
  writeTurned(against, straight, crystal.atoms, {diagonal(-1, -1, 1)});
  CHECK(farthest(sinp::openFrame(against.string(), 1, -1), straight, crystal.atoms) < kDigits);
  fs::remove_all(dir);
}

TEST_CASE("a cell with a along x and b in the xy plane is stored as it is", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const Leaning crystal;
  for (const char *const suffix : {"trr", "xtc", "xyz.gz", "pdb"}) {
    const std::string path = (dir / (std::string("upright.") + suffix)).string();
    INFO(path);
    writeTurned(path, crystal.edges, crystal.atoms, {diagonal(1, 1, 1)});
    const chemfiles::Frame frame = chemfiles::Trajectory(path).read();
    const auto lengths = frame.cell().lengths();
    const auto angles = frame.cell().angles();
    Cloud want;
    REQUIRE(nneigh::setBoxFromLengthsAngles(want, lengths[0], lengths[1], lengths[2], angles[0],
                                            angles[1], angles[2]));
    const Cloud got = sinp::openFrame(path, 1, -1);
    CHECK(got.box == want.box);
    CHECK(got.boxLow == want.boxLow);
    CHECK(got.boxEdges == want.boxEdges);
    const auto places = frame.positions();
    REQUIRE(got.pts.size() == places.size());
    for (std::size_t i = 0; i < places.size(); ++i) {
      INFO("atom " << i);
      CHECK(std::array<double, 3>{got.pts[i].x, got.pts[i].y, got.pts[i].z} ==
            std::array<double, 3>{places[i][0], places[i][1], places[i][2]});
    }
  }
  fs::remove_all(dir);
}

TEST_CASE("a tilted dump keeps the LAMMPS cell edge", "[chemfiles]") {
  // BOX BOUNDS on genice_sH is the bounding box padded by xy = -6.2106057.
  // The edge is 24.8424228; the 31.053 bound span is not a cell length.
  Cloud cloud = sinp::openFrame("traj/genice_sH.lammpstrj", 1, 1);
  REQUIRE(cloud.nop == 136);
  REQUIRE(cloud.box.size() >= 6);
  double cell[3][3];
  double origin[3];
  nneigh::dumpBoundsToH(cloud.box, cloud.boxLow, cell, origin);
  REQUIRE_THAT(cell[0][0], Catch::Matchers::WithinAbs(24.8424228, 1e-6));
  REQUIRE_THAT(cell[1][1], Catch::Matchers::WithinAbs(10.7570846, 1e-6));
  REQUIRE_THAT(cell[2][2], Catch::Matchers::WithinAbs(20.1312910, 1e-6));
  REQUIRE_THAT(cell[1][0], Catch::Matchers::WithinAbs(-6.2106057, 1e-6));
  REQUIRE_THAT(origin[0], Catch::Matchers::WithinAbs(0.0, 1e-6));
}

TEST_CASE("a compressed dump with a tilted cell is refused", "[chemfiles]") {
  // The compressed file holds this text. The cells have the edges 20, 22 and 24:
  // with right angles, with three tilts of zero, and with the tilts 6, -4 and 5
  // inside the bounds that LAMMPS gives such a cell.
  const std::string packed = "../tests/fixtures/packed_cells.lammpstrj.gz";
  const auto dir = dseams_test::freshDir();
  const std::string plain = (dir / "cells.lammpstrj").string();
  {
    std::ofstream out(plain);
    int step = 0;
    for (const char *const bounds :
         {"pp pp pp\n0 20\n0 22\n0 24\n", "xy xz yz pp pp pp\n0 20 0\n0 22 0\n0 24 0\n",
          "xy xz yz pp pp pp\n-4 26 6\n0 27 -4\n0 24 5\n"}) {
      out << "ITEM: TIMESTEP\n" << step++ << "\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS "
          << bounds << "ITEM: ATOMS id type x y z\n1 1 1 2 3\n2 2 4 5 6\n";
    }
  }
  REQUIRE(sinp::chemfilesSteps(packed) == 3);
  const auto edgesOf = [](const Cloud &cloud) {
    const gen::FracBox cell = gen::makeFracBox(cloud);
    return std::array<double, 6>{cell.lx, cell.ly, cell.lz, cell.xy, cell.xz, cell.yz};
  };
  const std::array<double, 6> straight = {20, 22, 24, 0, 0, 0};
  for (const int frame : {1, 2}) {
    INFO("frame " << frame);
    for (const std::string &path : {plain, packed}) {
      INFO(path);
      const Cloud cloud = sinp::openFrame(path, frame, -1);
      REQUIRE(cloud.nop == 2);
      CHECK(edgesOf(cloud) == straight);
      CHECK(cloud.pts[1].x == 4.0);
      CHECK(cloud.pts[1].y == 5.0);
      CHECK(cloud.pts[1].z == 6.0);
    }
  }
  CHECK(edgesOf(sinp::openFrame(plain, 3, -1)) == std::array<double, 6>{20, 22, 24, 6, -4, 5});

  const auto refusal = [](const std::string &path, int frame) {
    return "cannot read frame " + std::to_string(frame) + " of " + path +
           ": its cell is tilted; decompress the file";
  };
  for (const int type : {-1, 0, 1}) {
    INFO("type " << type);
    REQUIRE_THROWS_WITH(sinp::openFrame(packed, 3, type), refusal(packed, 3));
    CHECK(sinp::openFrame(packed, 1, type).nop == (type < 0 ? 2 : 1));
  }

  // A frame and the number of its atoms
  std::vector<std::pair<int, int>> seen;
  const auto walk = [&](int first, int last) {
    seen.clear();
    sinp::forEachChemfilesStep(packed, first, last, -1, [&](int frame, Cloud &cloud) {
      seen.emplace_back(frame, cloud.nop);
    });
  };
  REQUIRE_THROWS_WITH(walk(1, 0), refusal(packed, 3));
  CHECK(seen == std::vector<std::pair<int, int>>{{1, 2}, {2, 2}});
  REQUIRE_THROWS_WITH(walk(3, 3), refusal(packed, 3));
  CHECK(seen.empty());

  for (const char *const suffix : {"gz", "bz2", "xz"}) {
    const std::string path = (dir / "run.lammpstrj.").string() + suffix;
    INFO(path);
    chemfiles::Frame frame;
    frame.set_cell(
        chemfiles::UnitCell(chemfiles::Vector3D(20, 22, 24), chemfiles::Vector3D(90, 90, 70)));
    frame.add_atom(chemfiles::Atom("O", "1"), chemfiles::Vector3D(1, 2, 3));
    chemfiles::Trajectory(path, 'w').write(frame);
    REQUIRE_THROWS_WITH(sinp::openFrame(path, 1, -1), refusal(path, 1));
  }
  sinp::dropLammpsDumpIndex(plain);
  fs::remove_all(dir);
}

TEST_CASE("a dcd uses the sibling pdb names", "[chemfiles]") {
  const auto root = dseams_test::freshDir();
  const auto dcd = root / "dseams_chem_names.dcd";
  const auto pdb = root / "dseams_chem_names.pdb";
  {
    chemfiles::Frame frame;
    frame.set_cell(chemfiles::UnitCell(chemfiles::Vector3D(20, 20, 20)));
    frame.add_atom(chemfiles::Atom("X"), chemfiles::Vector3D(1, 1, 1));
    frame.add_atom(chemfiles::Atom("X"), chemfiles::Vector3D(2, 1, 1));
    chemfiles::Trajectory out(dcd.string(), 'w', "DCD");
    out.write(frame);
  }
  {
    std::ofstream out(pdb);
    out << "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1           1\n"
        << "ATOM      1  O   HOH A   1       1.000   1.000   1.000  1.00  0.00           O\n"
        << "ATOM      2  H1  HOH A   1       2.000   1.000   1.000  1.00  0.00           H\n"
        << "END\n";
  }
  Cloud oxygen = sinp::openFrame(dcd.string(), 1, 8);
  REQUIRE(oxygen.nop == 1);
  REQUIRE(oxygen.pts[0].type == 8);
  fs::remove(dcd);
  fs::remove(pdb);
}

TEST_CASE("an extended xyz lattice is the cell", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_lattice.xyz");
  {
    std::ofstream out(path);
    out << "2\n"
        << "Properties=species:S:1:pos:R:3 Lattice=\"20 0 0 0 18 0 0 0 16\"\n"
        << "O 1 1 1\n"
        << "O 6 4 3\n";
  }
  Cloud via = sinp::openFrame(path.string(), 1, -1);
  REQUIRE(via.nop == 2);
  REQUIRE(via.box.size() >= 3);
  REQUIRE_THAT(via.box[0], Catch::Matchers::WithinAbs(20.0, 1e-6));
  REQUIRE_THAT(via.box[1], Catch::Matchers::WithinAbs(18.0, 1e-6));
  REQUIRE_THAT(via.box[2], Catch::Matchers::WithinAbs(16.0, 1e-6));
  REQUIRE_THAT(via.pts[1].x, Catch::Matchers::WithinAbs(6.0, 1e-6));
  fs::remove(path);
}

TEST_CASE("cif and mmcif round trip with an explicit format", "[chemfiles]") {
  const auto root = dseams_test::freshDir();
  const auto cif = root / "dseams_chem_round.cif";
  const auto mmcif = root / "dseams_chem_round.mmcif";
  {
    chemfiles::Frame frame;
    frame.set_cell(chemfiles::UnitCell(chemfiles::Vector3D(10, 11, 12)));
    frame.add_atom(chemfiles::Atom("O"), chemfiles::Vector3D(1, 2, 3));
    chemfiles::Trajectory cifOut(cif.string(), 'w', "CIF");
    cifOut.write(frame);
    chemfiles::Trajectory mmOut(mmcif.string(), 'w', "mmCIF");
    mmOut.write(frame);
  }
  for (const auto &path : {cif, mmcif}) {
#ifndef SEAMS_CHEMFILES_PATCHED
    if (path == mmcif) {
      // The stock writer leaves label_seq_id unset and omits
      // label_entity_id, and the stock reader dies on that file. The
      // check in src/chemfiles_io.cpp refuses it, so the read gives an
      // empty cloud and no crash. The vendored copy writes a numeric seq
      // id and reads the file back below.
      REQUIRE(sinp::chemfilesSteps(path.string()) == -1);
      REQUIRE(sinp::openFrame(path.string(), 1, -1).nop == 0);
      fs::remove(path);
      continue;
    }
#endif
    Cloud cloud = sinp::openFrame(path.string(), 1, -1);
    REQUIRE(cloud.nop == 1);
    REQUIRE_THAT(cloud.pts[0].x, Catch::Matchers::WithinAbs(1.0, 1e-4));
    REQUIRE_THAT(cloud.pts[0].y, Catch::Matchers::WithinAbs(2.0, 1e-4));
    REQUIRE_THAT(cloud.pts[0].z, Catch::Matchers::WithinAbs(3.0, 1e-4));
    REQUIRE(cloud.box.size() >= 3);
    REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(10.0, 1e-4));
    REQUIRE_THAT(cloud.box[1], Catch::Matchers::WithinAbs(11.0, 1e-4));
    REQUIRE_THAT(cloud.box[2], Catch::Matchers::WithinAbs(12.0, 1e-4));
    fs::remove(path);
  }
}

TEST_CASE("an empty xyz range and a con path name the failure", "[chemfiles]") {
  const auto empty = dseams_test::freshFile("dseams_empty_range.xyz");
  {
    std::ofstream out(empty);
    out << "";
  }
  int seen = 0;
  try {
    sinp::forEachChemfilesFrame(empty.string(), 1, 3, -1, "", 0, 1,
                                [&](int, molSys::PointCloud<molSys::Point<double>, double> &) {
                                  seen += 1;
                                });
    FAIL("an empty xyz range must fail");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ read failed: the file has no frames");
  }
  REQUIRE(seen == 0);
  fs::remove(empty);
#ifndef SEAMS_HAS_READCON
  try {
    sinp::openFrame((dseams_test::freshFile("missing.con")).string(), 1, -1);
    FAIL("a con path must fail in this build");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()).find("readcon-core") != std::string::npos);
  }
#endif
}

TEST_CASE("the ice XXI cif is one cell of 152 oxygens", "[chemfiles]") {
  std::string path;
  for (const char *candidate :
       {"traj/iceXXI_lee2026.cif", "traj/iceXXI_lee2026.lammpstrj",
        "input/traj/iceXXI_lee2026.cif",
        "input/traj/iceXXI_lee2026.lammpstrj"}) {
    if (fs::exists(candidate)) {
      path = candidate;
      break;
    }
  }
  REQUIRE(!path.empty());
  Cloud cloud = sinp::openFrame(path, 1, -1);
  REQUIRE(cloud.nop == 152);
  REQUIRE(cloud.box.size() >= 3);
  REQUIRE_THAT(cloud.box[0], Catch::Matchers::WithinAbs(20.1966, 1e-3));
  REQUIRE_THAT(cloud.box[1], Catch::Matchers::WithinAbs(20.1966, 1e-3));
  REQUIRE_THAT(cloud.box[2], Catch::Matchers::WithinAbs(7.8912, 1e-3));
}

TEST_CASE("water names and a rejected dump use the matching reader", "[chemfiles]") {
  const auto pdb = dseams_test::freshFile("dseams_names.pdb");
  {
    std::ofstream out(pdb);
    out << "ATOM      1  OW  SOL A   1       1.000   2.000   3.000  1.00  0.00           O\n"
        << "ATOM      2  HW  SOL A   1       1.100   2.000   3.000  1.00  0.00           H\n"
        << "ATOM      3  OH  MOL A   2       4.000   5.000   6.000  1.00  0.00           O\n"
        << "ATOM      4  HO  MOL A   2       4.100   5.000   6.000  1.00  0.00           H\n"
        << "END\n";
  }
  Cloud named = sinp::openFrame(pdb.string(), 1, -1);
  REQUIRE(named.nop == 4);
  REQUIRE(named.pts[0].type == 8);
  REQUIRE(named.pts[1].type == 1);
  fs::remove(pdb);

  const auto junk = dseams_test::freshFile("dseams_not_a_dump.lammpstrj");
  {
    std::ofstream out(junk);
    out << "this is not a dump\n";
  }
  Cloud recovered = sinp::openFrame(junk.string(), 1, -1);
  REQUIRE(recovered.nop == 0);
  fs::remove(junk);

  const auto xyz = dseams_test::freshFile("dseams_one.xyz");
  {
    std::ofstream out(xyz);
    out << "1\ncomment\nO 1 1 1\n";
  }
  int seen = 0;
  sinp::forEachChemfilesFrame(xyz.string(), 1, 0, -1, "", -1, 1,
                              [&](int, molSys::PointCloud<molSys::Point<double>, double> &) {
                                seen += 1;
                              });
  REQUIRE(seen == 0);
  fs::remove(xyz);

  const auto gro = dseams_test::freshFile("dseams_empty.gro");
  {
    std::ofstream out(gro);
    out << "";
  }
  int groFrames = 0;
  const bool walked = sinp::forEachChemfilesFrame(
      gro.string(), 1, 2, -1, "", 0, 1,
      [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { groFrames += 1; });
  REQUIRE((walked == false || groFrames == 0));
  fs::remove(gro);
}

TEST_CASE("name checks and the dump fallback take both sides", "[chemfiles]") {
  const auto pdb = dseams_test::freshFile("dseams_oh_ho.pdb");
  {
    std::ofstream out(pdb);
    out << "ATOM      1  OH  MOL A   1       1.000   1.000   1.000  1.00  0.00\n"
        << "ATOM      2  HO  MOL A   1       1.200   1.000   1.000  1.00  0.00\n"
        << "ATOM      3  XX  MOL A   2       3.000   1.000   1.000  1.00  0.00\n"
        << "END\n";
  }
  Cloud named = sinp::openFrame(pdb.string(), 1, -1);
  REQUIRE(named.nop >= 1);
  REQUIRE(named.pts[0].type == 8);
  fs::remove(pdb);

  const auto junk = dseams_test::freshFile("dseams_bad_steps_dir.pdb");
  fs::remove_all(junk);
  fs::create_directories(junk);
  REQUIRE(sinp::chemfilesSteps(junk.string()) < 0);
  fs::remove_all(junk);

  const auto emptyGro = dseams_test::freshFile("dseams_zero.gro");
  {
    std::ofstream out(emptyGro);
    out << "";
  }
  REQUIRE_THROWS_AS(sinp::openFrame(emptyGro.string(), 1, -1),
                    std::runtime_error);
  int walked = 0;
  sinp::forEachChemfilesFrame(
      emptyGro.string(), 1, 1, -1, "", 0, 1,
      [&](int, molSys::PointCloud<molSys::Point<double>, double> &) { walked += 1; });
  REQUIRE(walked == 0);
  fs::remove(emptyGro);

  const auto dump = dseams_test::freshFile("dseams_only_type1.dump");
  {
    std::ofstream out(dump);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 1 0 0 0\n";
  }
  // Type 0 asks for a guess. No atom has a name of oxygen or the type 2, so the
  // one of type 1 stays.
  Cloud guessed = sinp::openFrame(dump.string(), 1, 0);
  REQUIRE(guessed.nop == 1);
  fs::remove(dump);
  sinp::dropLammpsDumpIndex(dump.string());

  const auto names = dseams_test::freshFile("dseams_oh_ho.xyz");
  {
    std::ofstream out(names);
    out << "3\ncomment\nOH 0 0 0\nHO 1 0 0\nAr 2 0 0\n";
  }
  Cloud tokens = sinp::openFrame(names.string(), 1, 0);
  REQUIRE(tokens.nop >= 1);
  fs::remove(names);

  const auto emptyXyz = dseams_test::freshFile("dseams_empty_walk.xyz");
  {
    std::ofstream out(emptyXyz);
    out << "";
  }
  auto expectEmpty = [&](const std::function<void()> &fn) {
    try {
      fn();
      FAIL("expected an empty xyz failure");
    } catch (const std::runtime_error &err) {
      REQUIRE(std::string(err.what()) == "XYZ read failed: the file has no frames");
    }
  };
  expectEmpty([&] {
    sinp::forEachChemfilesFrame(
        emptyXyz.string(), 1, 1, -1, "", 0, 1,
        [&](int, molSys::PointCloud<molSys::Point<double>, double> &) {});
  });
  expectEmpty([&] { sinp::readChemfiles(emptyXyz.string(), 1, guessed, -1); });
  fs::remove(emptyXyz);

  const auto badDump = dseams_test::freshFile("dseams_not_a_dump.dump");
  fs::remove_all(badDump);
  fs::create_directories(badDump);
  Cloud fallback = sinp::openFrame(badDump.string(), 1, 0);
  REQUIRE(fallback.nop == 0);
  fs::remove_all(badDump);

  const auto typed = dseams_test::freshFile("dseams_type2.dump");
  {
    std::ofstream out(typed);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
        << "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
        << "ITEM: ATOMS id type x y z\n1 2 4 5 6\n";
  }
  Cloud typeTwo = sinp::openFrame(typed.string(), 1, 0);
  REQUIRE(typeTwo.nop == 1);
  REQUIRE(typeTwo.pts[0].type == 2);
  fs::remove(typed);
  sinp::dropLammpsDumpIndex(typed.string());

  const auto words = dseams_test::freshFile("dseams_tokens.xyz");
  {
    std::ofstream out(words);
    out << "6\ncomment\nO 0 0 0\nOW 1 0 0\nOH 2 0 0\n"
        << "H 3 0 0\nHW 4 0 0\nHO 5 0 0\n";
  }
  const auto mixed = dseams_test::freshFile("dseams_mixed.pdb");
  {
    std::ofstream out(mixed);
    out << "ATOM      1   OH MOL A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        << "ATOM      2   HO MOL A   1       1.000   0.000   0.000  1.00  0.00           C\n"
        << "END\n";
  }
  Cloud mixedCloud = sinp::openFrame(mixed.string(), 1, -1);
  REQUIRE(mixedCloud.nop == 2);
  REQUIRE(mixedCloud.pts[0].type == 6);
  fs::remove(mixed);

  const auto smiles = dseams_test::freshFile("dseams_group.smi");
  {
    std::ofstream out(smiles);
    out << "O\n";
  }
  Cloud grouped = sinp::openFrame(smiles.string(), 1, -1);
  REQUIRE(grouped.nop == 1);
  REQUIRE(grouped.pts[0].molID == grouped.pts[0].atomID);
  fs::remove(smiles);

  Cloud spelled = sinp::openFrame(words.string(), 1, -1);
  REQUIRE(spelled.nop == 6);
  REQUIRE(spelled.pts[2].type == 8);
  REQUIRE(spelled.pts[3].type == 1);
  fs::remove(words);

  const auto picked = dseams_test::freshFile("dseams_select.xyz");
  {
    std::ofstream out(picked);
    out << "2\ncomment\nO 0 0 0\nH 1 0 0\n";
  }
  Cloud selected = sinp::openFrame(picked.string(), 1, 8, "name O");
  REQUIRE(selected.nop == 1);
  Cloud allNamed = sinp::openFrame(picked.string(), 1, -1, "name O");
  REQUIRE(allNamed.nop == 1);
  fs::remove(picked);

  const auto locked = dseams_test::freshFile("dseams_locked_fallback.xyz");
  {
    std::ofstream out(locked);
    out << "1\ncomment\nO 0 0 0\n";
  }
  fs::permissions(locked, fs::perms::none);
  Cloud hidden = sinp::openFrame(locked.string(), 1, -1);
  REQUIRE(hidden.nop == 0);
  fs::permissions(locked, fs::perms::owner_all);
  fs::remove(locked);

  const auto asDir = dseams_test::freshFile("dseams_dir_fallback.xyz");
  fs::remove_all(asDir);
  fs::create_directories(asDir);
  try {
    sinp::openFrame(asDir.string(), 1, -1);
    FAIL("a directory is not an xyz frame");
  } catch (const std::runtime_error &err) {
    REQUIRE(std::string(err.what()) == "XYZ header is not an atom count.");
  }
  fs::remove_all(asDir);
}

TEST_CASE("dump molecule ids follow the LAMMPS atom id", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto shuf = dir / "shuf.lammpstrj";
  {
    std::ofstream out(shuf);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id mol type x y z\n"
           "2 9 1 1 0 0\n"
           "1 4 2 0 0 0\n";
  }
  Cloud via = sinp::openFrame(shuf.string(), 1, -1);
  Cloud again = sinp::openFrame(shuf.string(), 1, -1);
  REQUIRE(again.nop == via.nop);
  REQUIRE(via.nop == 2);
  REQUIRE(via.pts[0].atomID == 1);
  REQUIRE(via.pts[0].molID == 4);
  REQUIRE(via.pts[1].atomID == 2);
  REQUIRE(via.pts[1].molID == 9);

  const auto gap = dir / "gap.dump";
  {
    std::ofstream out(gap);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id mol type x y z\n"
           "4 7 2 1 1 1\n"
           "1 9 1 0 0 0\n";
  }
  Cloud gapped = sinp::openFrame(gap.string(), 1, -1);
  REQUIRE(gapped.nop == 2);
  bool saw4 = false;
  for (const auto &pt : gapped.pts) {
    if (pt.atomID == 4) {
      saw4 = true;
      // mol 7 belongs to atom 4. mol 9 belongs to atom 1.
      // A swap of those mol ids fails this check.
      REQUIRE(pt.molID == 7);
      REQUIRE(pt.molID != 9);
      REQUIRE(pt.type == 2);
    }
    if (pt.atomID == 1) {
      REQUIRE(pt.molID == 9);
      REQUIRE(pt.molID != 7);
    }
  }
  REQUIRE(saw4);

  Cloud missing = sinp::openFrame((dir / "missing.lammpstrj").string(), 1, -1);
  REQUIRE(missing.nop == 0);

  const auto dup = dir / "dup.lammpstrj";
  {
    std::ofstream out(dup);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id mol type x y z\n"
           "1 3 2 0 0 0\n"
           "1 3 1 1 0 0\n";
  }
  setenv("SEAMS_MOL_INDEX_LOG", "1", 1);
  Cloud doubled = sinp::openFrame(dup.string(), 1, -1);
  const auto zero = dir / "zero-log.lammpstrj";
  {
    std::ofstream out(zero);
    out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id type x y z\n0 1 0 0 0\n";
  }
  setenv("SEAMS_MOL_INDEX_LOG", "0", 1);
  Cloud loggedZero = sinp::openFrame(zero.string(), 1, -1);
  const auto emptyLog = dir / "empty-log.lammpstrj";
  fs::copy_file(zero, emptyLog);
  setenv("SEAMS_MOL_INDEX_LOG", "", 1);
  Cloud loggedEmpty = sinp::openFrame(emptyLog.string(), 1, -1);
  Cloud frameZero = sinp::openFrame(shuf.string(), 0, -1);
  unsetenv("SEAMS_MOL_INDEX_LOG");
  REQUIRE(frameZero.nop == 0);
  {
    std::ofstream out(shuf, std::ios::app);
    out << "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n1\n"
           "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
           "ITEM: ATOMS id mol type x y z\n1 4 2 0 0 0\n";
  }
  Cloud grown = sinp::openFrame(shuf.string(), 1, -1);
  REQUIRE(grown.pts[0].molID == 4);
  const auto stamped = fs::last_write_time(shuf);
  fs::last_write_time(shuf, stamped + std::chrono::seconds(5));
  Cloud later = sinp::openFrame(shuf.string(), 1, -1);
  REQUIRE(later.pts[0].atomID == 1);
  fs::last_write_time(shuf, stamped + std::chrono::seconds(5) + std::chrono::nanoseconds(2000));
  Cloud laterNs = sinp::openFrame(shuf.string(), 1, -1);
  REQUIRE(laterNs.pts[0].molID == 4);
  fs::remove_all(dir);
}

TEST_CASE("openFrame keeps the reduced sH edge, not the dump span", "[chemfiles]") {
  // BOX BOUNDS is the bounding box. xy = -6.2106057 pads x, so the
  // edge is 24.8424228 rather than the 31.053 span of the bounds.
  Cloud cloud = sinp::openFrame("traj/genice_sH.lammpstrj", 1, 1);
  REQUIRE(cloud.nop == 136);
  double cell[3][3];
  double origin[3];
  nneigh::dumpBoundsToH(cloud.box, cloud.boxLow, cell, origin);
  REQUIRE_THAT(cell[0][0], Catch::Matchers::WithinAbs(24.8424228, 1e-6));
  REQUIRE_THAT(cell[1][1], Catch::Matchers::WithinAbs(10.7570846, 1e-6));
  REQUIRE_THAT(cell[2][2], Catch::Matchers::WithinAbs(20.1312910, 1e-6));
  REQUIRE_THAT(cell[1][0], Catch::Matchers::WithinAbs(-6.2106057, 1e-6));
  REQUIRE_THAT(origin[0], Catch::Matchers::WithinAbs(0.0, 1e-6));
}

namespace {

using dseams_test::bytesRead;
using dseams_test::fdsForPath;
using dseams_test::sameCloud;
using dseams_test::settledFiles;

const std::array<std::string, 3> kTextFormats = {"xyz", "gro", "lammpstrj"};

// One step of a file whose steps tell themselves apart: atom i lies at
// (step, i, step / 2) in a cube with edges of 1000 + step.
std::string stepText(const std::string &format, int step, int atoms) {
  char line[240];
  const double edge = 1000.0 + step;
  if (format == "xyz") {
    std::snprintf(line, sizeof line,
                  "%d\nProperties=species:S:1:pos:R:3 Lattice=\"%.1f 0 0 0 %.1f 0 0 0 %.1f\"\n",
                  atoms, edge, edge, edge);
  } else if (format == "gro") {
    std::snprintf(line, sizeof line, "step\n%5d\n", atoms);
  } else {
    std::snprintf(line, sizeof line,
                  "ITEM: TIMESTEP\n%d\nITEM: NUMBER OF ATOMS\n%d\nITEM: BOX BOUNDS pp pp pp\n"
                  "0 %.1f\n0 %.1f\n0 %.1f\nITEM: ATOMS id type x y z\n",
                  step, atoms, edge, edge, edge);
  }
  std::string text = line;
  for (int i = 0; i < atoms; ++i) {
    if (format == "xyz") {
      std::snprintf(line, sizeof line, "O %.6f %.6f %.6f\n", 1.0 * step, 1.0 * i, 0.5 * step);
    } else if (format == "gro") {
      // GRO lengths are in nanometres.
      std::snprintf(line, sizeof line, "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", i + 1, "SOL", "OW", i + 1,
                    0.1 * step, 0.1 * i, 0.05 * step);
    } else {
      std::snprintf(line, sizeof line, "%d 1 %.6f %.6f %.6f\n", i + 1, 1.0 * step, 1.0 * i,
                    0.5 * step);
    }
    text += line;
  }
  if (format == "gro") {
    std::snprintf(line, sizeof line, "%10.5f%10.5f%10.5f\n", 0.1 * edge, 0.1 * edge, 0.1 * edge);
    text += line;
  }
  return text;
}

// The steps from the first one on. The answer is the path as the readers take it.
std::string writeSteps(const fs::path &path, const std::string &format, int first, int steps,
                       int atoms) {
  std::ofstream out(path, std::ios::binary);
  for (int step = first; step < first + steps; ++step) {
    out << stepText(format, step, atoms);
  }
  return path.string();
}

bool isStep(const Cloud &cloud, int step, int atoms) {
  const auto equal = [](double got, double want) { return std::abs(got - want) < 1e-9; };
  if (cloud.nop != atoms || cloud.box.size() < 3 || !equal(cloud.box[0], 1000.0 + step)) {
    return false;
  }
  for (int i = 0; i < atoms; ++i) {
    const auto &point = cloud.pts[static_cast<std::size_t>(i)];
    if (!equal(point.x, step) || !equal(point.y, i) || !equal(point.z, 0.5 * step)) {
      return false;
    }
  }
  return true;
}

} // namespace

TEST_CASE("a chemfiles frame read by number costs no pass over the file", "[chemfiles]") {
  constexpr int kSteps = 400;
  constexpr int kAtoms = 700;
  for (const std::string &format : kTextFormats) {
    INFO(format);
    const auto path =
        writeSteps(dseams_test::freshFile("dseams_chem_many." + format), format, 1, kSteps, kAtoms);
    const auto whole = static_cast<long long>(fs::file_size(path));
    REQUIRE(whole > 8000000);
    settledFiles({path});
    // The read of the last step finds where every step begins.
    REQUIRE(isStep(sinp::openFrame(path, kSteps, -1), kSteps, kAtoms));
    long long before = bytesRead();
    for (int k = 0; k < 50; ++k) {
      const int frame = 1 + (97 + 173 * k) % kSteps;
      REQUIRE(sinp::chemfilesSteps(path) == kSteps);
      REQUIRE(isStep(sinp::openFrame(path, frame, -1), frame, kAtoms));
    }
    if (before >= 0) {
      CHECK(bytesRead() - before < whole);
    }
    before = bytesRead();
    int walked = 0;
    const bool all =
        sinp::forEachChemfilesFrame(path, 1, 0, -1, "", 0, 1, [&](int frame, Cloud &cloud) {
          ++walked;
          REQUIRE(frame == walked);
          REQUIRE(isStep(cloud, frame, kAtoms));
        });
    REQUIRE(all);
    REQUIRE(walked == kSteps);
    // The cell of a dump comes from its native reader, so its text is read twice.
    if (before >= 0) {
      CHECK(bytesRead() - before < 3 * whole);
    }
  }
}

TEST_CASE("every chemfiles format gives the step that is asked for", "[chemfiles]") {
  constexpr int kSteps = 7;
  std::set<std::string> several;
  for (const auto &entry : chemfiles::formats_list()) {
    const chemfiles::FormatMetadata &format = entry.get();
    if (!format.read || !format.write || !format.positions || !format.extension) {
      continue;
    }
    INFO(format.name);
    const auto dir = dseams_test::freshDir();
    const std::string extension = *format.extension;
    const std::string path = (dir / ("steps" + extension)).string();
    int written = 0;
    {
      chemfiles::Trajectory out(path, 'w', format.name);
      for (int step = 1; step <= kSteps; ++step) {
        chemfiles::Frame frame(chemfiles::UnitCell(chemfiles::Vector3D(20.0 + step, 30.0, 40.0)));
        chemfiles::Residue residue("MOL", 1);
        for (std::size_t i = 0; i < 5; ++i) {
          frame.add_atom(chemfiles::Atom(step % 2 == 0 ? "O" : "N"),
                         chemfiles::Vector3D(step + 0.5, static_cast<double>(i) + 0.25, 1.0));
          residue.add_atom(i);
        }
        frame.add_residue(residue);
        try {
          out.write(frame);
        } catch (const chemfiles::Error &) {
          break;
        }
        ++written;
      }
    }
    if (written == 1) {
      continue; // the format holds one step
    }
    REQUIRE(written == kSteps);
    several.insert(format.name);
    settledFiles({path});
    REQUIRE(sinp::chemfilesSteps(path) == kSteps);
    for (int k = 0; k < 2 * kSteps; ++k) {
      const int frame = 1 + (5 * k + 3) % kSteps;
      INFO("frame " << frame);
      const Cloud got = sinp::openFrame(path, frame, -1);
      // No step of the copy has been read before this one.
      const std::string copy = (dir / ("copy" + std::to_string(k) + extension)).string();
      fs::copy_file(path, copy);
      const Cloud want = sinp::openFrame(copy, frame, -1);
      sinp::dropLammpsDumpIndex(copy);
      fs::remove(copy);
      REQUIRE(want.nop == 5);
      CHECK_THAT(want.pts[0].x, Catch::Matchers::WithinAbs(frame + 0.5, 0.02));
      CHECK(sameCloud(got, want));
      const Cloud two = sinp::openFrame(path, frame, -1, "index < 2");
      REQUIRE(two.nop == 2);
      CHECK(two.pts[0].x == want.pts[0].x);
    }
  }
  const std::set<std::string> known = {"Amber NetCDF", "CIF",  "CML", "DCD", "GRO",
                                       "LAMMPS",       "MMTF", "MOL2", "PDB", "SDF",
                                       "TRR",          "Tinker", "XTC", "XYZ", "mmCIF"};
  CHECK(std::includes(several.begin(), several.end(), known.begin(), known.end()));
}

TEST_CASE("a trajectory that changes on disk is opened anew", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const fs::path file = dir / "steps.xyz";
  const std::string path = file.string();
  const auto holds = [&](int first, int steps) {
    bool right = sinp::chemfilesSteps(path) == steps;
    for (int k = 0; k < steps; ++k) {
      right = isStep(sinp::openFrame(path, k + 1, -1), first + k, 2) && right;
    }
    return right;
  };
  // The file has these two steps, and one reader waits with it.
  const auto waits = [&](int first) {
    settledFiles({path});
    return holds(first, 2) && fdsForPath(path).size() == 1;
  };

  writeSteps(file, "xyz", 20, 2, 2);
  REQUIRE(waits(20));
  const auto size = fs::file_size(file);
  const auto time = fs::last_write_time(file);
  writeSteps(file, "xyz", 30, 2, 2);
  fs::last_write_time(file, time);
  REQUIRE(fs::file_size(file) == size);
  REQUIRE(holds(30, 2));

  REQUIRE(waits(30));
  writeSteps(dir / "next.xyz", "xyz", 40, 2, 2);
  fs::last_write_time(dir / "next.xyz", time);
  fs::rename(dir / "next.xyz", file);
  REQUIRE(holds(40, 2));

  REQUIRE(waits(40));
  {
    std::ofstream more(file, std::ios::binary | std::ios::app);
    more << stepText("xyz", 42, 2);
  }
  REQUIRE(holds(40, 3));

  settledFiles({path});
  REQUIRE(holds(40, 3));
  fs::resize_file(file, stepText("xyz", 40, 2).size());
  REQUIRE(holds(40, 1));

  writeSteps(file, "xyz", 50, 2, 2);
  REQUIRE(waits(50));
  fs::remove(file);
  REQUIRE(sinp::chemfilesSteps(path) == -1);
  REQUIRE(fdsForPath(path).empty());

  // Two versions that follow each other at once can have the same stamp.
  int stale = 0;
  for (int k = 0; k < 200; ++k) {
    const int first = k % 2 == 0 ? 60 : 70;
    writeSteps(file, "xyz", first, 2, 2);
    stale += holds(first, 2) ? 0 : 1;
  }
  REQUIRE(stale == 0);
}

TEST_CASE("the rows of a dump that changes on disk follow its new IDs", "[chemfiles]") {
  const auto file = dseams_test::freshFile("dseams_chem_ids.lammpstrj");
  const std::string path = file.string();
  const auto write = [&](int id) {
    std::ofstream out(file, std::ios::binary);
    for (int step = 1; step <= 2; ++step) {
      out << "ITEM: TIMESTEP\n"
          << step
          << "\nITEM: NUMBER OF ATOMS\n2\n"
             "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS id type x y z\n"
          << id << " 1 5 0 0\n1 1 4 0 0\n";
    }
  };
  // The ID and the place of each atom, in the order of the rows
  using Rows = std::vector<std::pair<int, double>>;
  const auto rows = [&] {
    const Cloud cloud = sinp::openFrame(path, 1, -1);
    Rows out;
    for (const auto &point : cloud.pts) {
      out.emplace_back(point.atomID, point.x);
    }
    return out;
  };
  // IDs with a gap keep the order of the file, IDs from 1 to N are sorted.
  write(3);
  settledFiles({path});
  REQUIRE(rows() == Rows{{3, 5.0}, {1, 4.0}});
  const auto time = fs::last_write_time(file);
  write(2);
  fs::last_write_time(file, time);
  REQUIRE(rows() == Rows{{1, 4.0}, {2, 5.0}});
  sinp::dropLammpsDumpIndex(path);
}

TEST_CASE("a changed topology file reaches the next read", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const std::string path = (dir / "steps.xtc").string();
  const fs::path topology = dir / "steps.gro";
  {
    chemfiles::Trajectory out(path, 'w', "XTC");
    for (int step = 1; step <= 3; ++step) {
      chemfiles::Frame frame(chemfiles::UnitCell(chemfiles::Vector3D(20.0, 20.0, 20.0)));
      frame.add_atom(chemfiles::Atom("X"), chemfiles::Vector3D(step, 1.0, 1.0));
      frame.add_atom(chemfiles::Atom("X"), chemfiles::Vector3D(step, 2.0, 1.0));
      out.write(frame);
    }
  }
  const auto name = [&](const std::string &element) {
    writeAtoms(topology, "GRO", {{1.0, 1.0, 1.0}, {1.0, 2.0, 1.0}}, {20.0, 20.0, 20.0}, element);
  };
  // The species of the two atoms, or -1 when the step is another one
  const auto species = [&](int step) {
    const Cloud cloud = sinp::openFrame(path, step, -1);
    const bool right = cloud.nop == 2 && std::abs(cloud.pts[0].x - step) < 0.02 &&
                       cloud.pts[0].type == cloud.pts[1].type;
    return right ? cloud.pts[0].type : -1;
  };
  settledFiles({path});
  REQUIRE(species(2) == 1);
  name("O");
  REQUIRE(species(3) == 8);
  settledFiles({path, topology.string()});
  REQUIRE(species(1) == 8);
  const auto size = fs::file_size(topology);
  const auto time = fs::last_write_time(topology);
  name("C");
  fs::last_write_time(topology, time);
  REQUIRE(fs::file_size(topology) == size);
  REQUIRE(species(2) == 6);
  settledFiles({path, topology.string()});
  REQUIRE(species(3) == 6);
  fs::remove(topology);
  REQUIRE(species(1) == 1);
}

TEST_CASE("forked readers of a chemfiles trajectory get the steps they ask for", "[chemfiles]") {
  constexpr int kSteps = 60;
  constexpr int kAtoms = 300;
  for (const std::string &format : kTextFormats) {
    INFO(format);
    const auto path =
        writeSteps(dseams_test::freshFile("dseams_chem_fork." + format), format, 1, kSteps, kAtoms);
    settledFiles({path});
    const auto wrongReads = [&](int first) {
      int wrong = 0;
      for (int k = 0; k < 200; ++k) {
        const int frame = 1 + (first + 37 * k) % kSteps;
        wrong += isStep(sinp::openFrame(path, frame, -1), frame, kAtoms) ? 0 : 1;
      }
      return wrong;
    };
    REQUIRE(wrongReads(0) == 0);
    REQUIRE_FALSE(fdsForPath(path).empty());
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
    CHECK(wrongReads(5) == 0);
    for (const pid_t pid : children) {
      int status = 0;
      REQUIRE(::waitpid(pid, &status, 0) == pid);
      REQUIRE(WIFEXITED(status));
      CHECK(WEXITSTATUS(status) == 0);
    }
  }
}

TEST_CASE("threads read steps of one chemfiles trajectory side by side", "[chemfiles]") {
  constexpr int kSteps = 60;
  constexpr int kAtoms = 300;
  constexpr int kThreads = 4;
  for (const std::string &format : kTextFormats) {
    INFO(format);
    const auto path =
        writeSteps(dseams_test::freshFile("dseams_chem_team." + format), format, 1, kSteps, kAtoms);
    settledFiles({path});
    std::atomic<int> wrong{0};
    std::vector<std::thread> team;
    for (int t = 0; t < kThreads; ++t) {
      team.emplace_back([&, t] {
        for (int k = 0; k < kSteps; ++k) {
          const int frame = 1 + (7 * t + 37 * k) % kSteps;
          bool right = false;
          try {
            right = isStep(sinp::openFrame(path, frame, -1), frame, kAtoms);
          } catch (const std::exception &) {
          }
          wrong += right ? 0 : 1;
        }
      });
    }
    for (std::thread &one : team) {
      one.join();
    }
    CHECK(wrong.load() == 0);
    // The native reader of a dump holds one more.
    const std::size_t native = format == "lammpstrj" ? 1 : 0;
    CHECK(fdsForPath(path).size() <= team.size() + native);
  }
}

TEST_CASE("a selection in one PDB step does not depend on the steps read before", "[chemfiles]") {
  const auto path = dseams_test::freshFile("dseams_chem_helix.pdb").string();
  {
    char line[100];
    std::ofstream out(path);
    std::snprintf(line, sizeof line, "HELIX  %3d %3d ALA A %4d  ALA A %4d %2d\n", 1, 1, 1, 2, 1);
    out << line;
    for (int step = 1; step <= 2; ++step) {
      std::snprintf(line, sizeof line, "MODEL     %4d\n", step);
      out << line;
      for (int i = 1; i <= 2; ++i) {
        std::snprintf(line, sizeof line, "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f\n", i, i,
                      1.0 * step, 1.0 * i, 0.0);
        out << line;
      }
      out << "ENDMDL\n";
    }
  }
  settledFiles({path});
  const std::string helix = "[secondary_structure] == \"right-handed alpha helix\"";
  {
    // chemfiles finds the helix of the first step in the second one once both
    // have been read.
    chemfiles::Trajectory pdb(path, 'r');
    const auto found = [&](std::size_t step) {
      return chemfiles::Selection(helix).list(pdb.read_step(step)).size();
    };
    REQUIRE(found(1) == 0);
    REQUIRE(found(0) == 2);
    REQUIRE(found(1) == 2);
  }
  for (const auto &[frame, atoms] : std::vector<std::pair<int, int>>{{2, 0}, {1, 2}, {2, 0}}) {
    CHECK(sinp::openFrame(path, frame, -1, helix).nop == atoms);
    CHECK(sinp::openFrame(path, frame, -1).nop == 2);
  }
}

TEST_CASE("a chemfiles reader waits only when it can serve another read", "[chemfiles]") {
  const auto dir = dseams_test::freshDir();
  const auto write = [&](const std::string &name, const std::string &text) {
    const std::string path = (dir / name).string();
    std::ofstream(path, std::ios::binary) << text;
    settledFiles({path});
    return path;
  };
  const std::string first = stepText("xyz", 1, 2);
  const std::string one = write("one.xyz", first);
  REQUIRE(isStep(sinp::openFrame(one, 1, -1), 1, 2));
  CHECK(fdsForPath(one).empty());

  const std::string two = write("two.xyz", first + stepText("xyz", 2, 2));
  REQUIRE(isStep(sinp::openFrame(two, 1, -1), 1, 2));
  CHECK(fdsForPath(two).size() == 1);
  // A selection that does not parse says nothing about the file.
  REQUIRE(sinp::openFrame(two, 1, -1, "no such selection").nop == 0);
  CHECK(fdsForPath(two).size() == 1);
  REQUIRE(isStep(sinp::openFrame(two, 2, -1), 2, 2));

  const std::string torn =
      write("torn.xyz", first + "2\n\nO one 0 0\nO 1 0 0\n" + stepText("xyz", 3, 2));
  REQUIRE(isStep(sinp::openFrame(torn, 1, -1), 1, 2));
  CHECK(fdsForPath(torn).size() == 1);
  REQUIRE_THROWS_AS(sinp::openFrame(torn, 2, -1), std::runtime_error);
  CHECK(fdsForPath(torn).empty());
  REQUIRE(isStep(sinp::openFrame(torn, 3, -1), 3, 2));
}

TEST_CASE("an XYZ step has the columns and the cell that its comment names", "[chemfiles]") {
  // One water, first in the usual order of columns.
  const std::string cell = " Lattice=\"20 0 0 0.0001 18 0 -3 2 16\" Origin=\"-1 0.5 0\"\n";
  const std::vector<std::string> steps = {
      "3\nProperties=species:S:1:pos:R:3" + cell + "O 1 2 3\nH 1.5 2.5 3\nH 1 2 4\n",
      "3\nProperties=species:S:1:id:I:1:pos:R:3" + cell +
          "O 1 1 2 3\nH 2 1.5 2.5 3\nH 3 1 2 4\n",
      "3\nProperties=species:S:1:forces:R:3:pos:R:3" + cell +
          "O 9 9 9 1 2 3\nH 9 9 9 1.5 2.5 3\nH 9 9 9 1 2 4\n",
      "3\nProperties=id:I:1:species:S:1:pos:R:3" + cell +
          "1 O 1 2 3\n2 H 1.5 2.5 3\n3 H 1 2 4\n",
      "3\nProperties=pos:R:3:species:S:1" + cell + "1 2 3 O\n1.5 2.5 3 H\n1 2 4 H\n",
      "3\nProperties=species:S:1:pos:R:3:energy:R:1" + cell +
          "O 1 2 3 nan\nH 1.5 2.5 3 0\nH 1 2 4 0\n",
      "3\nwater" + cell + "O 1.0D+00 2 3.0d0\nH 1.5 2.5 3\nH 1 2 4\n",
  };
  const std::string path = dseams_test::freshFile("dseams_chem_columns.xyz").string();
  Cloud wanted;
  for (const std::string &step : steps) {
    std::ofstream(path, std::ios::binary) << step;
    const Cloud alone = sinp::readXYZ(path);
    REQUIRE(alone.nop == 3);
    if (wanted.nop == 0) {
      wanted = alone;
    }
    INFO(step);
    CHECK(sameCloud(alone, wanted));
  }
  REQUIRE(wanted.box == std::vector<double>{20.0 + 0.0001 + 3.0, 20.0, 16.0, 0.0001, -3.0, 2.0});
  REQUIRE(wanted.boxLow == std::vector<double>{-4.0, 0.5, 0.0});
  REQUIRE(wanted.boxEdges == std::vector<double>{20.0, 18.0, -1.0, 0.5});
  // chemfiles knows the elements.
  wanted.pts[0].type = 8;
  wanted.pts[1].type = wanted.pts[2].type = 1;

  {
    std::ofstream out(path, std::ios::binary);
    for (const std::string &step : steps) {
      out << step;
    }
  }
  settledFiles({path});
  const int count = static_cast<int>(steps.size());
  CHECK(sinp::chemfilesSteps(path) == count);
  const auto check = [&](int frame, const Cloud &cloud) {
    INFO(steps[static_cast<std::size_t>(frame - 1)]);
    wanted.currentFrame = frame;
    CHECK(sameCloud(cloud, wanted));
  };
  for (const int frame : {7, 1, 4, 2, 6, 3, 5, 5, 1}) {
    check(frame, sinp::openFrame(path, frame, -1));
  }
  CHECK(fdsForPath(path).size() == 1);
  int walked = 0;
  sinp::forEachChemfilesStep(path, 1, 0, -1, [&](int frame, Cloud &cloud) {
    CHECK(frame == ++walked);
    check(frame, cloud);
  });
  CHECK(walked == count);
  CHECK(sinp::openFrame(path, 5, 0).nop == 1);
}

TEST_CASE("an XYZ step whose comment cannot be followed is refused", "[chemfiles]") {
  const std::string good = "1\nLattice=\"9 0 0 0 9 0 0 0 9\"\nO 1 2 3\n";
  const std::vector<std::pair<std::string, std::string>> bad = {
      // The atoms of a turned cell would stay where they are.
      {"1\nLattice=\"9 1 0 0 9 0 0 0 9\"\nO 1 2 3\n", "XYZ Lattice is not a reduced cell."},
      {"1\nLattice=\"9 0 0 0 9 0 0 0 0\"\nO 1 2 3\n", "XYZ Lattice is not a reduced cell."},
      {"1\nLattice=\"9 9 9\"\nO 1 2 3\n", "XYZ Lattice is not a cell."},
      {"1\nProperties=species:S:1:velo:R:3\nO 1 2 3\n",
       "XYZ Properties=\"species:S:1:velo:R:3\" names no column pos:R:3."},
  };
  const std::string path = dseams_test::freshFile("dseams_chem_refused.xyz").string();
  {
    std::ofstream out(path, std::ios::binary);
    out << good;
    for (const auto &[step, reason] : bad) {
      out << step;
    }
    out << good;
  }
  settledFiles({path});
  const int count = static_cast<int>(bad.size()) + 2;
  REQUIRE(sinp::chemfilesSteps(path) == count);
  for (int frame = 2; frame < count; ++frame) {
    const std::string wanted = "cannot read frame " + std::to_string(frame) + " of " + path + ": " +
                               bad[static_cast<std::size_t>(frame - 2)].second;
    CHECK_THROWS_WITH(sinp::openFrame(path, frame, -1), wanted);
    int walked = 0;
    CHECK_THROWS_WITH(
        sinp::forEachChemfilesStep(path, frame, 0, -1, [&](int, Cloud &) { ++walked; }), wanted);
    CHECK(walked == 0);
  }
  // The reader goes on behind such a step.
  CHECK(fdsForPath(path).size() == 1);
  CHECK(sinp::openFrame(path, 1, -1).nop == 1);
  CHECK(sinp::openFrame(path, count, -1).nop == 1);
  // A frame without a cell may have nine zeros for it.
  std::ofstream(path, std::ios::binary) << "1\nLattice=\"0 0 0 0 0 0 0 0 0\"\nO 1 2 3\n";
  const Cloud bare = sinp::openFrame(path, 1, -1);
  CHECK(bare.nop == 1);
  CHECK(bare.box.empty());
}

TEST_CASE("a selection finds the names, columns and cell of an XYZ step", "[chemfiles]") {
  // The hydrogen is 0.6 A from the first oxygen, through a face of a cell whose
  // three angles differ.
  const std::string path = dseams_test::freshFile("dseams_chem_chosen.xyz").string();
  std::ofstream(path, std::ios::binary)
      << "3\nLattice=\"10 0 0 3 10 0 -2 -4 10\" "
         "Properties=mol:I:1:charge:R:1:pos:R:3:species:S:1\n"
         "4 -1.0 0.5 1 1 O\n5 -0.8D0 5 1 1 O\n4 0.5 -1.5 -3 10.4 H\n";
  const auto chosen = [&](const std::string &selection) {
    std::vector<int> ids;
    for (const auto &point : sinp::openFrame(path, 1, -1, selection).pts) {
      ids.push_back(point.atomID);
    }
    return ids;
  };
  CHECK(chosen("") == std::vector<int>{1, 2, 3});
  CHECK(chosen("name O") == std::vector<int>{1, 2});
  CHECK(chosen("[charge] < -0.9") == std::vector<int>{1});
  CHECK(chosen("name O and distance(#1, name H) < 1") == std::vector<int>{1});
  const Cloud all = sinp::openFrame(path, 1, -1);
  REQUIRE(all.nop == 3);
  CHECK((all.pts[0].molID == 4 && all.pts[1].molID == 5 && all.pts[2].molID == 4));
}

TEST_CASE("the end of an XYZ file cuts off its last step alone", "[chemfiles]") {
  const std::string path = dseams_test::freshFile("dseams_chem_cut.xyz").string();
  std::ofstream(path, std::ios::binary)
      << stepText("xyz", 1, 2) << stepText("xyz", 2, 2) << "5\n\nO 1 2 3\nO 4 5 6\n";
  CHECK(sinp::chemfilesSteps(path) == 3);
  CHECK(isStep(sinp::openFrame(path, 1, -1), 1, 2));
  CHECK(isStep(sinp::openFrame(path, 2, -1), 2, 2));
  CHECK_THROWS_WITH(sinp::openFrame(path, 3, -1),
                    "cannot read frame 3 of " + path +
                        ": XYZ frame is truncated: expected 5 atoms, read 2.");
}
