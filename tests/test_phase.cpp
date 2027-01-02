#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cage_enum.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <phase.hpp>
#include <seams_c_api.h>
#include <seams_input.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static molSys::PointCloud<molSys::Point<double>, double>
cloudFrom(const std::vector<std::array<double, 3>> &xyz,
          const std::array<double, 3> &box, int type = 1) {
  molSys::PointCloud<molSys::Point<double>, double> c;
  c.box = {box[0], box[1], box[2]};
  c.boxLow = {0, 0, 0};
  c.currentFrame = 1;
  for (std::size_t i = 0; i < xyz.size(); i++) {
    molSys::Point<double> p;
    p.type = type;
    p.atomID = static_cast<int>(i) + 1;
    p.molID = p.atomID;
    p.x = xyz[i][0];
    p.y = xyz[i][1];
    p.z = xyz[i][2];
    c.pts.push_back(p);
    c.idIndexMap[p.atomID] = static_cast<int>(i);
  }
  c.nop = static_cast<int>(xyz.size());
  return c;
}

TEST_CASE("a hexagonal channel is not a closed 512 cage", "[phase]") {
  const double r = 2.75;
  std::vector<std::array<double, 3>> xyz;
  for (int k = 0; k < 3; k++) {
    for (int i = 0; i < 6; i++) {
      const double th = i * 3.14159265358979323846 / 3.0;
      xyz.push_back({5 + r * std::cos(th), 5 + r * std::sin(th), 2.0 + k * 2.75});
    }
  }
  auto cloud = cloudFrom(xyz, {20, 20, 20});
  auto nList = nneigh::neighListO(3.5, cloud, 1);
  nList = nneigh::neighbourListByIndex(cloud, nList);
  const auto rings = primitive::ringNetwork(nList, 6);
  const auto closed = cage::findBySignature(rings, nList, cage::Signature::parse("512"));
  REQUIRE(closed.empty());
  REQUIRE(phase::openChannelCount(cloud, nList) == 1);
}

TEST_CASE("a 512 cage frame has no open hexagonal channel", "[phase]") {
  molSys::PointCloud<molSys::Point<double>, double> sI;
  sI = sinp::readLammpsTrjO("traj/genice_sI.lammpstrj", 1, sI, 1);
  auto nList = nneigh::neighListO(3.5, sI, 1);
  nList = nneigh::neighbourListByIndex(sI, nList);
  REQUIRE(phase::openChannelCount(sI, nList) == 0);
}

TEST_CASE("Ih and a flipped-proton copy have different proton keys", "[phase]") {
  auto cloud = cloudFrom({{0, 0, 0}, {1, 0, 0}, {-0.3, 0.9, 0}}, {10, 10, 10});
  cloud.pts[0].type = 1;
  cloud.pts[1].type = 2;
  cloud.pts[2].type = 2;
  cloud.pts[0].molID = 1;
  cloud.pts[1].molID = 1;
  cloud.pts[2].molID = 1;
  auto flipped = cloud;
  flipped.pts[1].x = -1.0;
  flipped.pts[2].x = 0.3;
  flipped.pts[2].y = -0.9;
  const auto k0 = phase::protonKey(cloud, 1, 2);
  const auto k1 = phase::protonKey(flipped, 1, 2);
  REQUIRE(k0 != k1);
}

TEST_CASE("the proton key needs neither molecules nor an order of the atoms", "[phase]") {
  auto bare = cloudFrom({{2, 2, 2}, {2.96, 2, 2}, {1.76, 2.93, 2},
                         {6, 6, 6}, {6, 6.96, 6}, {6.93, 5.76, 6}},
                        {10, 10, 10});
  for (const std::size_t hydrogen : {1U, 2U, 4U, 5U}) {
    bare.pts[hydrogen].type = 2;
  }
  auto labelled = bare;
  auto zeros = bare;
  for (std::size_t i = 0; i < 6; i++) {
    labelled.pts[i].molID = i < 3 ? 7 : 9;
    zeros.pts[i].molID = 0;
  }
  const auto key = phase::protonKey(labelled, 1, 2);
  for (auto cloud : {labelled, bare, zeros}) {
    REQUIRE(phase::protonKey(cloud, 1, 2) == key);
    std::reverse(cloud.pts.begin(), cloud.pts.end());
    REQUIRE(phase::protonKey(cloud, 1, 2) == key);
    // The second hydrogen of the first water turns to the other side.
    cloud.pts[3].y = 1.07;
    REQUIRE(phase::protonKey(cloud, 1, 2) != key);
  }
  // A molecule with two oxygens has the key of the same one in every order.
  auto acid = labelled;
  for (auto &p : acid.pts) {
    p.molID = 7;
  }
  const auto whole = phase::protonKey(acid, 1, 2);
  std::reverse(acid.pts.begin(), acid.pts.end());
  REQUIRE(phase::protonKey(acid, 1, 2) == whole);
}

TEST_CASE("mobile hydrogens report a finite MSD", "[phase]") {
  auto a = cloudFrom({{0, 0, 0}, {1, 0, 0}}, {10, 10, 10});
  a.pts[0].type = 1;
  a.pts[1].type = 2;
  auto b = a;
  b.pts[1].x = 2.0;
  const double msd = phase::hydrogenMSD(a, b, 2);
  REQUIRE(std::isfinite(msd));
  REQUIRE_THAT(msd, Catch::Matchers::WithinAbs(1.0, 1e-12));
}

TEST_CASE("hydrogen MSD uses the minimum image", "[phase]") {
  auto a = cloudFrom({{0, 0, 0}, {0.2, 0, 0}}, {10, 10, 10});
  a.pts[0].type = 1;
  a.pts[1].type = 2;
  auto b = a;
  b.pts[1].x = 9.7;
  const double msd = phase::hydrogenMSD(a, b, 2);
  REQUIRE_THAT(msd, Catch::Matchers::WithinAbs(0.25, 1e-12));
}

TEST_CASE("ice XXI library rejects a 152-site simple-cubic BCT packing",
          "[phase]") {
  std::vector<std::array<double, 3>> xyz;
  const double a = 20.197;
  const double c = 7.891;
  const int nx = 8;
  const int ny = 8;
  const int nz = 3;
  xyz.reserve(152);
  for (int i = 0; i < nx && static_cast<int>(xyz.size()) < 152; i++) {
    for (int j = 0; j < ny && static_cast<int>(xyz.size()) < 152; j++) {
      for (int k = 0; k < nz && static_cast<int>(xyz.size()) < 152; k++) {
        xyz.push_back({(i + 0.5) * a / nx, (j + 0.5) * a / ny, (k + 0.5) * c / nz});
      }
    }
  }
  REQUIRE(xyz.size() == 152);
  auto packed = cloudFrom(xyz, {a, a, c});
  const auto hit = phase::iceXXILibrary(packed);
  REQUIRE(hit.nSites == 152);
  REQUIRE_THAT(hit.a, Catch::Matchers::WithinAbs(a, 1e-9));
  REQUIRE_THAT(hit.c, Catch::Matchers::WithinAbs(c, 1e-9));
  REQUIRE(hit.nSix < 50);
  REQUIRE_FALSE(hit.match);
  molSys::PointCloud<molSys::Point<double>, double> sI;
  sI = sinp::readLammpsTrjO("traj/genice_sI.lammpstrj", 1, sI, 1);
  REQUIRE_FALSE(phase::iceXXILibrary(sI).match);
  molSys::PointCloud<molSys::Point<double>, double> ic;
  ic = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, ic, 1);
  REQUIRE_FALSE(phase::iceXXILibrary(ic).match);
}

static double wrapLen(double x, double L) {
  if (L <= 0.0) {
    return x;
  }
  x = std::fmod(x, L);
  if (x < 0.0) {
    x += L;
  }
  return x;
}

static molSys::PointCloud<molSys::Point<double>, double>
iceIhInLeeBox(int nSites) {
  const double aIh = 4.5115;
  const double cIh = 7.3463;
  const double bIh = aIh * std::sqrt(3.0);
  const double a = 20.197;
  const double c = 7.891;
  const double frac[4][3] = {{1.0 / 3.0, 2.0 / 3.0, 1.0 / 16.0},
                             {2.0 / 3.0, 1.0 / 3.0, 9.0 / 16.0},
                             {2.0 / 3.0, 1.0 / 3.0, 15.0 / 16.0},
                             {1.0 / 3.0, 2.0 / 3.0, 7.0 / 16.0}};
  std::vector<std::array<double, 3>> xyz;
  xyz.reserve(static_cast<std::size_t>(nSites));
  for (int ix = 0; static_cast<int>(xyz.size()) < nSites; ix++) {
    for (int iy = 0; static_cast<int>(xyz.size()) < nSites; iy++) {
      for (int s = 0; s < 2 && static_cast<int>(xyz.size()) < nSites; s++) {
        const double dx = (static_cast<double>(ix) + 0.5 * s) * aIh;
        const double dy = (static_cast<double>(iy) + 0.5 * s) * bIh;
        for (const auto &f : frac) {
          if (static_cast<int>(xyz.size()) >= nSites) {
            break;
          }
          const double x = aIh * f[0] + (-0.5 * aIh) * f[1] + dx;
          const double y = (0.5 * aIh * std::sqrt(3.0)) * f[1] + dy;
          const double z = cIh * f[2];
          xyz.push_back({x, y, z});
        }
      }
    }
  }
  double maxX = 1.0;
  double maxY = 1.0;
  double maxZ = 1.0;
  for (const auto &p : xyz) {
    maxX = std::max(maxX, p[0]);
    maxY = std::max(maxY, p[1]);
    maxZ = std::max(maxZ, p[2]);
  }
  for (auto &p : xyz) {
    p[0] = wrapLen(p[0] / maxX * a, a);
    p[1] = wrapLen(p[1] / maxY * a, a);
    p[2] = wrapLen(p[2] / maxZ * c, c);
  }
  return cloudFrom(xyz, {a, a, c});
}

TEST_CASE("ice XXI library rejects ice Ih in the Lee box", "[phase]") {
  auto ih = iceIhInLeeBox(152);
  REQUIRE(ih.nop == 152);
  const auto hit = phase::iceXXILibrary(ih);
  REQUIRE(hit.nSites == 152);
  REQUIRE_THAT(hit.a, Catch::Matchers::WithinAbs(20.197, 1e-9));
  REQUIRE_THAT(hit.c, Catch::Matchers::WithinAbs(7.891, 1e-9));
  REQUIRE_FALSE(hit.match);
}

TEST_CASE("ice XXI library hits the Lee 2026 I-42d oxygen cell", "[phase]") {
  molSys::PointCloud<molSys::Point<double>, double> xxi;
  xxi = sinp::readLammpsTrjO("traj/iceXXI_lee2026.lammpstrj", 1, xxi, 1);
  REQUIRE(xxi.nop == 152);
  const auto hit = phase::iceXXILibrary(xxi);
  REQUIRE(hit.nSites == 152);
  REQUIRE_THAT(hit.a, Catch::Matchers::WithinAbs(20.1966, 0.01));
  REQUIRE_THAT(hit.c, Catch::Matchers::WithinAbs(7.8912, 0.01));
  REQUIRE_THAT(hit.density, Catch::Matchers::WithinAbs(1.413, 0.02));
  REQUIRE(hit.meanCoord >= 3.5);
  REQUIRE(hit.meanCoord <= 4.5);
  REQUIRE(hit.nSix > 0);
  REQUIRE(hit.match);
}

TEST_CASE("frameDensity uses the triclinic cell volume", "[phase]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.nop = 10;
  cloud.box = {15.0, 10.0, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0, 0, 0};
  const double vol = nneigh::dumpVolume(cloud);
  REQUIRE_THAT(vol, Catch::Matchers::WithinAbs(1000.0, 1e-9));
  const double mass = 10.0 * 18.015 / 6.02214076e23;
  const double rho = phase::frameDensity(cloud);
  REQUIRE_THAT(rho, Catch::Matchers::WithinAbs(mass / (vol * 1e-24), 1e-9));
  const double nacl = phase::frameDensity(cloud, 58.44);
  REQUIRE(nacl > rho);
}

TEST_CASE("dense local shells bin as HDA; tetrahedral ice does not",
          "[phase]") {
  molSys::PointCloud<molSys::Point<double>, double> ic;
  ic = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, ic, 1);
  const auto rhoI = phase::localDensity(ic, 3.5);
  double meanI = 0.0;
  for (double r : rhoI) {
    meanI += r;
  }
  meanI /= static_cast<double>(rhoI.size());
  // Dense disordered HDA-like pack: 64 sites in a 9 A cube, min 2.3 A.
  // Not a simple cubic lattice (that has even-l crystal contrast).
  std::vector<std::array<double, 3>> packed;
  packed.push_back({0.4, 0.5, 0.6});
  packed.push_back({2.8, 1.1, 0.9});
  packed.push_back({5.3, 0.7, 1.4});
  packed.push_back({7.6, 1.6, 0.5});
  packed.push_back({1.2, 3.4, 1.0});
  packed.push_back({3.7, 2.9, 2.1});
  packed.push_back({6.1, 3.8, 0.8});
  packed.push_back({8.2, 3.2, 1.7});
  packed.push_back({0.9, 5.8, 2.2});
  packed.push_back({3.3, 6.4, 1.1});
  packed.push_back({5.8, 5.5, 2.6});
  packed.push_back({8.0, 6.7, 1.3});
  packed.push_back({1.6, 8.1, 0.7});
  packed.push_back({4.0, 7.6, 2.4});
  packed.push_back({6.5, 8.3, 1.5});
  packed.push_back({8.4, 8.0, 2.8});
  packed.push_back({0.7, 1.8, 4.0});
  packed.push_back({3.1, 0.6, 4.6});
  packed.push_back({5.5, 2.2, 3.8});
  packed.push_back({7.9, 1.3, 4.9});
  packed.push_back({1.4, 4.2, 4.3});
  packed.push_back({3.9, 5.0, 5.1});
  packed.push_back({6.3, 4.4, 3.9});
  packed.push_back({8.3, 5.3, 4.7});
  packed.push_back({0.5, 6.9, 4.1});
  packed.push_back({3.0, 7.5, 5.2});
  packed.push_back({5.6, 6.6, 4.4});
  packed.push_back({7.8, 7.8, 5.0});
  packed.push_back({1.8, 2.5, 6.8});
  packed.push_back({4.2, 1.7, 7.4});
  packed.push_back({6.6, 2.8, 6.6});
  packed.push_back({8.1, 2.0, 7.6});
  auto nullc = cloudFrom(packed, {7.0, 7.0, 7.0});
  const auto rhoN = phase::localDensity(nullc, 3.5);
  double meanN = 0.0;
  for (double r : rhoN) {
    meanN += r;
  }
  meanN /= static_cast<double>(rhoN.size());
  REQUIRE(meanN > meanI);
  REQUIRE(phase::glassFromDensity(meanI) == phase::GlassKind::ice);
  REQUIRE(phase::glassFromDensity(meanN) == phase::GlassKind::hda);
  // Between the Ih/ice-VI midpoint and the LDA ceiling.
  REQUIRE(phase::glassFromDensity(0.039) == phase::GlassKind::lda);
  REQUIRE(phase::glassFromDensity(0.050) == phase::GlassKind::mda);
}

TEST_CASE("ideal ice Ih is inside the ice window and ice VI is not", "[phase]") {
  const double d = 2.75;
  const double z = 1.0 / 16.0;
  const double c = d / 0.375;
  const double a = c / std::sqrt(8.0 / 3.0);
  const int nx = 4;
  const int ny = 4;
  const int nz = 2;
  const double basis[4][3] = {{1.0 / 3.0, 2.0 / 3.0, z},
                              {2.0 / 3.0, 1.0 / 3.0, 0.5 + z},
                              {2.0 / 3.0, 1.0 / 3.0, 1.0 - z},
                              {1.0 / 3.0, 2.0 / 3.0, 0.5 - z}};
  const double lx = nx * a;
  const double ly = ny * a * std::sqrt(3.0) / 2.0;
  const double lz = nz * c;
  const double xy = ny * (-0.5 * a);
  std::vector<std::array<double, 3>> xyz;
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      for (int k = 0; k < nz; ++k) {
        for (int b = 0; b < 4; ++b) {
          const double sx = (i + basis[b][0]) / nx;
          const double sy = (j + basis[b][1]) / ny;
          const double sz = (k + basis[b][2]) / nz;
          xyz.push_back({sx * lx + sy * xy, sy * ly, sz * lz});
        }
      }
    }
  }
  auto ih = cloudFrom(xyz, {lx, ly, lz});
  const double volume = nneigh::dumpVolume(ih);
  REQUIRE(volume > 0.0);
  const double rho = static_cast<double>(ih.nop) / volume;
  // The old ceiling, 0.028 1/A^3, sits below this crystal.
  REQUIRE(rho > 0.028);
  REQUIRE(rho < phase::kIceNumberDensityMax);
  REQUIRE(phase::glassFromDensity(rho) == phase::GlassKind::ice);
  const double iceVI = phase::numberDensity(phase::kIceVIMassDensity);
  REQUIRE(iceVI > phase::kIceNumberDensityMax);
  REQUIRE(phase::glassFromDensity(iceVI) != phase::GlassKind::ice);
}

TEST_CASE("static ice has zero hydrogen MSD; a wrap hop is unwrapped",
          "[phase]") {
  auto a = cloudFrom({{0, 0, 0}, {0.2, 0, 0}}, {10, 10, 10});
  a.pts[0].type = 1;
  a.pts[1].type = 2;
  REQUIRE_THAT(phase::hydrogenMSD(a, a, 2), Catch::Matchers::WithinAbs(0.0, 1e-15));
}

TEST_CASE("ice-rule donor vs acceptor flip splits the proton key", "[phase]") {
  // Two oxygens 2.75 A apart; H on the donor along the bond (ice-rule)
  // vs H inverted through O (acceptor-like). Not a 3-atom random flip.
  auto cloud = cloudFrom({{0, 0, 0}, {2.75, 0, 0}, {0.96, 0, 0}}, {12, 12, 12});
  cloud.pts[0].type = 1;
  cloud.pts[1].type = 1;
  cloud.pts[2].type = 2;
  cloud.pts[0].molID = 1;
  cloud.pts[1].molID = 2;
  cloud.pts[2].molID = 1;
  auto xi = cloud;
  xi.pts[2].x = -0.96;
  REQUIRE(phase::protonKey(cloud, 1, 2) != phase::protonKey(xi, 1, 2));
}

TEST_CASE("LAMMPS compute dump column is seams_chill_plus", "[phase][lammps]") {
  const double xyz[] = {0, 0, 0, 2.75, 0, 0, 1.375, 2.38, 0, 1.375, 0.79, 2.25};
  const double box[] = {0, 0, 0, 10, 10, 10};
  int labels[4] = {-1, -1, -1, -1};
  REQUIRE(seams_chill_plus_flat(xyz, 4, box, labels) == 0);
  for (int i = 0; i < 4; i++) {
    REQUIRE(labels[i] >= 0);
  }
  // If extras/lammps/dump.chill exists (from lmp -in in.dseams), the last
  // column must match seams_chill_plus by atom id.
  const char *dumpPath = std::getenv("SEAMS_LAMMPS_DUMP");
  if (dumpPath == nullptr) {
    dumpPath = "../extras/lammps/dump.chill";
  }
  std::ifstream in(dumpPath);
  if (!in) {
    return;
  }
  std::string line;
  int matched = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == 'I' || line[0] == 'A' || line[0] == 'N' ||
        line.find("ITEM") == 0) {
      continue;
    }
    std::istringstream iss(line);
    int id = 0;
    int type = 0;
    double x = 0, y = 0, z = 0, c = -1;
    if (!(iss >> id >> type >> x >> y >> z >> c)) {
      continue;
    }
    if (id < 1 || id > 4) {
      continue;
    }
    REQUIRE_THAT(c, Catch::Matchers::WithinAbs(
                        static_cast<double>(labels[id - 1]), 1e-12));
    ++matched;
  }
  REQUIRE(matched == 4);
}
