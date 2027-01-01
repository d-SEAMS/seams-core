#include "fresh_temp.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bop.hpp>
#include <cluster.hpp>
#include <cluster_rows.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <seams_input.hpp>
#include <site.hpp>

#include <cmath>
#include <filesystem>
#include <unordered_map>

// Helper: build a PointCloud with some "ice" and some "water" particles
// to test the clustering machinery at the linked-list level.
// We test singleClusterLinkedList since largestIceCluster and clusterAnalysis
// require file I/O (sout::writeClusterStats), making them harder to unit test.
static molSys::PointCloud<molSys::Point<double>, double>
makeClusterCloud(int nAtoms, double spacing) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {100.0, 100.0, 100.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  // Place atoms in a line along x, separated by spacing
  for (int i = 0; i < nAtoms; i++) {
    molSys::Point<double> pt;
    pt.type = 1;
    pt.atomID = i;
    pt.molID = i;
    pt.x = spacing * i;
    pt.y = 0.0;
    pt.z = 0.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = nAtoms;
  return cloud;
}

TEST_CASE("largest masked component breaks ties by the final root", "[cluster]") {
  // Row 4 joins two pairs and remains the root of {0,4,5,6}. The
  // other group has root 1. Atom 8 bridges them only when selected.
  const std::vector<int> offsets{0, 2, 6, 7, 8, 10, 11, 13, 14, 16};
  const std::vector<int> cols{6, 8, 2, 3, 7, 8, 1, 1, 5, 6, 4, 0, 4, 1, 0, 1};
  std::vector<char> mask(9, 1);
  mask[8] = 0;
  CHECK(clump::largestComponent(offsets, cols, mask) == std::vector<int>{1, 2, 3, 7});
  mask[8] = 1;
  CHECK(clump::largestComponent(offsets, cols, mask) ==
        std::vector<int>{0, 1, 2, 3, 4, 5, 6, 7, 8});
  mask.assign(9, 0);
  CHECK(clump::largestComponent(offsets, cols, mask).empty());
  mask[5] = mask[7] = 1;
  CHECK(clump::largestComponent(offsets, cols, mask) == std::vector<int>{5});
  CHECK(clump::largestComponent({}, {}, {}).empty());
}

TEST_CASE("singleClusterLinkedList groups all connected atoms", "[cluster]") {
  // 4 atoms in a line with spacing 1.0; cutoff 1.5 connects consecutive pairs
  auto cloud = makeClusterCloud(4, 1.0);
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  std::vector<int> linkedList;
  int result = clump::singleClusterLinkedList(cloud, nList, linkedList);

  REQUIRE(result == 0);
  REQUIRE(linkedList.size() == 4);

  // In a linked list for a single cluster, following the links from any
  // start should visit all 4 atoms before returning to start.
  int start = 0;
  int current = start;
  int count = 0;
  do {
    current = linkedList[static_cast<std::size_t>(current)];
    count++;
  } while (current != start && count <= 4);

  // All 4 atoms should be in one cluster
  REQUIRE(count == 4);
  REQUIRE(current == start);
}

TEST_CASE("singleClusterLinkedList with disconnected atom", "[cluster]") {
  // 3 atoms close together + 1 far away
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {100.0, 100.0, 100.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  double coords[4][3] = {
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {50.0, 50.0, 50.0}};

  for (int i = 0; i < 4; i++) {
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
  cloud.nop = 4;

  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  std::vector<int> linkedList;
  clump::singleClusterLinkedList(cloud, nList, linkedList);

  REQUIRE(linkedList.size() == 4);

  // The isolated atom (index 3) should point to itself
  // (no neighbour to swap with)
  REQUIRE(linkedList[3] == 3);
}

TEST_CASE("recenterClusterCloud shifts centroid toward box center",
          "[cluster]") {
  // Build a small cluster offset from the box center
  auto cloud = makeClusterCloud(3, 1.0);
  // Atoms at x=0,1,2; box center is at 50

  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);
  int result = clump::recenterClusterCloud(cloud, nList);

  REQUIRE(result == 0);

  // After recentering, the centroid should be at the box center (50,50,50)
  double cx = 0.0, cy = 0.0, cz = 0.0;
  for (std::size_t i = 0; i < static_cast<std::size_t>(cloud.nop); i++) {
    cx += cloud.pts[i].x;
    cy += cloud.pts[i].y;
    cz += cloud.pts[i].z;
  }
  cx /= cloud.nop;
  cy /= cloud.nop;
  cz /= cloud.nop;

  REQUIRE_THAT(cx, Catch::Matchers::WithinAbs(50.0, 1e-8));
  REQUIRE_THAT(cy, Catch::Matchers::WithinAbs(50.0, 1e-8));
  REQUIRE_THAT(cz, Catch::Matchers::WithinAbs(50.0, 1e-8));
}

TEST_CASE("recenterClusterCloud unwraps a mixed image on dump H",
          "[cluster]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> a;
  a.x = 0.5;
  a.y = 0.5;
  a.z = 1.0;
  a.atomID = 1;
  molSys::Point<double> b;
  b.x = 1.0;
  b.y = 8.0;
  b.z = 1.0;
  b.atomID = 2;
  cloud.pts.push_back(a);
  cloud.pts.push_back(b);
  cloud.idIndexMap[1] = 0;
  cloud.idIndexMap[2] = 1;
  const std::vector<std::vector<int>> nList = {{0, 1}, {1, 0}};
  double x0, y0, z0, x1, y1, z1;
  REQUIRE(gen::unwrappedCoordShift(cloud, 0, 1, &x0, &y0, &z0, &x1, &y1,
                                   &z1) == 0);
  REQUIRE(clump::recenterClusterCloud(cloud, nList) == 0);
  const double dx = cloud.pts[0].x - cloud.pts[1].x;
  const double dy = cloud.pts[0].y - cloud.pts[1].y;
  const double dz = cloud.pts[0].z - cloud.pts[1].z;
  REQUIRE_THAT(dx, Catch::Matchers::WithinAbs(x0 - x1, 1e-10));
  REQUIRE_THAT(dy, Catch::Matchers::WithinAbs(y0 - y1, 1e-10));
  REQUIRE_THAT(dz, Catch::Matchers::WithinAbs(z0 - z1, 1e-12));
  REQUIRE_THAT(dx, Catch::Matchers::WithinAbs(4.5, 1e-10));
  REQUIRE_THAT(dy, Catch::Matchers::WithinAbs(1.160254037844386, 1e-10));
  double cx = 0.0, cy = 0.0, cz = 0.0;
  for (std::size_t i = 0; i < static_cast<std::size_t>(cloud.nop); i++) {
    cx += cloud.pts[i].x;
    cy += cloud.pts[i].y;
    cz += cloud.pts[i].z;
  }
  cx /= cloud.nop;
  cy /= cloud.nop;
  cz /= cloud.nop;
  REQUIRE_THAT(cx, Catch::Matchers::WithinAbs(7.5, 1e-10));
  REQUIRE_THAT(cy, Catch::Matchers::WithinAbs(4.330127018922193, 1e-10));
  REQUIRE_THAT(cz, Catch::Matchers::WithinAbs(5.0, 1e-12));
}

TEST_CASE("recenterClusterCloud unwraps a three-atom mixed-image chain",
          "[cluster]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 3;
  molSys::Point<double> a;
  a.x = 0.5;
  a.y = 0.5;
  a.z = 1.0;
  a.atomID = 1;
  molSys::Point<double> b;
  b.x = 1.0;
  b.y = 8.0;
  b.z = 1.0;
  b.atomID = 2;
  molSys::Point<double> c;
  c.x = 2.5;
  c.y = 0.5;
  c.z = 1.0;
  c.atomID = 3;
  cloud.pts.push_back(a);
  cloud.pts.push_back(b);
  cloud.pts.push_back(c);
  cloud.idIndexMap[1] = 0;
  cloud.idIndexMap[2] = 1;
  cloud.idIndexMap[3] = 2;
  const std::vector<std::vector<int>> nList = {{0, 1}, {1, 0, 2}, {2, 1}};
  REQUIRE(clump::recenterClusterCloud(cloud, nList) == 0);
  const auto dr01 = gen::relDist(cloud, 0, 1);
  const auto dr12 = gen::relDist(cloud, 1, 2);
  REQUIRE_THAT(cloud.pts[0].x - cloud.pts[1].x,
               Catch::Matchers::WithinAbs(dr01[0], 1e-10));
  REQUIRE_THAT(cloud.pts[0].y - cloud.pts[1].y,
               Catch::Matchers::WithinAbs(dr01[1], 1e-10));
  REQUIRE_THAT(cloud.pts[1].x - cloud.pts[2].x,
               Catch::Matchers::WithinAbs(dr12[0], 1e-10));
  REQUIRE_THAT(cloud.pts[1].y - cloud.pts[2].y,
               Catch::Matchers::WithinAbs(dr12[1], 1e-10));
}

TEST_CASE("largestIceCluster identifies clusters and writes stats",
          "[cluster]") {
  // Build a system with a few "ice" atoms close together and one "water" atom
  // far away
  auto cloud = makeClusterCloud(6, 1.0);
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  // Mark first 4 atoms as ice, last 2 as water
  std::vector<bool> isIce = {true, true, true, true, false, false};

  // Build an "ice" PointCloud from ice atoms
  molSys::PointCloud<molSys::Point<double>, double> iceCloud;
  molSys::copyCell(cloud, iceCloud);
  iceCloud.currentFrame = cloud.currentFrame;
  for (std::size_t i = 0; i < static_cast<std::size_t>(cloud.nop); i++) {
    if (isIce[i]) {
      iceCloud.pts.push_back(cloud.pts[i]);
      iceCloud.idIndexMap[cloud.pts[i].atomID] =
          static_cast<int>(iceCloud.pts.size()) - 1;
    }
  }
  iceCloud.nop = static_cast<int>(iceCloud.pts.size());

  // Build an ID-based neighbour list for the ice cloud
  auto iceNList = nneigh::neighListO(1.5, iceCloud, 1);

  std::vector<int> linkedList;
  std::vector<int> nClusters;
  std::unordered_map<int, int> indexNumber;

  std::string tmpPath = dseams_test::freshDir().string() + "/";

  int ret = clump::largestIceCluster(tmpPath, cloud, iceCloud, iceNList, isIce,
                                      linkedList, nClusters, indexNumber, 1);

  REQUIRE(ret == 0);
  REQUIRE(iceCloud.nop == 4);
  REQUIRE(gen::makeFracBox(iceCloud) == gen::makeFracBox(cloud));

  // The bounds of this cell give back an edge that is a rounding below 12.
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, 12.0, 12.0, 12.0, 4.9, 0.0, 0.0));
  REQUIRE(gen::makeFracBox(cloud.box, cloud.boxLow).lx < 12.0);
  for (const bool ice : {true, false}) {
    INFO("ice " << ice);
    isIce.assign(6, ice);
    const auto rows = nneigh::neighListO(1.5, cloud, 1);
    REQUIRE(clump::largestIceCluster(tmpPath, cloud, iceCloud, rows, isIce, linkedList, nClusters,
                                     indexNumber, 1) == 0);
    CHECK(iceCloud.nop == (ice ? 6 : 0));
    CHECK(gen::makeFracBox(iceCloud) == gen::makeFracBox(cloud));
  }
}

TEST_CASE("singleClusterLinkedList with single atom", "[cluster]") {
  auto cloud = makeClusterCloud(1, 1.0);
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  std::vector<int> linkedList;
  int result = clump::singleClusterLinkedList(cloud, nList, linkedList);

  REQUIRE(result == 0);
  REQUIRE(linkedList.size() == 1);
  REQUIRE(linkedList[0] == 0); // Points to itself
}

TEST_CASE("clusterAnalysis with Q6 on mW cubic trajectory", "[cluster]") {
  // Read O atoms from mW cubic ice
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  yCloud = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, yCloud, 1);
  REQUIRE(yCloud.nop > 0);

  // Build neighbour list
  auto nList = nneigh::neighListO(3.5, yCloud, 1);

  // Run CHILL correlation + ice type classification
  chill::getCorrel(yCloud, nList, false);
  chill::getIceTypeNoPrint(yCloud, nList, false);

  // clusterAnalysis expects the full yCloud and returns the largest ice cluster
  molSys::PointCloud<molSys::Point<double>, double> iceCloud;
  std::vector<std::vector<int>> iceNeighbourList;
  std::string tmpPath = dseams_test::freshDir().string() + "/";

  int ret = clump::clusterAnalysis(tmpPath, iceCloud, yCloud, nList,
                                    iceNeighbourList, 3.5, 1, "q6");
  REQUIRE(ret == 0);
  // mW cubic ice should produce a non-trivial ice cluster
  REQUIRE(iceCloud.nop > 0);
}

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

void addAtom(Cloud &cloud, int atomID, int molID, int type, double x, double y,
             double z) {
  molSys::Point<double> pt;
  pt.atomID = atomID;
  pt.molID = molID;
  pt.type = type;
  pt.x = x;
  pt.y = y;
  pt.z = z;
  cloud.idIndexMap[atomID] = static_cast<int>(cloud.pts.size());
  cloud.pts.push_back(pt);
  cloud.nop = static_cast<int>(cloud.pts.size());
}

std::vector<bool> maskOf(const Cloud &cloud, const site::Table &table,
                         site::Kind kind) {
  std::vector<bool> mask(static_cast<std::size_t>(cloud.nop), false);
  for (const int i : site::indicesOf(cloud, table, kind)) {
    if (i >= 0 && i < cloud.nop) {
      mask[static_cast<std::size_t>(i)] = true;
    }
  }
  return mask;
}

} // namespace

TEST_CASE("domain counts use selected in-slice indices on a sheared cell", "[cluster]") {
  Cloud cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  addAtom(cloud, 17, 1, 1, 0.2, 0.1, 1.0);
  addAtom(cloud, 23, 2, 1, 9.7, 0.1, 1.0);
  addAtom(cloud, 44, 3, 1, 1.2, 0.1, 1.0);
  addAtom(cloud, 77, 4, 1, 2.2, 0.1, 1.0);
  cloud.pts[2].inSlice = false;
  const std::vector<int> indices{3, 2, 0, 1, 3};
  const auto domain = clump::cutoffDomain(cloud, 1.2, indices);
  REQUIRE(domain.subset == 3);
  REQUIRE(domain.largest == 2);
  REQUIRE(domain.percolation == 2.0 / 3.0);
  const auto empty = clump::cutoffDomain(cloud, 1.2, {2});
  REQUIRE(empty.subset == 0);
  REQUIRE(empty.largest == 0);
  REQUIRE(empty.percolation == 0.0);
}

TEST_CASE("largestDomain polar star plus isolated polar", "[cluster]") {
  site::Table table;
  table.typeToKind[1] = site::Kind::cationHead;
  table.typeToKind[2] = site::Kind::anion;
  table.typeToKind[3] = site::Kind::tail;

  Cloud cloud;
  cloud.box = {100.0, 100.0, 100.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  addAtom(cloud, 1, 1, 1, 0.0, 0.0, 0.0);
  addAtom(cloud, 2, 2, 1, 1.0, 0.0, 0.0);
  addAtom(cloud, 3, 3, 2, 0.0, 1.0, 0.0);
  addAtom(cloud, 4, 4, 2, 0.0, 0.0, 1.0);
  addAtom(cloud, 5, 5, 1, 50.0, 50.0, 50.0);
  addAtom(cloud, 6, 6, 3, 0.5, 0.5, 0.5);

  const auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);
  std::vector<std::vector<int>> idList(nList.size());
  for (std::size_t i = 0; i < nList.size(); ++i) {
    idList[i].reserve(nList[i].size());
    for (const int idx : nList[i]) {
      idList[i].push_back(cloud.pts[static_cast<std::size_t>(idx)].atomID);
    }
  }

  const auto polar = clump::largestDomain(cloud, idList,
                                          maskOf(cloud, table, site::Kind::polar));
  REQUIRE(polar.subset == 5);
  REQUIRE(polar.largest == 4);
  REQUIRE_THAT(polar.percolation,
               Catch::Matchers::WithinAbs(4.0 / 5.0, 1e-12));

  const auto apolar = clump::largestDomain(
      cloud, idList, maskOf(cloud, table, site::Kind::apolar));
  REQUIRE(apolar.subset == 1);
  REQUIRE(apolar.largest == 1);
  REQUIRE_THAT(apolar.percolation, Catch::Matchers::WithinAbs(1.0, 1e-12));
}

TEST_CASE("largestDomain sheared MIC polar star", "[cluster]") {
  site::Table table;
  table.typeToKind[1] = site::Kind::cationHead;
  table.typeToKind[2] = site::Kind::anion;
  table.typeToKind[3] = site::Kind::tail;

  Cloud cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  addAtom(cloud, 1, 1, 1, 0.2, 0.1, 1.0);
  addAtom(cloud, 2, 2, 1, 9.7, 0.1, 1.0);
  addAtom(cloud, 3, 3, 2, 0.2, 1.1, 1.0);
  addAtom(cloud, 4, 4, 2, 0.2, 0.1, 2.0);
  addAtom(cloud, 5, 5, 1, 5.0, 4.0, 5.0);
  addAtom(cloud, 6, 6, 3, 7.0, 3.0, 4.0);

  REQUIRE_THAT(gen::periodicDistSq(cloud, 0, 1),
               Catch::Matchers::WithinAbs(0.25, 1e-9));

  const auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.2);
  std::vector<std::vector<int>> idList(nList.size());
  for (std::size_t i = 0; i < nList.size(); ++i) {
    idList[i].reserve(nList[i].size());
    for (const int idx : nList[i]) {
      idList[i].push_back(cloud.pts[static_cast<std::size_t>(idx)].atomID);
    }
  }

  const auto polar = clump::largestDomain(
      cloud, idList, maskOf(cloud, table, site::Kind::polar));
  REQUIRE(polar.subset == 5);
  REQUIRE(polar.largest == 4);
  REQUIRE_THAT(polar.percolation,
               Catch::Matchers::WithinAbs(4.0 / 5.0, 1e-12));
}

TEST_CASE("recenterClusterCloud preserves bonds on clusters spanning more than half the box",
          "[cluster]") {
  // 9-atom chain in an L=10 box with bond length 1.0 A (span = 8.0 A > L/2 = 5.0 A)
  // arranged across the periodic boundary x = 0 / 10 in non-sequential index order
  // so Stoddard's linked-list cycle links non-adjacent atoms > L/2 apart.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const double xs[9] = {0.5, 9.5, 1.5, 8.5, 2.5, 7.5, 3.5, 6.5, 4.5};
  for (int i = 0; i < 9; ++i) {
    molSys::Point<double> pt;
    pt.type = 1;
    pt.atomID = i + 1;
    pt.molID = i + 1;
    pt.x = xs[i];
    pt.y = 5.0;
    pt.z = 5.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[pt.atomID] = i;
  }
  cloud.nop = 9;

  const auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.2);
  REQUIRE(clump::recenterClusterCloud(cloud, nList) == 0);

  // Every bonded pair in nList must remain at its true 1.0 A bond length
  // in unwrapped coordinates (not torn apart by L = 10.0 A).
  for (int i = 0; i < cloud.nop; ++i) {
    for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size(); ++k) {
      const int j = nList[static_cast<std::size_t>(i)][k];
      const double dx = cloud.pts[static_cast<std::size_t>(i)].x -
                        cloud.pts[static_cast<std::size_t>(j)].x;
      const double dy = cloud.pts[static_cast<std::size_t>(i)].y -
                        cloud.pts[static_cast<std::size_t>(j)].y;
      const double dz = cloud.pts[static_cast<std::size_t>(i)].z -
                        cloud.pts[static_cast<std::size_t>(j)].z;
      const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
      REQUIRE_THAT(dist, Catch::Matchers::WithinAbs(1.0, 1e-10));
    }
  }

  // Centroid must be at the box center (5, 5, 5).
  double cx = 0.0, cy = 0.0, cz = 0.0;
  for (int i = 0; i < cloud.nop; ++i) {
    cx += cloud.pts[static_cast<std::size_t>(i)].x;
    cy += cloud.pts[static_cast<std::size_t>(i)].y;
    cz += cloud.pts[static_cast<std::size_t>(i)].z;
  }
  REQUIRE_THAT(cx / cloud.nop, Catch::Matchers::WithinAbs(5.0, 1e-10));
  REQUIRE_THAT(cy / cloud.nop, Catch::Matchers::WithinAbs(5.0, 1e-10));
  REQUIRE_THAT(cz / cloud.nop, Catch::Matchers::WithinAbs(5.0, 1e-10));
}
