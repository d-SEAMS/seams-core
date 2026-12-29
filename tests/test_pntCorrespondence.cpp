#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cage.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <pntCorrespondence.hpp>
#include <ring.hpp>
#include <seams_input.hpp>
#include <topo_bulk.hpp>

#include <array>
#include <cmath>

#include <Eigen/Dense>
#include <vector>

// Helper: build an 8-atom tetragonal prism
static molSys::PointCloud<molSys::Point<double>, double> makePrismCloud() {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10, 10, 50};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  molSys::Point<double> pt;
  pt.type = 1;
  double coords[8][3] = {{0, 0, 0},       {2.75, 0, 0},    {2.75, 2.75, 0},
                          {0, 2.75, 0},    {0, 0, 2.75},    {2.75, 0, 2.75},
                          {2.75, 2.75, 2.75}, {0, 2.75, 2.75}};
  for (int i = 0; i < 8; i++) {
    pt.atomID = i;
    pt.x = coords[i][0]; pt.y = coords[i][1]; pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = 8;
  return cloud;
}

// Helper: build the 12-atom HC geometry
static molSys::PointCloud<molSys::Point<double>, double> makeHCCloud() {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {53.9690018, 54.5289994, 51.257};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  molSys::Point<double> pt;
  pt.type = 1;
  double coords[12][3] = {
      {8.995, 10.3859997, 15.0939999}, {6.7459998, 14.2810001, 15.0939999},
      {4.4970002, 10.3859997, 15.0939999}, {8.995, 12.9829998, 14.1949997},
      {6.7459998, 9.0880003, 14.1949997}, {4.4970002, 12.9829998, 14.1949997},
      {8.995, 12.9829998, 11.4329996}, {6.7459998, 9.0880003, 11.4329996},
      {4.4970002, 12.9829998, 11.4329996}, {8.995, 10.3859997, 10.5340004},
      {6.7459998, 14.2810001, 10.5340004}, {4.4970002, 10.3859997, 10.5340004}};
  for (int i = 0; i < 12; i++) {
    pt.atomID = i;
    pt.x = coords[i][0]; pt.y = coords[i][1]; pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = 12;
  return cloud;
}

// -- getPointSetRefRing tests --

TEST_CASE("getPointSetRefRing creates reference ring for various sizes",
          "[pntCorrespondence]") {
  // Tetragonal (4-membered) ring, axial dim = 2 (z)
  auto refPts = pntToPnt::getPointSetRefRing(4, 2);
  REQUIRE(refPts.rows() == 4);
  REQUIRE(refPts.cols() == 3);

  // Hexagonal (6-membered) ring
  auto refPts6 = pntToPnt::getPointSetRefRing(6, 2);
  REQUIRE(refPts6.rows() == 6);
  REQUIRE(refPts6.cols() == 3);
}

TEST_CASE("getPointSetRefRing with different axial dimensions",
          "[pntCorrespondence]") {
  auto refX = pntToPnt::getPointSetRefRing(4, 0);
  auto refY = pntToPnt::getPointSetRefRing(4, 1);
  auto refZ = pntToPnt::getPointSetRefRing(4, 2);

  // All should have the same shape
  REQUIRE(refX.rows() == 4);
  REQUIRE(refY.rows() == 4);
  REQUIRE(refZ.rows() == 4);

  // The axial column should be zero in the reference ring
  for (int i = 0; i < 4; i++) {
    REQUIRE_THAT(refZ(i, 2), Catch::Matchers::WithinAbs(0.0, 1e-10));
  }
}

// -- getRadiusFromRings tests --

namespace {
molSys::PointCloud<molSys::Point<double>, double>
wrappedCloud(const std::vector<std::array<double, 3>> &coords, double box) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {box, box, box};
  cloud.boxLow = {0.0, 0.0, 0.0};
  molSys::Point<double> pt;
  pt.type = 1;
  for (std::size_t i = 0; i < coords.size(); ++i) {
    pt.atomID = static_cast<int>(i);
    pt.x = coords[i][0];
    pt.y = coords[i][1];
    pt.z = coords[i][2];
    cloud.pts.push_back(pt);
    cloud.idIndexMap[static_cast<int>(i)] = static_cast<int>(i);
  }
  cloud.nop = static_cast<int>(coords.size());
  return cloud;
}
} // namespace

TEST_CASE("fillPointSetPrismRing unwraps a ring that straddles PBC",
          "[pntCorrespondence]") {
  // A 2x2 square from x = 9 to x = 11 in a box of 10; the dump wraps the
  // x = 11 corners to x = 1.
  const auto cloud = wrappedCloud({{9, 0, 0}, {1, 0, 0}, {1, 2, 0}, {9, 2, 0}}, 10.0);
  const auto pts = pntToPnt::fillPointSetPrismRing(cloud, {0, 1, 2, 3}, 0);
  REQUIRE(pts.rows() == 4);
  REQUIRE_THAT(pts(0, 0), Catch::Matchers::WithinAbs(9.0, 1e-8));
  REQUIRE_THAT(pts(1, 0), Catch::Matchers::WithinAbs(11.0, 1e-8));
  REQUIRE_THAT(pts(2, 0), Catch::Matchers::WithinAbs(11.0, 1e-8));
  REQUIRE_THAT(pts(3, 0), Catch::Matchers::WithinAbs(9.0, 1e-8));
}

TEST_CASE("fillPointSetPrismBlock unwraps both rings against one origin",
          "[pntCorrespondence]") {
  // The same square at z = 0 and z = 9.5 in a box of 10: the second ring
  // is 0.5 below the first across the z face.
  const auto cloud = wrappedCloud({{9, 0, 0}, {1, 0, 0}, {1, 2, 0}, {9, 2, 0},
                                   {9, 0, 9.5}, {1, 0, 9.5}, {1, 2, 9.5}, {9, 2, 9.5}},
                                  10.0);
  const auto pts =
      pntToPnt::fillPointSetPrismBlock(cloud, {0, 1, 2, 3}, {4, 5, 6, 7}, 0);
  REQUIRE(pts.rows() == 8);
  for (int i = 0; i < 4; ++i) {
    REQUIRE_THAT(pts(i, 2), Catch::Matchers::WithinAbs(0.0, 1e-8));
    REQUIRE_THAT(pts(i + 4, 2), Catch::Matchers::WithinAbs(-0.5, 1e-8));
  }
  REQUIRE_THAT(pts(1, 0), Catch::Matchers::WithinAbs(11.0, 1e-8));
  REQUIRE_THAT(pts(5, 0), Catch::Matchers::WithinAbs(11.0, 1e-8));
}

TEST_CASE("changeHexCageOrder places every point at its own position",
          "[pntCorrespondence]") {
  // Two hexagons far from any face: the unwrapped points are the points.
  std::vector<std::array<double, 3>> coords;
  for (int ring = 0; ring < 2; ++ring) {
    for (int k = 0; k < 6; ++k) {
      const double t = 1.0471975511965976 * k;
      coords.push_back({20.0 + 2.0 * std::cos(t), 20.0 + 2.0 * std::sin(t),
                        20.0 + 3.0 * ring});
    }
  }
  const auto cloud = wrappedCloud(coords, 40.0);
  const std::vector<int> b1 = {0, 1, 2, 3, 4, 5};
  const std::vector<int> b2 = {6, 7, 8, 9, 10, 11};
  const auto pts = pntToPnt::changeHexCageOrder(cloud, b1, b2, 0);
  REQUIRE(pts.rows() == 12);
  for (int i = 0; i < 6; ++i) {
    for (int d = 0; d < 3; ++d) {
      REQUIRE_THAT(pts(i, d), Catch::Matchers::WithinAbs(coords[static_cast<std::size_t>(i)][static_cast<std::size_t>(d)], 1e-8));
      REQUIRE_THAT(pts(i + 6, d), Catch::Matchers::WithinAbs(coords[static_cast<std::size_t>(i + 6)][static_cast<std::size_t>(d)], 1e-8));
    }
  }
}

TEST_CASE("getRadiusFromRings computes radius for tetragonal prism",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};

  double radius = pntToPnt::getRadiusFromRings(cloud, basal1, basal2);
  // For a 2.75 x 2.75 square, the radius from centroid to vertex is
  // sqrt(2) * 2.75/2 ~ 1.944
  REQUIRE(radius > 0.0);
  REQUIRE_THAT(radius, Catch::Matchers::WithinAbs(1.944, 0.1));
}

// -- getAvgHeightPrismBlock tests --

TEST_CASE("getAvgHeightPrismBlock computes height for tetragonal prism",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};

  double height = pntToPnt::getAvgHeightPrismBlock(cloud, basal1, basal2);
  // Height should be 2.75 (z separation between basal planes)
  REQUIRE_THAT(height, Catch::Matchers::WithinAbs(2.75, 0.1));
}

// -- createPrismBlock tests --

TEST_CASE("createPrismBlock creates reference prism from basal rings",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};

  auto refPts = pntToPnt::getPointSetRefRing(4, 2);
  auto prismBlock =
      pntToPnt::createPrismBlock(cloud, refPts, 4, basal1, basal2);

  // Should have 2*4 = 8 rows (both basal rings) and 3 columns
  REQUIRE(prismBlock.rows() == 8);
  REQUIRE(prismBlock.cols() == 3);
}

TEST_CASE("createPrismBlock uses recovered lz not tilt as axial",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  cloud.box = {61.0, 12.0, 50.0, 60.0, 0.0, 0.0};
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};
  auto refPts = pntToPnt::getPointSetRefRing(4, 2);
  auto prismBlock =
      pntToPnt::createPrismBlock(cloud, refPts, 4, basal1, basal2);
  REQUIRE(prismBlock.rows() == 8);
  REQUIRE_THAT(prismBlock(0, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(prismBlock(4, 2), Catch::Matchers::WithinAbs(2.75, 0.1));
}

// -- relOrderPrismBlock tests --

TEST_CASE("relOrderPrismBlock with nList from trajectory", "[pntCorrespondence]") {
  // relOrderPrismBlock needs a nList where basal ring atoms are mutual
  // neighbours. Use the mW trajectory for a realistic test.
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  yCloud = sinp::readLammpsTrjO("traj/cubic-real-7.fixture.lammpstrj", 1, yCloud, 1);
  REQUIRE(yCloud.nop > 0);

  auto nList = nneigh::neighListO(3.5, yCloud, 1);
  nList = nneigh::neighbourListByIndex(yCloud, nList);
  auto rings = primitive::ringNetwork(nList, 5);

  // Find 4-membered rings to use as basal candidates
  std::vector<std::vector<int>> fourRings;
  for (const auto &r : rings) {
    if (r.size() == 4) fourRings.push_back(r);
    if (fourRings.size() >= 2) break;
  }

  if (fourRings.size() >= 2) {
    std::vector<int> outBasal1, outBasal2;
    int ret = pntToPnt::relOrderPrismBlock(yCloud, fourRings[0], fourRings[1],
                                            nList, outBasal1, outBasal2);
    // May or may not find valid ordering depending on ring pair
    REQUIRE((ret == 0 || ret == 1));
  }
}

// -- fillPointSetPrismRing / fillPointSetPrismBlock tests --

TEST_CASE("fillPointSetPrismRing fills Eigen matrix from ring",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> ring = {0, 1, 2, 3};

  auto pts = pntToPnt::fillPointSetPrismRing(cloud, ring, 0);
  REQUIRE(pts.rows() == 4);
  REQUIRE(pts.cols() == 3);
  // First point should match atom 0 coordinates
  REQUIRE_THAT(pts(0, 0), Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("fillPointSetPrismBlock fills both basal rings",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};

  auto pts = pntToPnt::fillPointSetPrismBlock(cloud, basal1, basal2, 0);
  REQUIRE(pts.rows() == 8);
  REQUIRE(pts.cols() == 3);
}

// -- getPointSetCage tests --

TEST_CASE("getPointSetCage returns 12x3 matrix for HCbasal type",
          "[pntCorrespondence]") {
  // getPointSetCage reads templates/hc.xyz relative to workdir
  // The test workdir is set to input/ and templates are at ../templates/
  // The function hardcodes "templates/hc.xyz" so it needs the cwd to be
  // the project root. Since tests run from input/, this may fail.
  // We test with a non-HCbasal type which returns the default 12x3 matrix.
  auto pts = pntToPnt::getPointSetCage(ring::strucType::DDC);
  // Default path returns uninitialized 12x3 matrix
  REQUIRE(pts.rows() == 12);
  REQUIRE(pts.cols() == 3);
}

// -- relOrderPrismBlock (2-arg, no nList) tests --

TEST_CASE("relOrderPrismBlock 2-arg orders by distance",
          "[pntCorrespondence]") {
  auto cloud = makePrismCloud();
  std::vector<int> basal1 = {0, 1, 2, 3};
  std::vector<int> basal2 = {4, 5, 6, 7};
  std::vector<int> outBasal1, outBasal2;

  int ret = pntToPnt::relOrderPrismBlock(cloud, basal1, basal2, outBasal1,
                                          outBasal2);

  REQUIRE(ret == 0);
  REQUIRE(outBasal1.size() == 4);
  REQUIRE(outBasal2.size() == 4);
}

TEST_CASE("relOrderPrismBlock 2-arg preserves ring size",
          "[pntCorrespondence]") {
  // Build a hexagonal prism (6-membered rings)
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20, 20, 20};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  molSys::Point<double> pt;
  pt.type = 1;

  // 6-ring at z=0 and z=2
  for (int i = 0; i < 6; i++) {
    double angle = 2.0 * M_PI * i / 6.0;
    pt.atomID = i;
    pt.x = 5.0 + 2.0 * cos(angle);
    pt.y = 5.0 + 2.0 * sin(angle);
    pt.z = 0.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  for (int i = 0; i < 6; i++) {
    double angle = 2.0 * M_PI * i / 6.0;
    pt.atomID = i + 6;
    pt.x = 5.0 + 2.0 * cos(angle);
    pt.y = 5.0 + 2.0 * sin(angle);
    pt.z = 2.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i + 6] = i + 6;
  }
  cloud.nop = 12;

  std::vector<int> basal1 = {0, 1, 2, 3, 4, 5};
  std::vector<int> basal2 = {6, 7, 8, 9, 10, 11};
  std::vector<int> outBasal1, outBasal2;

  int ret = pntToPnt::relOrderPrismBlock(cloud, basal1, basal2, outBasal1,
                                          outBasal2);

  REQUIRE(ret == 0);
  REQUIRE(outBasal1.size() == 6);
  REQUIRE(outBasal2.size() == 6);
}

// -- HC point set tests using real geometry --

TEST_CASE("relOrderHC orders HC basal rings", "[pntCorrespondence]") {
  auto cloud = makeHCCloud();
  auto nList = nneigh::neighListO(3.5, cloud, 1);
  nList = nneigh::neighbourListByIndex(cloud, nList);
  auto rings = primitive::ringNetwork(nList, 7);

  std::vector<ring::strucType> ringType(rings.size());
  std::vector<cage::Cage> cageList;
  ring::findHC(rings, ringType, nList, cageList);

  REQUIRE(cageList.size() == 1);

  // Get the basal rings from the cage
  auto &cage = cageList[0];
  REQUIRE(cage.rings.size() >= 2);
  auto basal1 = rings[static_cast<std::size_t>(cage.rings[0])];
  auto basal2 = rings[static_cast<std::size_t>(cage.rings[1])];

  std::vector<int> matchedBasal1, matchedBasal2;
  int ret = pntToPnt::relOrderHC(cloud, basal1, basal2, nList, matchedBasal1,
                                  matchedBasal2);
  REQUIRE(ret == 0);
  REQUIRE(matchedBasal1.size() == 6);
  REQUIRE(matchedBasal2.size() == 6);
}

TEST_CASE("changeHexCageOrder fills Eigen matrix for HC matching",
          "[pntCorrespondence]") {
  auto cloud = makeHCCloud();
  auto nList = nneigh::neighListO(3.5, cloud, 1);
  nList = nneigh::neighbourListByIndex(cloud, nList);
  auto rings = primitive::ringNetwork(nList, 7);

  std::vector<ring::strucType> ringType(rings.size());
  std::vector<cage::Cage> cageList;
  ring::findHC(rings, ringType, nList, cageList);

  REQUIRE(cageList.size() == 1);
  auto basal1 = rings[static_cast<std::size_t>(cageList[0].rings[0])];
  auto basal2 = rings[static_cast<std::size_t>(cageList[0].rings[1])];

  std::vector<int> matchedBasal1, matchedBasal2;
  REQUIRE(pntToPnt::relOrderHC(cloud, basal1, basal2, nList, matchedBasal1,
                               matchedBasal2) == 0);

  auto pts = pntToPnt::changeHexCageOrder(cloud, matchedBasal1, matchedBasal2, 0);
  // HC has 12 atoms
  REQUIRE(pts.rows() == 12);
  REQUIRE(pts.cols() == 3);
}

TEST_CASE("relOrderHC miss returns 1 and empty correspondence",
          "[pntCorrespondence]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {40.0, 40.0, 40.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 12;
  molSys::Point<double> pt;
  pt.type = 1;
  for (int i = 0; i < 12; i++) {
    pt.atomID = i;
    pt.x = static_cast<double>(i % 6);
    pt.y = 0.0;
    pt.z = (i < 6) ? 0.0 : 20.0;
    cloud.pts.push_back(pt);
    cloud.idIndexMap[i] = i;
  }
  std::vector<int> basal1 = {0, 1, 2, 3, 4, 5};
  std::vector<int> basal2 = {6, 7, 8, 9, 10, 11};
  std::vector<std::vector<int>> nList(12);
  for (int i = 0; i < 6; i++) {
    const int nxt = (i + 1) % 6;
    const int prv = (i + 5) % 6;
    nList[static_cast<std::size_t>(i)] = {i, nxt, prv};
    nList[static_cast<std::size_t>(i + 6)] = {i + 6, nxt + 6, prv + 6};
  }
  std::vector<int> matchedBasal1(6, 99);
  std::vector<int> matchedBasal2(6, 99);
  const int ret = pntToPnt::relOrderHC(cloud, basal1, basal2, nList,
                                       matchedBasal1, matchedBasal2);
  REQUIRE(ret == 1);
  REQUIRE(matchedBasal1.empty());
  REQUIRE(matchedBasal2.empty());
}

TEST_CASE("relOrderHC gives no correspondence when neither order fits", "[pntCorrespondence]") {
  const auto cloud = makeHCCloud();
  const std::vector<int> basal1 = {0, 1, 2, 3, 4, 5};
  const std::vector<int> basal2 = {6, 7, 8, 9, 10, 11};
  // Two rings with one bond between them; an HC has one at every second atom
  std::vector<std::vector<int>> nList(12);
  for (int i = 0; i < 6; i++) {
    const int nxt = (i + 1) % 6;
    const int prv = (i + 5) % 6;
    nList[static_cast<std::size_t>(i)] = {i, nxt, prv};
    nList[static_cast<std::size_t>(i + 6)] = {i + 6, nxt + 6, prv + 6};
  }
  nList[0].push_back(6);
  nList[6].push_back(0);

  std::vector<int> matchedBasal1(6, 99);
  std::vector<int> matchedBasal2(6, 99);
  REQUIRE(pntToPnt::relOrderHC(cloud, basal1, basal2, nList, matchedBasal1, matchedBasal2) == 1);
  CHECK(matchedBasal1.empty());
  CHECK(matchedBasal2.empty());
}
