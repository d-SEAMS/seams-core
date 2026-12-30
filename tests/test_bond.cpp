#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bond.hpp>
#include <cage.hpp>
#include <generic.hpp>
#include <hydrogen_owner.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <seams_input.hpp>

#include <array>
#include <cmath>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

// Helper: build a minimal cloud for bond tests
// 4 atoms forming a square in the xy-plane
static molSys::PointCloud<molSys::Point<double>, double> makeSquareCloud() {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10.0, 10.0, 10.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  double coords[4][3] = {
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};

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
  return cloud;
}

TEST_CASE("trimBonds removes exact duplicate bond pairs", "[bond]") {
  // Build a bonds list with duplicates
  std::vector<std::vector<int>> bonds = {
      {1, 2}, {3, 4}, {1, 2}, {5, 6}, {3, 4}};

  auto trimmed = bond::trimBonds(bonds);

  // Should have exactly 3 unique bonds
  REQUIRE(trimmed.size() == 3);

  // Verify each unique bond appears exactly once
  // After sorting, expect {1,2}, {3,4}, {5,6}
  std::sort(trimmed.begin(), trimmed.end());
  REQUIRE(trimmed[0] == std::vector<int>({1, 2}));
  REQUIRE(trimmed[1] == std::vector<int>({3, 4}));
  REQUIRE(trimmed[2] == std::vector<int>({5, 6}));
}

TEST_CASE("trimBonds on empty input returns empty", "[bond]") {
  std::vector<std::vector<int>> bonds;
  auto trimmed = bond::trimBonds(bonds);
  REQUIRE(trimmed.empty());
}

TEST_CASE("populateBonds generates bonds from neighbour list", "[bond]") {
  auto cloud = makeSquareCloud();
  // Build a neighbour list by index (not ID, since populateBonds expects
  // index-based)
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  auto bonds = bond::populateBonds(nList, cloud);

  // With cutoff 1.5, each atom should be bonded to its adjacent square
  // neighbours (distance 1.0). Diagonal distance is sqrt(2) ~ 1.414, also
  // within cutoff. So we expect 4 edge bonds + 2 diagonal bonds = 6 total
  // (after dedup by iatom < jatom condition in populateBonds)
  REQUIRE(bonds.size() > 0);

  // All bond entries should have exactly 2 elements
  for (const auto &b : bonds) {
    REQUIRE(b.size() == 2);
  }
}

TEST_CASE("getHbondDistanceOH computes periodic distance between two clouds",
          "[bond]") {
  // Build two minimal PointClouds: one "oxygen", one "hydrogen"
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {10.0, 10.0, 10.0};
  hCloud.box = {10.0, 10.0, 10.0};

  molSys::Point<double> oPoint;
  oPoint.x = 1.0;
  oPoint.y = 0.0;
  oPoint.z = 0.0;
  oCloud.pts.push_back(oPoint);

  molSys::Point<double> hPoint;
  hPoint.x = 2.0;
  hPoint.y = 0.0;
  hPoint.z = 0.0;
  hCloud.pts.push_back(hPoint);

  double dist = bond::getHbondDistanceOH(oCloud, hCloud, 0, 0);
  REQUIRE_THAT(dist, Catch::Matchers::WithinAbs(1.0, 1e-10));
}

TEST_CASE("getHbondDistanceOH respects periodic boundaries", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {10.0, 10.0, 10.0};
  hCloud.box = {10.0, 10.0, 10.0};

  molSys::Point<double> oPoint;
  oPoint.x = 0.5;
  oPoint.y = 0.0;
  oPoint.z = 0.0;
  oCloud.pts.push_back(oPoint);

  // Place H near the other edge of the box
  molSys::Point<double> hPoint;
  hPoint.x = 9.5;
  hPoint.y = 0.0;
  hPoint.z = 0.0;
  hCloud.pts.push_back(hPoint);

  double dist = bond::getHbondDistanceOH(oCloud, hCloud, 0, 0);
  // Periodic distance should be 1.0, not 9.0
  REQUIRE_THAT(dist, Catch::Matchers::WithinAbs(1.0, 1e-10));
}

TEST_CASE("getHbondDistanceOH uses dump H on a mixed image", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  oCloud.boxLow = {0.0, 0.0, 0.0};
  hCloud.box = oCloud.box;
  hCloud.boxLow = oCloud.boxLow;
  molSys::Point<double> oPoint;
  oPoint.x = 0.5;
  oPoint.y = 0.5;
  oPoint.z = 1.0;
  oCloud.pts.push_back(oPoint);
  molSys::Point<double> hPoint;
  hPoint.x = 1.0;
  hPoint.y = 8.0;
  hPoint.z = 1.0;
  hCloud.pts.push_back(hPoint);
  const double dist = bond::getHbondDistanceOH(oCloud, hCloud, 0, 0);
  const double expect =
      std::sqrt(4.5 * 4.5 + 1.160254037844386 * 1.160254037844386);
  REQUIRE_THAT(dist, Catch::Matchers::WithinAbs(expect, 1e-10));
}

static molSys::Point<double> makeAtom(int atomID, int molID, double x, double y,
                                      double z) {
  molSys::Point<double> p;
  p.atomID = atomID;
  p.molID = molID;
  p.type = 1;
  p.x = x;
  p.y = y;
  p.z = z;
  return p;
}

TEST_CASE("Boolean donations agree with the measured angle next to each cutoff", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oxygen, hydrogen;
  oxygen.box = {12.0, 12.0, 12.0};
  oxygen.boxLow = {0.0, 0.0, 0.0};
  oxygen.pts = {makeAtom(1, 1, 0.0, 0.0, 0.0), makeAtom(2, 2, 2.8, 0.0, 0.0)};
  oxygen.nop = 2;
  hydrogen.nop = 1;
  const auto oo = gen::relDist(oxygen, 0, 1);
  for (double angle : {0., 1.e-9, 1., 30., 60., 90., 120., 150., 179., 180.}) {
    CAPTURE(angle);
    const double radians = angle * (gen::pi / 180.);
    const auto h = makeAtom(3, 2, 1.8 * std::cos(radians), 1.8 * std::sin(radians), 0.);
    hydrogen.pts = {h};
    const auto oh = gen::relDistFromPoint(oxygen, 0, h.x, h.y, h.z);
    const double measured = gen::radDeg(gen::angle3(oo, oh));
    for (double limit : {std::nextafter(measured, -1.), measured,
                         std::nextafter(measured, 181.), 30., 120.}) {
      CAPTURE(limit);
      REQUIRE(bond::donatedHydrogenBond(oxygen, hydrogen, 0, 1, {0}, 2.42, limit) ==
              (measured <= limit));
    }
  }
}

TEST_CASE("a small rotation can cross a hydrogen-bond angle cutoff", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oxygen, hydrogen;
  oxygen.box = {12.0, 12.0, 12.0};
  oxygen.boxLow = {0.0, 0.0, 0.0};
  oxygen.pts = {makeAtom(1, 1, 0.0, 0.0, 0.0), makeAtom(2, 2, 2.8, 0.0, 0.0)};
  oxygen.nop = 2;
  hydrogen.pts = {makeAtom(3, 2, 1.8, 1.8e-9, 0.0)};
  hydrogen.nop = 1;
  REQUIRE_FALSE(bond::donatedHydrogenBond(oxygen, hydrogen, 0, 1, {0}, 2.42, 1e-8));
  REQUIRE(bond::donatedHydrogenBond(oxygen, hydrogen, 0, 1, {0}, 2.42, 1e-7));
  hydrogen.pts[0] = makeAtom(3, 2, 0.0, 0.0, 0.0);
  REQUIRE_FALSE(bond::donatedHydrogenBond(oxygen, hydrogen, 0, 1, {0}, 2.42, 30.0));
}

TEST_CASE("populateHbondsWithInputClouds accepts acceptor-first angle",
          "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {10.0, 10.0, 10.0};
  oCloud.boxLow = {0.0, 0.0, 0.0};
  hCloud.box = oCloud.box;
  hCloud.boxLow = oCloud.boxLow;
  oCloud.pts.push_back(makeAtom(1, 1, 0.0, 0.0, 0.0));
  oCloud.pts.push_back(makeAtom(2, 2, 2.8, 0.0, 0.0));
  oCloud.nop = 2;
  oCloud.idIndexMap[1] = 0;
  oCloud.idIndexMap[2] = 1;
  hCloud.pts.push_back(makeAtom(11, 1, 1.0, 0.0, 0.0));
  hCloud.pts.push_back(makeAtom(12, 1, -0.96, 0.76, 0.0));
  hCloud.pts.push_back(makeAtom(21, 2, 3.8, 0.0, 0.0));
  hCloud.pts.push_back(makeAtom(22, 2, 2.8, 0.96, 0.0));
  hCloud.nop = 4;
  const auto ooAccFirst = gen::relDist(oCloud, 1, 0);
  const auto ooDonFirst = gen::relDist(oCloud, 0, 1);
  std::vector<double> ooA = {ooAccFirst[0], ooAccFirst[1], ooAccFirst[2]};
  std::vector<double> ooD = {ooDonFirst[0], ooDonFirst[1], ooDonFirst[2]};
  std::vector<double> oh = {2.8 - 1.0, 0.0, 0.0};
  REQUIRE_THAT(gen::radDeg(gen::eigenVecAngle(ooA, oh)),
               Catch::Matchers::WithinAbs(0.0, 1e-8));
  REQUIRE_THAT(gen::radDeg(gen::eigenVecAngle(ooD, oh)),
               Catch::Matchers::WithinAbs(180.0, 1e-8));
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto net =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 2.42, 30.0);
  REQUIRE(net.size() == 2);
  REQUIRE(net[0].size() == 2);
  REQUIRE(net[1].size() == 2);
  REQUIRE(net[0][1] == 2);
  REQUIRE(net[1][1] == 1);
  const std::vector<int> donorHs = {0, 1, 2, 3};
  const auto donorNet = bond::populateHbondsFromDonors(oCloud, hCloud, nList,
                                                       donorHs, 2.42, 30.0);
  REQUIRE(donorNet == net);
}

TEST_CASE("populateHbondsWithInputClouds accepts a mixed-image dump-H bond",
          "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  oCloud.boxLow = {0.0, 0.0, 0.0};
  hCloud.box = oCloud.box;
  hCloud.boxLow = oCloud.boxLow;
  oCloud.pts.push_back(makeAtom(1, 1, 5.5, 6.360254037844386, 1.0));
  oCloud.pts.push_back(makeAtom(2, 2, 0.5, 0.5, 1.0));
  oCloud.nop = 2;
  oCloud.idIndexMap[1] = 0;
  oCloud.idIndexMap[2] = 1;
  hCloud.pts.push_back(makeAtom(11, 1, 0.5, 0.1, 1.0));
  hCloud.pts.push_back(makeAtom(12, 1, 6.5, 6.360254037844386, 1.0));
  hCloud.pts.push_back(makeAtom(21, 2, 0.5, 1.5, 1.0));
  hCloud.pts.push_back(makeAtom(22, 2, 1.5, 0.5, 1.0));
  hCloud.nop = 4;
  const auto oo = gen::relDist(oCloud, 1, 0);
  REQUIRE_THAT(oo[0], Catch::Matchers::WithinAbs(0.0, 1e-10));
  REQUIRE_THAT(oo[1], Catch::Matchers::WithinAbs(2.8, 1e-10));
  REQUIRE_THAT(oo[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(bond::getHbondDistanceOH(oCloud, hCloud, 1, 0),
               Catch::Matchers::WithinAbs(0.4, 1e-10));
  std::array<double, 3> span = {0.5 - 5.5, 0.5 - 6.360254037844386, 0.0};
  for (size_t k = 0; k < 3; k++) {
    span[k] -= oCloud.box[k] * std::round(span[k] / oCloud.box[k]);
  }
  std::vector<double> ooDump = {oo[0], oo[1], oo[2]};
  std::vector<double> ooSpan = {span[0], span[1], span[2]};
  std::vector<double> oh = {0.5 - 0.5, 0.5 - 0.1, 0.0};
  REQUIRE(gen::radDeg(gen::eigenVecAngle(ooDump, oh)) < 30.0);
  REQUIRE(gen::radDeg(gen::eigenVecAngle(ooSpan, oh)) > 30.0);
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto net =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 2.42, 30.0);
  REQUIRE(net[0].size() == 2);
  REQUIRE(net[1].size() == 2);
  REQUIRE(net[0][1] == 2);
  REQUIRE(net[1][1] == 1);
  const std::vector<int> donorHs = {0, 1, 2, 3};
  const auto donorNet = bond::populateHbondsFromDonors(oCloud, hCloud, nList,
                                                       donorHs, 2.42, 30.0);
  REQUIRE(donorNet == net);
  REQUIRE(bond::donatedHydrogenBond(oCloud, hCloud, 1, 0,
                                    std::vector<int>{0, 1}, 2.42, 30.0));
  REQUIRE_THAT(gen::periodicDist(oCloud, 0, 1),
               Catch::Matchers::WithinAbs(2.8, 1e-10));
}

TEST_CASE("populateBonds with cage iceType filters dummy atoms", "[bond]") {
  auto cloud = makeSquareCloud();
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  // All atoms classified as dummy -- bonds should still be created between them
  std::vector<cage::iceType> atomTypes(4, cage::iceType::dummy);
  auto bonds = bond::populateBonds(nList, cloud, atomTypes);

  // With bondsBetweenDummy=false (default), bonds between dummy atoms are
  // excluded So no bonds should be created
  REQUIRE(bonds.empty());
}

TEST_CASE("populateBonds with non-dummy iceType creates bonds", "[bond]") {
  auto cloud = makeSquareCloud();
  auto nList = nneigh::getNewNeighbourListByIndex(cloud, 1.5);

  // Mark all atoms as HC ice type
  std::vector<cage::iceType> atomTypes(4, cage::iceType::hc);
  auto bonds = bond::populateBonds(nList, cloud, atomTypes);

  REQUIRE(bonds.size() > 0);
  for (const auto &b : bonds) {
    REQUIRE(b.size() == 2);
  }
}

TEST_CASE("createBondsFromCages extracts bonds from cage rings", "[bond]") {
  // Minimal cage setup: a single HC cage has rings
  std::vector<std::vector<int>> rings = {{1, 2, 3, 4, 5, 6},
                                         {7, 8, 9, 10, 11, 12}};
  cage::Cage cage1;
  cage1.type = cage::cageType::HexC;
  cage1.rings = {0, 1}; // Indices into rings

  std::vector<cage::Cage> cageList = {cage1};
  int nRings = 0;

  auto bonds =
      bond::createBondsFromCages(rings, cageList, cage::cageType::HexC, nRings);

  REQUIRE(nRings == 2);
  REQUIRE(bonds.size() > 0);
}

TEST_CASE("populateHbonds detects hydrogen bonds from trajectory", "[bond]") {
  // exampleTraj stores oxygen as type 2 and hydrogen as type 1.
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  yCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, yCloud, 2);
  REQUIRE(yCloud.nop > 0);

  auto nList = nneigh::neighListO(3.5, yCloud, 2);

  auto hBonds =
      bond::populateHbonds("traj/exampleTraj.lammpstrj", yCloud, nList, 1, 1);

  REQUIRE(hBonds.size() == static_cast<size_t>(yCloud.nop));
  int bonded = 0;
  for (size_t i = 0; i < hBonds.size(); i++) {
    REQUIRE_FALSE(hBonds[i].empty());
    REQUIRE(hBonds[i][0] == yCloud.pts[i].atomID);
    if (hBonds[i].size() > 1) {
      bonded++;
    }
  }
  REQUIRE(bonded > 0);
}

TEST_CASE("populateHbondsWithInputClouds detects H-bonds from O+H clouds",
          "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud;
  oCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, oCloud, 2);
  REQUIRE(oCloud.nop > 0);

  molSys::PointCloud<molSys::Point<double>, double> hCloud;
  hCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, hCloud, 1);
  REQUIRE(hCloud.nop > 0);
  REQUIRE(hCloud.nop == 2 * oCloud.nop);

  auto nList = nneigh::neighListO(3.5, oCloud, 2);

  auto hBonds = bond::populateHbondsWithInputClouds(oCloud, hCloud, nList);

  REQUIRE(hBonds.size() == static_cast<size_t>(oCloud.nop));
  int bonded = 0;
  for (const auto &row : hBonds) {
    REQUIRE_FALSE(row.empty());
    if (row.size() > 1) {
      bonded++;
    }
  }
  REQUIRE(bonded > 0);
}

TEST_CASE("H-bond thresholds are configurable", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud;
  oCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, oCloud, 2);
  molSys::PointCloud<molSys::Point<double>, double> hCloud;
  hCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, hCloud, 1);
  auto nList = nneigh::neighListO(3.5, oCloud, 2);

  auto countEdges = [](const std::vector<std::vector<int>> &net) {
    size_t edges = 0;
    for (const auto &row : net) {
      edges += row.size() - 1;
    }
    return edges;
  };

  // Defaults reproduce the water criterion
  const auto waterNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList);
  const auto explicitNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 2.42, 30.0);
  REQUIRE(countEdges(waterNet) == countEdges(explicitNet));
  REQUIRE(countEdges(waterNet) > 0);

  // A distance cutoff below any O-H separation removes every bond
  const auto noneNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 0.1, 30.0);
  REQUIRE(countEdges(noneNet) == 0);

  // A zero-degree angle cutoff also removes every bond
  const auto noAngleNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 2.42, 0.0);
  REQUIRE(countEdges(noAngleNet) == 0);

  // Looser thresholds can only add bonds
  const auto looseNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 3.0, 45.0);
  REQUIRE(countEdges(looseNet) >= countEdges(waterNet));
}

TEST_CASE("three-H imidazolium-like donor set forms a bond that two-H water "
          "list drops",
          "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> yCloud;
  yCloud.box = {20.0, 20.0, 20.0};
  yCloud.boxLow = {0.0, 0.0, 0.0};
  yCloud.currentFrame = 1;

  molSys::Point<double> donor;
  donor.type = 2;
  donor.atomID = 1;
  donor.molID = 1;
  donor.x = 0.0;
  donor.y = 0.0;
  donor.z = 0.0;

  molSys::Point<double> acceptor;
  acceptor.type = 2;
  acceptor.atomID = 2;
  acceptor.molID = 2;
  acceptor.x = 2.8;
  acceptor.y = 0.0;
  acceptor.z = 0.0;

  yCloud.pts.push_back(donor);
  yCloud.pts.push_back(acceptor);
  yCloud.nop = 2;
  yCloud.idIndexMap[1] = 0;
  yCloud.idIndexMap[2] = 1;

  molSys::PointCloud<molSys::Point<double>, double> hCloud;
  hCloud.box = yCloud.box;
  hCloud.boxLow = yCloud.boxLow;
  hCloud.currentFrame = 1;

  // First two H (hAtomMolList) point away from the acceptor. The third is
  // the imidazolium-like ring hydrogen that actually donates.
  const double hxyz[3][3] = {{-0.96, 0.0, 0.0}, {0.0, 0.96, 0.0}, {0.96, 0.0, 0.0}};
  for (int i = 0; i < 3; i++) {
    molSys::Point<double> h;
    h.type = 1;
    h.atomID = 10 + i;
    h.molID = 1;
    h.x = hxyz[i][0];
    h.y = hxyz[i][1];
    h.z = hxyz[i][2];
    hCloud.pts.push_back(h);
    hCloud.idIndexMap[h.atomID] = i;
  }
  hCloud.nop = 3;

  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};

  auto waterNet = bond::populateHbondsWithInputClouds(yCloud, hCloud, nList);
  REQUIRE(waterNet.size() == 2);
  REQUIRE(waterNet[0].size() == 1);
  REQUIRE(waterNet[1].size() == 1);

  const std::vector<int> twoH = {0, 1};
  auto twoHNet =
      bond::populateHbondsFromDonors(yCloud, hCloud, nList, twoH);
  REQUIRE(twoHNet == waterNet);

  const std::vector<int> threeH = {0, 1, 2};
  auto threeHNet =
      bond::populateHbondsFromDonors(yCloud, hCloud, nList, threeH);
  REQUIRE(threeHNet[0].size() == 2);
  REQUIRE(threeHNet[0][1] == 2);
  REQUIRE(threeHNet[1].size() == 2);
  REQUIRE(threeHNet[1][1] == 1);
  REQUIRE(bond::donatedHydrogenBond(yCloud, hCloud, 1, 0, threeH));
  REQUIRE_FALSE(bond::donatedHydrogenBond(yCloud, hCloud, 1, 0, twoH));
}

TEST_CASE("water donorHs from hAtomMolList matches populateHbondsWithInputClouds",
          "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud;
  oCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, oCloud, 2);
  REQUIRE(oCloud.nop > 0);

  molSys::PointCloud<molSys::Point<double>, double> hCloud;
  hCloud = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, hCloud, 1);
  REQUIRE(hCloud.nop == 2 * oCloud.nop);

  auto nList = nneigh::neighListO(3.5, oCloud, 2);
  auto molList = molSys::hAtomMolList(hCloud, oCloud);
  std::vector<int> donorHs;
  for (const auto &row : molList) {
    for (size_t k = 1; k < row.size(); k++) {
      donorHs.push_back(row[k]);
    }
  }
  REQUIRE_FALSE(donorHs.empty());

  auto waterNet = bond::populateHbondsWithInputClouds(oCloud, hCloud, nList);
  auto donorNet =
      bond::populateHbondsFromDonors(oCloud, hCloud, nList, donorHs);
  REQUIRE(donorNet == waterNet);
}

TEST_CASE("populateHbondsFromDonors ignores a far third donor H", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> oCloud, hCloud;
  oCloud.box = {10.0, 10.0, 10.0};
  oCloud.boxLow = {0.0, 0.0, 0.0};
  hCloud.box = oCloud.box;
  hCloud.boxLow = oCloud.boxLow;
  oCloud.pts.push_back(makeAtom(1, 1, 0.0, 0.0, 0.0));
  oCloud.pts.push_back(makeAtom(2, 2, 2.8, 0.0, 0.0));
  oCloud.nop = 2;
  oCloud.idIndexMap[1] = 0;
  oCloud.idIndexMap[2] = 1;
  hCloud.pts.push_back(makeAtom(11, 1, 1.0, 0.0, 0.0));
  hCloud.pts.push_back(makeAtom(12, 1, -0.96, 0.76, 0.0));
  hCloud.pts.push_back(makeAtom(21, 2, 3.8, 0.0, 0.0));
  hCloud.pts.push_back(makeAtom(22, 2, 2.8, 0.96, 0.0));
  hCloud.pts.push_back(makeAtom(13, 1, 8.0, 8.0, 8.0));
  hCloud.nop = 5;
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto waterNet =
      bond::populateHbondsWithInputClouds(oCloud, hCloud, nList, 2.42, 30.0);
  REQUIRE(waterNet[0].size() == 2);
  REQUIRE(waterNet[1].size() == 2);
  REQUIRE(waterNet[0][1] == 2);
  REQUIRE(waterNet[1][1] == 1);
  const std::vector<int> twoH = {0, 1, 2, 3};
  const auto twoHNet =
      bond::populateHbondsFromDonors(oCloud, hCloud, nList, twoH, 2.42, 30.0);
  REQUIRE(twoHNet == waterNet);
  const std::vector<int> threeH = {0, 1, 4, 2, 3};
  const auto threeHNet =
      bond::populateHbondsFromDonors(oCloud, hCloud, nList, threeH, 2.42, 30.0);
  REQUIRE(threeHNet == waterNet);
  REQUIRE_FALSE(bond::donatedHydrogenBond(oCloud, hCloud, 1, 0,
                                          std::vector<int>{4}, 2.42, 30.0));
}

TEST_CASE("createBondsFromCages with no matching cage type returns empty",
          "[bond]") {
  std::vector<std::vector<int>> rings = {{1, 2, 3, 4, 5, 6}};
  cage::Cage cage1;
  cage1.type = cage::cageType::DoubleDiaC;
  cage1.rings = {0};

  std::vector<cage::Cage> cageList = {cage1};
  int nRings = 0;

  auto bonds =
      bond::createBondsFromCages(rings, cageList, cage::cageType::HexC, nRings);

  REQUIRE(nRings == 0);
}

TEST_CASE("createBondsFromCages with no rings returns empty", "[bond]") {
  std::vector<std::vector<int>> rings;
  std::vector<cage::Cage> cageList;
  int nRings = 7;
  auto bonds =
      bond::createBondsFromCages(rings, cageList, cage::cageType::HexC, nRings);
  REQUIRE(bonds.empty());
}

namespace {

struct HeavyAtom {
  int type;
  int mol;
  double x, y, z;
};

struct HydrogenAtom {
  int mol;
  double x, y, z;
};

molSys::PointCloud<molSys::Point<double>, double>
combinedCloud(const std::vector<double> &box, const std::vector<HeavyAtom> &heavy,
              const std::vector<HydrogenAtom> &hydrogen, int hydrogenType) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = box;
  cloud.boxLow = {0.0, 0.0, 0.0};
  int id = 1;
  for (const auto &atom : heavy) {
    auto point = makeAtom(id, atom.mol, atom.x, atom.y, atom.z);
    point.type = atom.type;
    cloud.idIndexMap[id] = static_cast<int>(cloud.pts.size());
    cloud.pts.push_back(point);
    id += 1;
  }
  for (const auto &atom : hydrogen) {
    auto point = makeAtom(id, atom.mol, atom.x, atom.y, atom.z);
    point.type = hydrogenType;
    cloud.idIndexMap[id] = static_cast<int>(cloud.pts.size());
    cloud.pts.push_back(point);
    id += 1;
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  return cloud;
}

std::array<double, 3> analyticTriclinic(double xi, double yi, double zi, double xj, double yj,
                                        double zj) {
  const double lx = 10.0;
  const double ly = 8.660254037844386;
  const double lz = 10.0;
  const double xy = 5.0;
  const double sz_i = zi / lz;
  const double sy_i = yi / ly;
  const double sx_i = (xi - xy * sy_i) / lx;
  const double sz_j = zj / lz;
  const double sy_j = yj / ly;
  const double sx_j = (xj - xy * sy_j) / lx;
  double dsx = sx_i - sx_j;
  double dsy = sy_i - sy_j;
  double dsz = sz_i - sz_j;
  dsx -= std::round(dsx);
  dsy -= std::round(dsy);
  dsz -= std::round(dsz);
  return {lx * dsx + xy * dsy, ly * dsy, lz * dsz};
}

double analyticAngle(const std::array<double, 3> &a, const std::array<double, 3> &b) {
  const double dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const double na = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
  const double nb = std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
  double cos = dot / (na * nb);
  if (cos > 1.0) {
    cos = 1.0;
  }
  if (cos < -1.0) {
    cos = -1.0;
  }
  return std::acos(cos) * 180.0 / 3.14159265358979323846;
}

std::set<std::pair<int, int>> undirectedIds(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<bond::DirectedHydrogenBond> &edges) {
  std::set<std::pair<int, int>> pairs;
  for (const auto &edge : edges) {
    int left = cloud.pts[static_cast<std::size_t>(edge.donor)].atomID;
    int right = cloud.pts[static_cast<std::size_t>(edge.acceptor)].atomID;
    if (left > right) {
      std::swap(left, right);
    }
    pairs.insert({left, right});
  }
  return pairs;
}

std::set<std::pair<int, int>> undirectedNet(const std::vector<std::vector<int>> &net) {
  std::set<std::pair<int, int>> pairs;
  for (const auto &row : net) {
    if (row.empty()) {
      continue;
    }
    for (std::size_t k = 1; k < row.size(); ++k) {
      int left = row[0];
      int right = row[k];
      if (left > right) {
        std::swap(left, right);
      }
      pairs.insert({left, right});
    }
  }
  return pairs;
}

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// The atoms of one type as a cloud of their own.
Cloud ofType(const Cloud &frame, int type) {
  Cloud part;
  molSys::copyCell(frame, part);
  for (const auto &point : frame.pts) {
    if (point.type != type) continue;
    part.idIndexMap[point.atomID] = part.nop;
    part.pts.push_back(point);
    part.nop += 1;
  }
  return part;
}

// The frame without its molecules. A reader then gives every atom its own ID as
// the molecule number, a caller may give 0.
Cloud withoutMolecules(Cloud frame, bool zeros) {
  for (auto &point : frame.pts) {
    point.molID = zeros ? 0 : point.atomID;
  }
  return frame;
}

} // namespace

TEST_CASE("directed hydrogen bonds keep the acceptor-first linear geometry", "[bond]") {
  const auto cloud = combinedCloud({20.0, 20.0, 20.0},
                                   {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.8, 0.0, 0.0}},
                                   {{1, 1.0, 0.0, 0.0}}, 2);
  const std::array<double, 3> oo = {2.8, 0.0, 0.0};
  const std::array<double, 3> oh = {1.8, 0.0, 0.0};
  REQUIRE_THAT(analyticAngle(oo, oh), Catch::Matchers::WithinAbs(0.0, 1e-12));
  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
  REQUIRE(edges.size() == 1);
  REQUIRE(edges[0].donor == 0);
  REQUIRE(edges[0].hydrogen == 2);
  REQUIRE(edges[0].acceptor == 1);
  REQUIRE_THAT(edges[0].d_DA, Catch::Matchers::WithinAbs(2.8, 1e-12));
  REQUIRE_THAT(edges[0].d_AH, Catch::Matchers::WithinAbs(1.8, 1e-12));
  REQUIRE_THAT(edges[0].angle, Catch::Matchers::WithinAbs(0.0, 1e-8));
}

TEST_CASE("directed hydrogen bonds follow the triclinic minimum image", "[bond]") {
  const double ly = 8.660254037844386;
  const auto cloud = combinedCloud(
      {15.0, ly, 10.0, 5.0, 0.0, 0.0},
      {{1, 1, 5.5, 6.360254037844386, 1.0}, {1, 2, 0.5, 0.5, 1.0}},
      {{1, 0.5, 0.1, 1.0}}, 2);
  const auto oo = analyticTriclinic(0.5, 0.5, 1.0, 5.5, 6.360254037844386, 1.0);
  const auto oh = analyticTriclinic(0.5, 0.5, 1.0, 0.5, 0.1, 1.0);
  REQUIRE_THAT(oo[0], Catch::Matchers::WithinAbs(0.0, 1e-10));
  REQUIRE_THAT(oo[1], Catch::Matchers::WithinAbs(2.8, 1e-10));
  REQUIRE_THAT(oo[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(std::sqrt(oh[0] * oh[0] + oh[1] * oh[1] + oh[2] * oh[2]),
               Catch::Matchers::WithinAbs(0.4, 1e-10));
  const double expectAngle = analyticAngle(oo, oh);
  REQUIRE(expectAngle < 30.0);
  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
  REQUIRE(edges.size() == 1);
  REQUIRE(edges[0].donor == 0);
  REQUIRE(edges[0].acceptor == 1);
  REQUIRE(edges[0].hydrogen == 2);
  REQUIRE_THAT(edges[0].d_DA, Catch::Matchers::WithinAbs(2.8, 1e-10));
  REQUIRE_THAT(edges[0].d_AH, Catch::Matchers::WithinAbs(0.4, 1e-10));
  REQUIRE_THAT(edges[0].angle, Catch::Matchers::WithinAbs(expectAngle, 1e-8));
}

TEST_CASE("directed hydrogen bonds separate water and framework acceptors", "[bond]") {
  const std::vector<HeavyAtom> heavy = {
      {8, 1, 5.0, 5.0, 5.0},
      {8, 2, 5.0, 7.8, 5.0},
      {10, 50, 7.8, 5.0, 5.0},
      {11, 70, 5.0, 5.0, 7.8},
  };
  const std::vector<HydrogenAtom> hydrogen = {
      {1, 6.0, 5.0, 5.0},
      {1, 5.0, 6.0, 5.0},
      {2, 5.0, 6.8, 5.0},
      {70, 5.0, 5.0, 6.8},
  };
  const auto cloud = combinedCloud({30.0, 30.0, 30.0}, heavy, hydrogen, 2);
  const auto water = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {8}, {8}, 2, true);
  REQUIRE(water.size() == 2);
  REQUIRE(water[0].donor == 0);
  REQUIRE(water[0].hydrogen == 5);
  REQUIRE(water[0].acceptor == 1);
  REQUIRE(water[1].donor == 1);
  REQUIRE(water[1].hydrogen == 6);
  REQUIRE(water[1].acceptor == 0);
  const auto carbonyl = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {8}, {10}, 2, true);
  REQUIRE(carbonyl.size() == 1);
  REQUIRE(carbonyl[0].donor == 0);
  REQUIRE(carbonyl[0].hydrogen == 4);
  REQUIRE(carbonyl[0].acceptor == 2);
  REQUIRE_THAT(carbonyl[0].d_DA, Catch::Matchers::WithinAbs(2.8, 1e-12));
  REQUIRE_THAT(carbonyl[0].d_AH, Catch::Matchers::WithinAbs(1.8, 1e-12));
  REQUIRE_THAT(carbonyl[0].angle, Catch::Matchers::WithinAbs(0.0, 1e-8));
  const auto amine = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {11}, {8}, 2, true);
  REQUIRE(amine.size() == 1);
  REQUIRE(amine[0].donor == 3);
  REQUIRE(amine[0].hydrogen == 7);
  REQUIRE(amine[0].acceptor == 0);
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {10}, {8}, 2, true).empty());
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {}, {8}, 2, true).empty());
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {8}, {99}, 2, true).empty());
}

TEST_CASE("directed hydrogen bonds reject the negative geometric controls", "[bond]") {
  const auto right = combinedCloud({20.0, 20.0, 20.0},
                                   {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.5, 0.0, 0.0}},
                                   {{1, 2.5, 0.8, 0.0}}, 2);
  const std::array<double, 3> oo = {2.5, 0.0, 0.0};
  const std::array<double, 3> oh = {0.0, -0.8, 0.0};
  REQUIRE_THAT(analyticAngle(oo, oh), Catch::Matchers::WithinAbs(90.0, 1e-8));
  REQUIRE(bond::directedHydrogenBonds(right, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());

  const double c30 = std::cos(30.0 * 3.14159265358979323846 / 180.0);
  const double s30 = std::sin(30.0 * 3.14159265358979323846 / 180.0);
  const double hx = 2.5 - 1.5 * c30;
  const double hy = 0.0 - 1.5 * s30;
  const auto on30 = combinedCloud({20.0, 20.0, 20.0},
                                  {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.5, 0.0, 0.0}},
                                  {{1, hx, hy, 0.0}}, 2);
  const std::array<double, 3> oo30 = {2.5, 0.0, 0.0};
  const std::array<double, 3> oh30 = {1.5 * c30, 1.5 * s30, 0.0};
  REQUIRE_THAT(analyticAngle(oo30, oh30), Catch::Matchers::WithinAbs(30.0, 1e-8));
  const auto kept = bond::directedHydrogenBonds(on30, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
  REQUIRE(kept.size() == 1);
  REQUIRE_THAT(kept[0].angle, Catch::Matchers::WithinAbs(analyticAngle(oo30, oh30), 1e-8));

  const double c301 = std::cos(30.1 * 3.14159265358979323846 / 180.0);
  const double s301 = std::sin(30.1 * 3.14159265358979323846 / 180.0);
  const auto over = combinedCloud({20.0, 20.0, 20.0},
                                  {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.5, 0.0, 0.0}},
                                  {{1, 2.5 - 1.5 * c301, 0.0 - 1.5 * s301, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(over, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());

  const auto exactDist = combinedCloud({20.0, 20.0, 20.0},
                                       {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 3.0, 0.0, 0.0}},
                                       {{1, 3.0 - 2.42, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(exactDist, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());
  const auto underDist = combinedCloud({20.0, 20.0, 20.0},
                                       {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 3.0, 0.0, 0.0}},
                                       {{1, 3.0 - 2.419, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(underDist, 3.5, 2.42, 30.0, {1}, {1}, 2, true).size() == 1);

  const auto onPair = combinedCloud({20.0, 20.0, 20.0},
                                    {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 3.5, 0.0, 0.0}},
                                    {{1, 2.0, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(onPair, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());
  const auto insidePair = combinedCloud({20.0, 20.0, 20.0},
                                        {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 3.499, 0.0, 0.0}},
                                        {{1, 2.0, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(insidePair, 3.5, 2.42, 30.0, {1}, {1}, 2, true).size() == 1);

  const auto same = combinedCloud({20.0, 20.0, 20.0},
                                  {{1, 7, 0.0, 0.0, 0.0}, {1, 7, 2.8, 0.0, 0.0}},
                                  {{7, 1.0, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(same, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());
  REQUIRE(bond::directedHydrogenBonds(same, 3.5, 2.42, 30.0, {1}, {1}, 2, false).size() == 1);
}

TEST_CASE("a cloud without a cell has no directed hydrogen bond", "[bond]") {
  const auto cloud = combinedCloud({}, {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.8, 0.0, 0.0}},
                                   {{1, 1.0, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());
}

TEST_CASE("a one-hydrogen donor is directed and absent from the two-H list", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> heavy;
  molSys::PointCloud<molSys::Point<double>, double> hydro;
  heavy.box = {20.0, 20.0, 20.0};
  heavy.boxLow = {0.0, 0.0, 0.0};
  hydro.box = heavy.box;
  hydro.boxLow = heavy.boxLow;
  heavy.pts.push_back(makeAtom(1, 4, 0.0, 0.0, 0.0));
  heavy.pts.push_back(makeAtom(2, 5, 2.8, 0.0, 0.0));
  heavy.pts[0].type = 11;
  heavy.pts[1].type = 8;
  heavy.nop = 2;
  heavy.idIndexMap[1] = 0;
  heavy.idIndexMap[2] = 1;
  hydro.pts.push_back(makeAtom(11, 4, 1.0, 0.0, 0.0));
  hydro.nop = 1;
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto net = bond::populateHbondsWithInputClouds(heavy, hydro, nList, 2.42, 30.0);
  REQUIRE(net[0].size() == 1);
  REQUIRE(net[1].size() == 1);
  auto pointN = heavy.pts[0];
  auto pointO = heavy.pts[1];
  auto pointH = hydro.pts[0];
  pointH.type = 2;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = heavy.box;
  cloud.boxLow = heavy.boxLow;
  cloud.pts = {pointN, pointO, pointH};
  cloud.nop = 3;
  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {11}, {8}, 2, true);
  REQUIRE(edges.size() == 1);
  REQUIRE(edges[0].donor == 0);
  REQUIRE(edges[0].hydrogen == 2);
  REQUIRE(edges[0].acceptor == 1);
}

TEST_CASE("nearest heavy atom owns hydrogen before donor filtering", "[bond]") {
  const auto cloud = combinedCloud(
      {20.0, 20.0, 20.0},
      {{10, 100, 0.0, 1.5, 0.0},
       {11, 100, 1.0, 0.0, 0.0},
       {6, 100, 3.29, 0.0, 0.0},
       {8, 200, 2.9, 0.0, 0.0}},
      {{100, 1.9, 0.0, 0.0}, {100, 2.2, 0.0, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {10}, {8}, 2, true).empty());
  const auto fromN =
      bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {11}, {8}, 2, true);
  REQUIRE(fromN.size() == 1);
  REQUIRE(fromN[0].donor == 1);
  REQUIRE(fromN[0].hydrogen == 4);
  REQUIRE(fromN[0].acceptor == 3);
}

TEST_CASE("a charge site takes no hydrogen from its oxygen", "[bond]") {
  // Type 3 is the massless site of a four-site water, 0.1546 from the oxygen and
  // nearer to both hydrogens than the oxygen. In the second cloud it is a charge
  // on a spring, 0.1 from the hydrogen that donates.
  const std::vector<HydrogenAtom> hydrogens = {{1, 0.9572, 0.0, 0.0},
                                               {1, -0.24, 0.9266, 0.0},
                                               {2, 3.3859, 0.7569, 0.0},
                                               {2, 3.3859, -0.7569, 0.0}};
  const auto besideOxygen = combinedCloud({20.0, 20.0, 20.0},
                                          {{1, 1, 0.0, 0.0, 0.0},
                                           {3, 1, 0.0946, 0.1223, 0.0},
                                           {1, 2, 2.8, 0.0, 0.0},
                                           {3, 2, 2.9546, 0.0, 0.0}},
                                          hydrogens, 2);
  const auto besideHydrogen = combinedCloud({20.0, 20.0, 20.0},
                                            {{1, 1, 0.0, 0.0, 0.0},
                                             {3, 1, 1.0572, 0.0, 0.0},
                                             {1, 2, 2.8, 0.0, 0.0}},
                                            hydrogens, 2);
  for (const auto &cloud : {besideOxygen, besideHydrogen, withoutMolecules(besideOxygen, true),
                            withoutMolecules(besideHydrogen, false)}) {
    const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
    REQUIRE(edges.size() == 1);
    REQUIRE(edges[0].donor == 0);
    REQUIRE(edges[0].acceptor == 2);
    REQUIRE(cloud.pts[static_cast<std::size_t>(edges[0].hydrogen)].x == 0.9572);
  }
}

TEST_CASE("the hydrogen of a C-H group is not given to an oxygen beside it", "[bond]") {
  // 1.06 from the carbon, 1.82 from the oxygen of the same molecule.
  const auto cloud = combinedCloud(
      {20.0, 20.0, 20.0},
      {{1, 1, 0.0, 0.0, 0.0}, {6, 1, 1.0, 1.0, 0.0}, {1, 2, 3.2, 0.0, 0.0}},
      {{1, 1.8, 0.3, 0.0}}, 2);
  REQUIRE(bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true).empty());
  const auto fromCarbon =
      bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {6}, {1}, 2, true);
  REQUIRE(fromCarbon.size() == 1);
  REQUIRE(fromCarbon[0].donor == 1);
  REQUIRE(fromCarbon[0].acceptor == 2);
}

TEST_CASE("the nearest donor holds a hydrogen unless another atom is bonded to it", "[bond]") {
  // Atoms of type 1 may donate. The hydrogen lies at x and is the last atom.
  const auto owner = [](const std::vector<HeavyAtom> &atoms, double x) {
    const auto cloud = combinedCloud({20.0, 20.0, 20.0}, atoms, {{1, x, 0.0, 0.0}}, 2);
    std::vector<int> near;
    std::vector<char> donor(cloud.pts.size(), 0);
    for (std::size_t i = 0; i < atoms.size(); ++i) {
      near.push_back(static_cast<int>(i));
      donor[i] = atoms[i].type == 1 ? 1 : 0;
    }
    return bond::hydrogenOwner(gen::makeFracBox(cloud), cloud, static_cast<int>(atoms.size()),
                               near, donor, 2.42);
  };
  CHECK(owner({{1, 1, 0.0, 0.0, 0.0}, {1, 1, 1.5, 0.0, 0.0}}, 0.9) == 1);
  CHECK(owner({{1, 1, 0.0, 0.0, 0.0}, {1, 1, 2.0, 0.0, 0.0}}, 1.0) == 0);
  CHECK(owner({{1, 1, 0.0, 0.0, 0.0}, {6, 1, 2.0, 0.0, 0.0}}, 1.0) == 0);
  CHECK(owner({{6, 1, 0.0, 0.0, 0.0}, {1, 1, 2.0, 0.0, 0.0}}, 1.0) == -1);
  CHECK(owner({{6, 1, 0.0, 0.0, 0.0}}, 1.0) == -1);
  // A donor 5 away is no bond partner, so the carbon at 1.09 is no site.
  CHECK(owner({{1, 1, 0.0, 0.0, 0.0}, {6, 1, 6.09, 0.0, 0.0}}, 5.0) == -1);
}

TEST_CASE("a frame without molecules has the bonds of the frame with them", "[bond]") {
  // The oxygens of the trajectory are of type 2 and its hydrogens of type 1.
  Cloud labelled;
  labelled = sinp::readLammpsTrj("traj/exampleTraj.lammpstrj", 1, labelled);
  const auto counted = [](Cloud heavy, Cloud hydrogens,
                          const std::vector<std::vector<int>> &rows) {
    return undirectedNet(bond::populateHbondsWithInputClouds(heavy, hydrogens, rows));
  };
  const auto expected = counted(ofType(labelled, 2), ofType(labelled, 1),
                                nneigh::neighListO(3.5, ofType(labelled, 2), 2));
  REQUIRE(expected.size() == 460);
  for (const bool zeros : {false, true}) {
    const auto frame = withoutMolecules(labelled, zeros);
    auto oxygens = ofType(frame, 2);
    auto hydrogens = ofType(frame, 1);
    const auto rows = nneigh::neighListO(3.5, oxygens, 2);
    CHECK(counted(oxygens, hydrogens, rows) == expected);
    CHECK(counted(oxygens, hydrogens, nneigh::halfNeighList(3.5, oxygens, 2)) == expected);
    CHECK(counted(frame, hydrogens, nneigh::neighListO(3.5, frame, 2)) == expected);
    std::vector<int> every(hydrogens.pts.size());
    std::iota(every.begin(), every.end(), 0);
    CHECK(undirectedNet(bond::populateHbondsFromDonors(oxygens, hydrogens, rows, every)) ==
          expected);
    CHECK(undirectedIds(frame, bond::directedHydrogenBonds(frame, 3.5, 2.42, 30.0, {2}, {2}, 1,
                                                           true)) == expected);
  }
}

TEST_CASE("a hydrogen without a molecule belongs to the atom it is bonded to", "[bond]") {
  const auto donors = [](const std::vector<HeavyAtom> &heavy,
                         const std::vector<HydrogenAtom> &hydrogen, int donorType) {
    std::vector<int> found;
    for (const auto &edge :
         bond::directedHydrogenBonds(combinedCloud({20.0, 20.0, 20.0}, heavy, hydrogen, 2), 3.5,
                                     2.42, 30.0, {donorType}, {1}, 2, true)) {
      found.push_back(edge.donor);
    }
    return found;
  };
  const std::vector<int> none;
  CHECK(donors({{1, 0, 0.0, 0.0, 0.0}, {1, 0, 2.8, 0.0, 0.0}}, {{0, 1.0, 0.0, 0.0}}, 1) ==
        std::vector<int>{0});
  // Two oxygens that name one molecule have no bond with each other.
  CHECK(donors({{1, 7, 0.0, 0.0, 0.0}, {1, 7, 2.8, 0.0, 0.0}}, {{0, 1.0, 0.0, 0.0}}, 1) == none);
  // 1.06 from a carbon and 1.5 from an oxygen.
  const std::vector<HeavyAtom> carbon = {
      {1, 0, 0.0, 0.0, 0.0}, {6, 0, 1.5, 1.06, 0.0}, {1, 0, 3.4, 0.0, 0.0}};
  CHECK(donors(carbon, {{0, 1.5, 0.0, 0.0}}, 1) == none);
  CHECK(donors(carbon, {{0, 1.5, 0.0, 0.0}}, 6) == std::vector<int>{1});
  // No atom of the cloud is as near as a bonded one.
  CHECK(donors({{1, 0, 0.0, 0.0, 0.0}, {1, 0, 3.45, 0.0, 0.0}}, {{0, 1.725, 0.0, 0.0}}, 1) ==
        none);
}

TEST_CASE("clouds with IDs of their own share no molecule by them", "[bond]") {
  // Both clouds begin with the ID 1, and every atom has its own ID as molecule.
  auto oxygens = ofType(combinedCloud({20.0, 20.0, 20.0},
                                      {{1, 1, 0.0, 0.0, 0.0}, {1, 2, 2.8, 0.0, 0.0}}, {}, 2),
                        1);
  auto hydrogens = ofType(combinedCloud({20.0, 20.0, 20.0}, {},
                                        {{1, 0.96, 0.0, 0.0},
                                         {2, -0.24, 0.93, 0.0},
                                         {3, 3.4, 0.76, 0.0},
                                         {4, 3.4, -0.76, 0.0}},
                                        2),
                          2);
  const auto net = bond::populateHbondsWithInputClouds(oxygens, hydrogens, {{1, 2}, {2, 1}});
  CHECK(net == std::vector<std::vector<int>>{{1, 2}, {2, 1}});
}

TEST_CASE("only a frame that names no molecule is numbered by its places", "[bond]") {
  // An oxygen and a carbon with a hydrogen each, and a hydrogen alone.
  const std::vector<double> box = {20.0, 20.0, 20.0};
  const std::vector<HeavyAtom> heavy = {{1, 0, 5.0, 5.0, 5.0}, {6, 0, 10.0, 10.0, 10.0}};
  const std::vector<HydrogenAtom> hydrogen = {
      {0, 5.96, 5.0, 5.0}, {0, 10.0, 11.09, 10.0}, {0, 15.0, 15.0, 15.0}};
  const auto cloud = combinedCloud(box, heavy, hydrogen, 2);
  const auto ofOxygen = bond::moleculesByPlace(cloud, 1, 2);
  REQUIRE(ofOxygen.size() == 5);
  CHECK(ofOxygen[0] == 1);
  CHECK(ofOxygen[2] == 1);
  CHECK(std::set<int>(ofOxygen.begin(), ofOxygen.end()).size() == 4);
  const auto ofBoth = bond::moleculesByPlace(cloud, 0, 2);
  REQUIRE(ofBoth.size() == 5);
  CHECK(ofBoth[1] == 2);
  CHECK(ofBoth[3] == 2);
  CHECK(std::set<int>(ofBoth.begin(), ofBoth.end()).size() == 3);

  const auto frame = bond::hydrogenFrame(cloud, 0, 2);
  CHECK(frame.oxygenAt == std::vector<int>{0, 1});
  CHECK(frame.hydrogenAt == std::vector<int>{2, 3, 4});
  CHECK(frame.oxygens.pts[1].type == 1);
  CHECK(frame.oxygens.idIndexMap.at(2) == 1);
  CHECK(frame.oxygens.pts[1].molID == 2);
  CHECK(frame.hydrogens.pts[1].molID == 2);

  CHECK(bond::moleculesByPlace(combinedCloud(box, heavy, {}, 2), 1, 2).empty());
  CHECK(bond::moleculesByPlace(combinedCloud({}, heavy, hydrogen, 2), 1, 2).empty());
  // The first hydrogen has the ID 3 and is in molecule 1.
  auto named = hydrogen;
  named[0].mol = 1;
  CHECK(bond::moleculesByPlace(combinedCloud(box, heavy, named, 2), 1, 2).empty());
  // Hydrogen fluoride whose molecules have the IDs of the hydrogens.
  const auto fluoride = combinedCloud(box, {{1, 3, 5.0, 5.0, 5.0}, {1, 4, 10.0, 10.0, 10.0}},
                                      {{3, 5.92, 5.0, 5.0}, {4, 10.0, 10.92, 10.0}}, 2);
  CHECK(bond::moleculesByPlace(fluoride, 1, 2).empty());
}

TEST_CASE("symmetrised directed pairs match the two-H water list", "[bond]") {
  molSys::PointCloud<molSys::Point<double>, double> heavy;
  molSys::PointCloud<molSys::Point<double>, double> hydro;
  heavy.box = {20.0, 20.0, 20.0};
  heavy.boxLow = {0.0, 0.0, 0.0};
  hydro.box = heavy.box;
  hydro.boxLow = heavy.boxLow;
  heavy.pts.push_back(makeAtom(1, 1, 0.0, 0.0, 0.0));
  heavy.pts.push_back(makeAtom(2, 2, 2.8, 0.0, 0.0));
  heavy.nop = 2;
  heavy.idIndexMap[1] = 0;
  heavy.idIndexMap[2] = 1;
  hydro.pts.push_back(makeAtom(11, 1, 1.0, 0.0, 0.0));
  hydro.pts.push_back(makeAtom(12, 1, -0.96, 0.76, 0.0));
  hydro.pts.push_back(makeAtom(21, 2, 1.8, 0.0, 0.0));
  hydro.pts.push_back(makeAtom(22, 2, 3.76, 0.0, 0.0));
  hydro.nop = 4;
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto net = bond::populateHbondsWithInputClouds(heavy, hydro, nList, 2.42, 30.0);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = heavy.box;
  cloud.boxLow = heavy.boxLow;
  cloud.pts = heavy.pts;
  for (auto point : hydro.pts) {
    point.type = 2;
    cloud.pts.push_back(point);
  }
  for (auto &point : cloud.pts) {
    if (point.atomID == 1 || point.atomID == 2) {
      point.type = 1;
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  for (int i = 0; i < cloud.nop; ++i) {
    cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
  REQUIRE(edges.size() == 2);
  REQUIRE(undirectedIds(cloud, edges) == undirectedNet(net));
}

TEST_CASE("directedHydrogenBonds finds outside-Smith-ball triclinic H-bond", "[bond]") {
  const double lx = 7.0;
  const double ly = 7.0;
  const double lz = 7.0;
  const double xy = 3.4;
  const double xz = 3.4;
  const double yz = 3.4;
  const double xloBound = std::min({0.0, xy, xz, xy + xz});
  const double xhiBound = lx + std::max({0.0, xy, xz, xy + xz});
  const double yloBound = std::min(0.0, yz);
  const double yhiBound = ly + std::max(0.0, yz);

  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {xhiBound - xloBound, yhiBound - yloBound, lz, xy, xz, yz};
  cloud.boxLow = {xloBound, yloBound, 0.0};
  cloud.currentFrame = 1;

  molSys::Point<double> o0 = makeAtom(1, 1, 0.0, 0.0, 0.0);
  o0.type = 1;
  molSys::Point<double> o1 = makeAtom(2, 2, 4.79, 2.26, 1.05);
  o1.type = 1;
  cloud.pts.push_back(o0);
  cloud.pts.push_back(o1);
  cloud.nop = 2;

  // Place H1 at 1.0 A from O0 along the true Euclidean MIC vector toward O1:
  // |d(O0, O1)| = 3.3308 A < 3.5 A, |d(O1, H1)| = 2.3308 A < 2.42 A, angle = 0 deg.
  const auto dir = gen::relDist(cloud, 1, 0);
  const double r = std::sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
  REQUIRE(r < 3.5);
  molSys::Point<double> h1 = makeAtom(3, 1, dir[0] / r, dir[1] / r, dir[2] / r);
  h1.type = 2;
  cloud.pts.push_back(h1);
  cloud.nop = 3;
  for (int i = 0; i < cloud.nop; ++i) {
    cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
  }

  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {1}, {1}, 2, true);
  REQUIRE(edges.size() == 1);
  REQUIRE(edges[0].donor == 0);
  REQUIRE(edges[0].hydrogen == 2);
  REQUIRE(edges[0].acceptor == 1);
}
