#include <catch2/catch_test_macros.hpp>

#include <mol_sys.hpp>
#include <site.hpp>

#include <cmath>
#include <limits>
#include <vector>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// A simple-cubic lattice of "water" at spacing 3.0 in a periodic box, with
// side sites along each edge. The sites named are ions (type 3).
Cloud lattice(std::vector<int> ionSites, int side = 3) {
  Cloud cloud;
  const double a = 3.0;
  int id = 0;
  for (int x = 0; x < side; x++) {
    for (int y = 0; y < side; y++) {
      for (int z = 0; z < side; z++) {
        molSys::Point<double> p;
        p.x = x * a;
        p.y = y * a;
        p.z = z * a;
        p.type = 1;
        p.atomID = id + 1;
        p.molID = id + 1;
        for (int s : ionSites) {
          if (s == id) {
            p.type = 3;
          }
        }
        cloud.pts.push_back(p);
        cloud.idIndexMap[id + 1] = id;
        ++id;
      }
    }
  }
  cloud.nop = id;
  cloud.box = {side * a, side * a, side * a};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

} // namespace

TEST_CASE("an ion whose shell is all ice is in ice", "[ions]") {
  const auto cloud = lattice({13});
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), true);
  const auto env = site::ionEnvironment(cloud, ice, {13}, 1, 3.5);
  REQUIRE(env.ion.size() == 1);
  REQUIRE(env.shell[0] == 6);
  REQUIRE(env.iceFraction[0] == 1.0);
  REQUIRE(env.state[0] == site::IonState::ice);
  REQUIRE(env.nIce == 1);
  REQUIRE(env.nFront == 0);
  REQUIRE(env.nLiquid == 0);
}

TEST_CASE("an ion with no labeled neighbour is in liquid, a mixed shell is at the front",
          "[ions]") {
  const auto cloud = lattice({0, 13});
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), false);
  // label half the shell of atom 13 (its +x and -x neighbours are 22 and 4)
  ice[22] = true;
  ice[4] = true;
  const auto env = site::ionEnvironment(cloud, ice, {0, 13}, 1, 3.5);
  REQUIRE(env.ion == std::vector<int>{0, 13});
  REQUIRE(env.state[0] == site::IonState::liquid);
  REQUIRE(env.state[1] == site::IonState::front);
  REQUIRE(env.iceFraction[1] == 2.0 / 6.0);
  REQUIRE(env.nLiquid == 1);
  REQUIRE(env.nFront == 1);
}

TEST_CASE("ice cluster census assigns an ion to the nearest ice component",
          "[ions]") {
  const auto cloud = lattice({13});
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), false);
  // 4 and 22 are the +/-x shell of the ion at 13; 0 is a far ice atom.
  ice[4] = true;
  ice[22] = true;
  ice[0] = true;
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(cloud.nop));
  const int n = cloud.nop;
  auto add = [&](int a, int b) {
    rows[static_cast<std::size_t>(a)].push_back(b);
    rows[static_cast<std::size_t>(b)].push_back(a);
  };
  for (int i = 0; i < n; i++) {
    rows[static_cast<std::size_t>(i)].push_back(i);
  }
  add(4, 22);
  const auto census = site::iceClusterIonCensus(cloud, ice, rows, {13}, 3.5);
  REQUIRE(census.nClusters == 2);
  REQUIRE(census.clusterOf[4] == census.clusterOf[22]);
  REQUIRE(census.clusterOf[4] != census.clusterOf[0]);
  int assigned = 0;
  for (int nIon : census.ionsInCluster) {
    assigned += nIon;
  }
  REQUIRE(assigned == 1);
  REQUIRE(census.clusterOfIon[0] == census.clusterOf[4]);
}

TEST_CASE("ions do not count in each other's shells and the periodic image is seen",
          "[ions]") {
  // 0 at the origin and 2 at (0, 0, 6): under the 9.0 box they sit 3.0 apart
  // through the boundary, so the ion at 0 has five water neighbours, not six
  const auto cloud = lattice({0, 2});
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), true);
  const auto env = site::ionEnvironment(cloud, ice, {0, 2}, 1, 3.5);
  REQUIRE(env.shell[0] == 5);
  REQUIRE(env.shell[1] == 5);
  REQUIRE(env.state[0] == site::IonState::ice);
}

TEST_CASE("without a cell an ion has the waters around it and no periodic image", "[ions]") {
  // The corner ion has three waters beside it and three more through the
  // boundary, one of them the ice atom 18. The ion in the middle has six
  // waters in either case, one of them the ice atom 4.
  auto cloud = lattice({0, 13});
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), false);
  ice[4] = true;
  ice[18] = true;
  const std::vector<std::vector<int>> rows(static_cast<std::size_t>(cloud.nop));
  const auto shells = [&] { return site::ionEnvironment(cloud, ice, {0, 13}, 1, 3.5).shell; };
  const auto clusters = [&] {
    return site::iceClusterIonCensus(cloud, ice, rows, {0, 13}, 3.5).clusterOfIon;
  };
  REQUIRE(shells() == std::vector<int>{6, 6});
  REQUIRE(clusters() == std::vector<int>{1, 0});
  cloud.box = {9.0, 9.0, 0.0};
  CHECK(shells() == std::vector<int>{5, 6});
  CHECK(clusters() == std::vector<int>{1, 0});
  cloud.box.clear();
  cloud.boxLow.clear();
  CHECK(shells() == std::vector<int>{3, 6});
  CHECK(clusters() == std::vector<int>{-1, 0});
}

TEST_CASE("waterType zero accepts every non-ion atom", "[ions]") {
  auto cloud = lattice({13});
  cloud.pts[4].type = 2;  // a second water species in the shell
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), true);
  REQUIRE(site::ionEnvironment(cloud, ice, {13}, 1, 3.5).shell[0] == 5);
  REQUIRE(site::ionEnvironment(cloud, ice, {13}, 0, 3.5).shell[0] == 6);
}

TEST_CASE("every named water type is in the ion shell", "[ions]") {
  auto cloud = lattice({13});
  cloud.pts[4].type = 2;
  cloud.pts[22].type = 2;
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), true);
  const std::vector<int> both{1, 2};
  const auto env = site::ionEnvironment(cloud, ice, {13}, both, 3.5);
  REQUIRE(env.shell[0] == 6);
  REQUIRE(site::ionEnvironment(cloud, ice, {13}, std::vector<int>{1}, 3.5).shell[0] == 4);
  REQUIRE(site::ionEnvironment(cloud, ice, {13}, std::vector<int>{2}, 3.5).shell[0] == 2);
}

TEST_CASE("an ion shell from the cell list matches the full periodic scan",
          "[ions]") {
  // 600 waters and 20 ions in a 30 A box, so the cutoff of 3.5 A gives
  // eight cells per axis. Every shell is checked against a scan of all
  // waters with the minimum image written out here.
  Cloud cloud;
  const double box = 30.0;
  unsigned state = 12345u;
  auto next = [&]() {
    state = state * 1664525u + 1013904223u;
    return static_cast<double>(state >> 8) / static_cast<double>(1u << 24);
  };
  std::vector<int> ions;
  std::vector<bool> ice;
  for (int i = 0; i < 620; i++) {
    molSys::Point<double> p;
    p.x = box * next();
    p.y = box * next();
    p.z = box * next();
    p.type = i < 20 ? 3 : 1;
    p.atomID = i + 1;
    p.molID = i + 1;
    cloud.pts.push_back(p);
    cloud.idIndexMap[i + 1] = i;
    if (i < 20) {
      ions.push_back(i);
    }
    ice.push_back(i % 3 == 0);
  }
  cloud.nop = 620;
  cloud.box = {box, box, box};
  cloud.boxLow = {0.0, 0.0, 0.0};
  const double cutoff = 3.5;
  const auto env = site::ionEnvironment(cloud, ice, ions, 1, cutoff);
  REQUIRE(env.ion.size() == ions.size());
  int nonEmpty = 0;
  for (std::size_t k = 0; k < ions.size(); k++) {
    const auto &a = cloud.pts[static_cast<std::size_t>(ions[k])];
    std::vector<int> want;
    for (int j = 20; j < cloud.nop; j++) {
      const auto &b = cloud.pts[static_cast<std::size_t>(j)];
      double d[3] = {a.x - b.x, a.y - b.y, a.z - b.z};
      double r2 = 0.0;
      for (double &c : d) {
        c -= box * std::round(c / box);
        r2 += c * c;
      }
      if (r2 < cutoff * cutoff) {
        want.push_back(j);
      }
    }
    REQUIRE(env.members[k] == want);
    REQUIRE(env.shell[k] == static_cast<int>(want.size()));
    nonEmpty += want.empty() ? 0 : 1;
  }
  REQUIRE(nonEmpty > 5);
}

TEST_CASE("a water or an ion without a finite coordinate is in no shell", "[ions]") {
  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  constexpr double kInf = std::numeric_limits<double>::infinity();
  // The box of side 3 is scanned in full, that of side 5 through cells.
  for (const int side : {3, 5}) {
    INFO("side " << side);
    const int ion = side * side * side / 2;
    auto cloud = lattice({0, ion}, side);
    const auto atom = [&](int i) -> molSys::Point<double> & {
      return cloud.pts[static_cast<std::size_t>(i)];
    };
    atom(ion - 1).x = kNaN;
    atom(ion + side).z = kInf;
    atom(0).y = kNaN;
    const std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), true);
    const auto env = site::ionEnvironment(cloud, ice, {0, ion}, 1, 3.5);
    CHECK(env.shell == std::vector<int>{0, 4});
    REQUIRE(env.members.size() == 2);
    CHECK(env.members[0].empty());
    CHECK(env.members[1] ==
          std::vector<int>{ion - side * side, ion - side, ion + 1, ion + side * side});
  }
}
