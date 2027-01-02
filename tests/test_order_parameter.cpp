#include "rewritten_cell.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <ozaki.hpp>
#include <seams_input.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Helper to build a PointCloud from a list of (x,y,z) coordinates
static molSys::PointCloud<molSys::Point<double>, double>
makeCloud(const std::vector<std::array<double, 3>> &coords,
          double boxLen = 100.0) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {boxLen, boxLen, boxLen};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  for (int i = 0; i < static_cast<int>(coords.size()); i++) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = i;
    p.molID = 0;
    p.x = coords[static_cast<std::size_t>(i)][0];
    p.y = coords[static_cast<std::size_t>(i)][1];
    p.z = coords[static_cast<std::size_t>(i)][2];
    cloud.pts.push_back(p);
    cloud.idIndexMap[i] = i;
  }
  cloud.nop = static_cast<int>(coords.size());
  return cloud;
}

// The frame without molecules. A reader then gives every atom its own ID as
// molecule, and a caller can leave all of them at 0.
static std::array<molSys::PointCloud<molSys::Point<double>, double>, 2>
withoutMolecules(const molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  std::array<molSys::PointCloud<molSys::Point<double>, double>, 2> bare = {cloud, cloud};
  for (auto &p : bare[0].pts) {
    p.molID = p.atomID;
  }
  for (auto &p : bare[1].pts) {
    p.molID = 0;
  }
  return bare;
}

// The same atoms, listed from the last to the first.
static molSys::PointCloud<molSys::Point<double>, double>
backwards(molSys::PointCloud<molSys::Point<double>, double> cloud) {
  std::reverse(cloud.pts.begin(), cloud.pts.end());
  for (int i = 0; i < cloud.nop; i++) {
    cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  return cloud;
}

TEST_CASE("tetrahedral order has analytic neighbour conventions",
          "[order_parameter][tetrahedral]") {
  auto cloud = makeCloud({
      {50.0, 50.0, 50.0},
      {51.0, 51.0, 51.0},
      {51.0, 49.0, 49.0},
      {49.0, 51.0, 49.0},
      {49.0, 49.0, 51.0},
      {50.0, 50.0, 52.0},
  });
  const std::vector<int> centre{0};
  const std::vector<int> tetrahedralPartners{1, 2, 3, 4};
  const auto nearest = topoparam::tetrahedralOrder(
      cloud, centre, {}, topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  const auto cutoff = topoparam::tetrahedralOrder(
      cloud, centre, tetrahedralPartners,
      topoparam::TetrahedralNeighbours::WithinCutoff, 2.0);
  REQUIRE_THAT(nearest[0], Catch::Matchers::WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(cutoff[0], Catch::Matchers::WithinAbs(1.0, 1e-12));

  const auto crowded = topoparam::tetrahedralOrder(
      cloud, centre, {}, topoparam::TetrahedralNeighbours::WithinCutoff, 2.1);
  REQUIRE(std::isfinite(crowded[0]));
  REQUIRE(std::abs(crowded[0] - 1.0) > 1e-3);

  const std::vector<int> threePartners{1, 2, 3};
  const auto sparse = topoparam::tetrahedralOrder(
      cloud, centre, threePartners,
      topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  REQUIRE(std::isnan(sparse[0]));
}

TEST_CASE("tetrahedral order of a square-planar shell is one half",
          "[order_parameter][tetrahedral]") {
  // Four right angles and two straight angles: the sum is 4/3 and
  // 1 - (3/8)(4/3) = 1/2.
  auto cloud = makeCloud({
      {50.0, 50.0, 50.0},
      {51.0, 50.0, 50.0},
      {49.0, 50.0, 50.0},
      {50.0, 51.0, 50.0},
      {50.0, 49.0, 50.0},
  });
  const auto nearest = topoparam::tetrahedralOrder(
      cloud, {0}, {}, topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  const auto cutoff = topoparam::tetrahedralOrder(
      cloud, {0}, {}, topoparam::TetrahedralNeighbours::WithinCutoff, 1.5);
  REQUIRE_THAT(nearest[0], Catch::Matchers::WithinAbs(0.5, 1e-12));
  REQUIRE_THAT(cutoff[0], Catch::Matchers::WithinAbs(0.5, 1e-12));
}

namespace {

// Uniform [0, 1) from the top 53 bits of mt19937_64, whose output sequence
// is fixed by the standard; std::uniform_real_distribution is not.
double unitDraw(std::mt19937_64 &engine) {
  return static_cast<double>(engine() >> 11) * 0x1.0p-53;
}

struct SampleMean {
  double mean;
  double standardError;
  std::size_t count;
};

// Centres in one configuration share neighbours, so their q values are
// correlated; the error is taken over the independent configurations.
SampleMean idealGasTetrahedral(topoparam::TetrahedralNeighbours convention,
                               int particles, double cutoff) {
  constexpr int kConfigurations = 20;
  constexpr double kBox = 20.0;
  std::mt19937_64 engine(20261120);
  std::vector<double> configurationMeans;
  std::size_t count = 0;
  for (int config = 0; config < kConfigurations; ++config) {
    std::vector<std::array<double, 3>> coords(
        static_cast<std::size_t>(particles));
    for (auto &point : coords) {
      for (auto &x : point) {
        x = kBox * unitDraw(engine);
      }
    }
    const auto q = topoparam::tetrahedralOrder(makeCloud(coords, kBox), {},
                                               {}, convention, cutoff);
    double sum = 0.0;
    std::size_t finite = 0;
    for (const double value : q) {
      if (std::isfinite(value)) {
        sum += value;
        ++finite;
      }
    }
    configurationMeans.push_back(sum / static_cast<double>(finite));
    count += finite;
  }
  const auto n = static_cast<double>(configurationMeans.size());
  double mean = 0.0;
  for (const double value : configurationMeans) {
    mean += value;
  }
  mean /= n;
  double squares = 0.0;
  for (const double value : configurationMeans) {
    squares += (value - mean) * (value - mean);
  }
  const double sampleVariance = squares / (n - 1.0);
  return {mean, std::sqrt(sampleVariance / n), count};
}

} // namespace

TEST_CASE("tetrahedral order of an ideal gas averages zero",
          "[order_parameter][tetrahedral]") {
  SECTION("four nearest neighbours") {
    const auto sample = idealGasTetrahedral(
        topoparam::TetrahedralNeighbours::NearestFour, 64, 0.0);
    REQUIRE(sample.count == 1280);
    REQUIRE(std::abs(sample.mean) < 3.0 * sample.standardError);
  }
  SECTION("every neighbour inside the cutoff") {
    const auto sample = idealGasTetrahedral(
        topoparam::TetrahedralNeighbours::WithinCutoff, 256, 4.0);
    REQUIRE(sample.count >= 1000);
    REQUIRE(std::abs(sample.mean) < 3.0 * sample.standardError);
  }
}

TEST_CASE("tetrahedral shells keep ties at the fourth and fifth radii",
          "[order_parameter][tetrahedral]") {
  using Neighbours = topoparam::TetrahedralNeighbours;
  auto cloud = makeCloud({{0, 0, 0}, {1, 0, 0}, {99, 0, 0}, {0, 1, 0},
                          {0, 0, 2}, {0, 0, 98}, {0, 10, 0}});
  const auto nearest = topoparam::tetrahedralOrder(
      cloud, {0}, {}, Neighbours::NearestFour, 0.0);
  const auto inside = topoparam::tetrahedralOrder(
      cloud, {0}, {}, Neighbours::WithinCutoff, 2.0);
  // One antiparallel pair among six, or two among ten. All others are orthogonal.
  REQUIRE_THAT(nearest.at(0), Catch::Matchers::WithinAbs(0.625, 1e-15));
  REQUIRE_THAT(inside.at(0), Catch::Matchers::WithinAbs(0.6, 1e-15));
}

TEST_CASE("tetrahedral order follows the analytic census across angular reductions",
          "[order_parameter][tetrahedral]") {
  using namespace seams::product;
  struct Restore {
    Mode product = mode();
    Reduction sum = reduction();
    ~Restore() {
      setMode(product);
      setReduction(sum);
    }
  } restore;
  std::vector<Mode> modes{Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII, Mode::Repro};
  for (const int count : {4, 64, 65}) {
    std::vector<std::array<double, 3>> coords{{0, 0, 0}};
    std::vector<double> terms;
    int numerator = 0;
    for (int i = 0; i < count; ++i) {
      std::array<double, 3> p{};
      const int sign = (i / 3) % 2 == 0 ? 1 : -1;
      p[static_cast<std::size_t>(i % 3)] = sign * (i + 1) * 0.125;
      coords.push_back(p);
      for (int j = i + 1; j < count; ++j) {
        const int cosine = i % 3 != j % 3 ? 0 : (i % 6 == j % 6 ? 1 : -1);
        const int scaled = 3 * cosine + 1;
        numerator += scaled * scaled;
        const double shifted = cosine + 1.0 / 3.0;
        terms.push_back(shifted * shifted);
      }
    }
    const auto cloud = makeCloud(coords);
    const double denom = 2.0 * count * (count - 1);
    const double expected = 1.0 - numerator / denom;
    for (auto m : modes) {
      setMode(m);
      for (auto r : {Reduction::Left, Reduction::Pairwise, Reduction::Neumaier,
                     Reduction::Repro}) {
        setReduction(r);
        CAPTURE(count, modeName(m), reductionName(r));
        const auto q = topoparam::tetrahedralOrder(
            cloud, {0}, {}, topoparam::TetrahedralNeighbours::WithinCutoff,
            0.125 * count);
        REQUIRE_THAT(q.at(0), Catch::Matchers::WithinAbs(expected, 1e-13));
        if (r == Reduction::Repro) {
          const double total = reproSum(terms.data(), static_cast<int>(terms.size()));
          REQUIRE(q.at(0) == 1.0 - (9.0 / denom) * total);
        }
      }
    }
  }
}

TEST_CASE("local structure index includes the gap beyond the cutoff",
          "[order_parameter][lsi]") {
  // Inside 3.7: 2.8, 2.9, 3.1, 3.5; first beyond: 4.2. The gaps 0.1, 0.2,
  // 0.4, 0.7 have mean 0.35 and population variance 0.21 / 4 = 0.0525.
  auto cloud = makeCloud({
      {50.0, 50.0, 50.0},
      {52.8, 50.0, 50.0},
      {50.0, 52.9, 50.0},
      {50.0, 50.0, 53.1},
      {46.5, 50.0, 50.0},
      {50.0, 45.8, 50.0},
  });
  const auto lsi = topoparam::localStructureIndex(cloud, {0}, {}, 3.7);
  REQUIRE_THAT(lsi[0], Catch::Matchers::WithinAbs(0.0525, 1e-12));

  const auto noneBeyond =
      topoparam::localStructureIndex(cloud, {0}, {1, 2, 3, 4}, 3.7);
  REQUIRE(std::isnan(noneBeyond[0]));
  const auto noneInside = topoparam::localStructureIndex(cloud, {0}, {}, 2.0);
  REQUIRE(std::isnan(noneInside[0]));
  const auto single = topoparam::localStructureIndex(cloud, {0}, {1, 5}, 3.7);
  REQUIRE_THAT(single[0], Catch::Matchers::WithinAbs(0.0, 1e-12));
}

TEST_CASE("LSI keeps tied radii and the closest exterior partner",
          "[order_parameter][lsi]") {
  auto cloud = makeCloud({{0, 0, 0}, {1, 0, 0}, {99, 0, 0}, {0, 2, 0},
                          {0, 0, 5}, {0, 0, 3}});
  // Radii 1, 1, 2, 3 give gaps 0, 1, 1. The radius at the cutoff is inside.
  for (const auto &partners : {std::vector<int>{1, 2, 3, 4, 5},
                               std::vector<int>{4, 3, 2, 0, 5, 1}}) {
    const auto lsi = topoparam::localStructureIndex(cloud, {0}, partners, 2.0);
    REQUIRE_THAT(lsi.at(0), Catch::Matchers::WithinAbs(2.0 / 9.0, 1e-15));
  }
  cloud.pts[1].x = 100.0;
  REQUIRE_THROWS_AS(topoparam::localStructureIndex(cloud, {0}, {}, 2.0),
                    std::invalid_argument);
}

TEST_CASE("LSI preserves small differences and scaled separations",
          "[order_parameter][lsi]") {
  SECTION("two gaps differ by one ulp") {
    auto cloud = makeCloud({{0, 0, 0}, {0.5 - 0x1p-52, 0, 0},
                            {1.5, 0, 0}, {2.5, 0, 0}});
    const auto lsi = topoparam::localStructureIndex(cloud, {0}, {}, 1.5);
    REQUIRE(lsi.at(0) == 0x1p-106);
  }
  SECTION("the first squared separation rounds to zero") {
    auto cloud = makeCloud({{0, 0, 0}, {0x1p-560, 0, 0},
                            {1, 0, 0}, {4, 0, 0}});
    const auto lsi = topoparam::localStructureIndex(cloud, {0}, {}, 1.0);
    REQUIRE(lsi.at(0) == 1.0);
  }
  SECTION("the exterior radius has an infinite square") {
    const double unit = 0x1p510;
    auto cloud = makeCloud({{0, 0, 0}, {unit, 0, 0}, {2 * unit, 0, 0},
                            {6 * unit, 0, 0}}, 32 * unit);
    const auto lsi = topoparam::localStructureIndex(cloud, {0}, {}, 2 * unit);
    REQUIRE(lsi.at(0) == 0x1.2p1021);
  }
}

// Regression test for projAreaSingleRing return order.
// The function should return {areaXY, areaXZ, areaYZ} (index 0=XY, 1=XZ, 2=YZ).
// The caller calcCoverageArea reads [0]=XY, [1]=XZ, [2]=YZ.
TEST_CASE("projAreaSingleRing returns areas in XY, XZ, YZ order",
          "[order_parameter]") {
  // A 2x3 rectangle in the XZ plane (y=5 for all points).
  // Vertices: (0,5,0), (2,5,0), (2,5,3), (0,5,3)
  // XY projected area: all y are the same, so area = 0
  // XZ projected area: 2 * 3 = 6
  // YZ projected area: all y are the same, so area = 0
  auto cloud = makeCloud({{0, 5, 0}, {2, 5, 0}, {2, 5, 3}, {0, 5, 3}});
  std::vector<int> ring = {0, 1, 2, 3};

  auto areas = topoparam::projAreaSingleRing(cloud, ring);

  REQUIRE(areas.size() == 3);
  // [0] = XY area = 0 (flat in XY since all y identical)
  REQUIRE_THAT(areas[0], Catch::Matchers::WithinAbs(0.0, 1e-10));
  // [1] = XZ area = 6.0
  REQUIRE_THAT(areas[1], Catch::Matchers::WithinAbs(6.0, 1e-10));
  // [2] = YZ area = 0 (flat in YZ since all y identical)
  REQUIRE_THAT(areas[2], Catch::Matchers::WithinAbs(0.0, 1e-10));
}

// Additional test: rectangle in XY plane
TEST_CASE("projAreaSingleRing XY plane rectangle", "[order_parameter]") {
  // A 4x3 rectangle in the XY plane (z=0 for all).
  // Vertices: (0,0,0), (4,0,0), (4,3,0), (0,3,0)
  // XY area: 4*3 = 12
  // XZ area: 0 (all z identical)
  // YZ area: 0 (all z identical)
  auto cloud = makeCloud({{0, 0, 0}, {4, 0, 0}, {4, 3, 0}, {0, 3, 0}});
  std::vector<int> ring = {0, 1, 2, 3};

  auto areas = topoparam::projAreaSingleRing(cloud, ring);

  REQUIRE_THAT(areas[0], Catch::Matchers::WithinAbs(12.0, 1e-10));
  REQUIRE_THAT(areas[1], Catch::Matchers::WithinAbs(0.0, 1e-10));
  REQUIRE_THAT(areas[2], Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("rodgerF4 is cos 3 phi on a known H-O-O-H dihedral",
          "[order_parameter]") {
  // Two waters. Outer hydrogens give a 90 degree H-O-O-H dihedral
  // (phi = pi/2, cos 3phi = 0) or a planar 0 degree one (cos 3phi = 1).
  auto twoWaters = [](double h2y, double h2z) {
    // O1 (0,0,0) mol 1; H_outer (0,1,0); H_inner (1,0,0)
    // O2 (3,0,0) mol 2; H_outer (3,h2y,h2z); H_inner (2,0,0)
    auto cloud = makeCloud({{0, 0, 0}, {0, 1, 0}, {1, 0, 0},
                            {3, 0, 0}, {3, h2y, h2z}, {2, 0, 0}});
    cloud.pts[0].type = 1;
    cloud.pts[0].molID = 1;
    cloud.pts[0].atomID = 1;
    cloud.pts[1].type = 2;
    cloud.pts[1].molID = 1;
    cloud.pts[1].atomID = 2;
    cloud.pts[2].type = 2;
    cloud.pts[2].molID = 1;
    cloud.pts[2].atomID = 3;
    cloud.pts[3].type = 1;
    cloud.pts[3].molID = 2;
    cloud.pts[3].atomID = 4;
    cloud.pts[4].type = 2;
    cloud.pts[4].molID = 2;
    cloud.pts[4].atomID = 5;
    cloud.pts[5].type = 2;
    cloud.pts[5].molID = 2;
    cloud.pts[5].atomID = 6;
    cloud.idIndexMap.clear();
    for (int i = 0; i < 6; i++) {
      cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
    }
    return cloud;
  };
  // nList by atom ID, leading self
  const std::vector<std::vector<int>> nList = {
      {1, 4}, {2}, {3}, {4, 1}, {5}, {6}};
  auto planar = twoWaters(1.0, 0.0);
  const auto f0 = topoparam::rodgerF4(planar, nList, 1, 2);
  REQUIRE(std::isfinite(f0[0]));
  REQUIRE_THAT(f0[0], Catch::Matchers::WithinAbs(1.0, 1e-9));
  REQUIRE_THAT(f0[3], Catch::Matchers::WithinAbs(1.0, 1e-9));
  REQUIRE_THAT(topoparam::meanFinite(f0), Catch::Matchers::WithinAbs(1.0, 1e-9));

  auto right = twoWaters(0.0, 1.0);
  const auto f90 = topoparam::rodgerF4(right, nList, 1, 2);
  REQUIRE_THAT(f90[0], Catch::Matchers::WithinAbs(0.0, 1e-9));
  REQUIRE_THAT(f90[3], Catch::Matchers::WithinAbs(0.0, 1e-9));
}

TEST_CASE("rodgerF4 is NaN on mW with no hydrogens", "[order_parameter]") {
  auto cloud = makeCloud({{0, 0, 0}, {3, 0, 0}});
  cloud.pts[0].atomID = 1;
  cloud.pts[1].atomID = 2;
  cloud.idIndexMap = {{1, 0}, {2, 1}};
  const std::vector<std::vector<int>> nList = {{1, 2}, {2, 1}};
  const auto f4 = topoparam::rodgerF4(cloud, nList, 1, 2);
  REQUIRE_FALSE(std::isfinite(f4[0]));
  REQUIRE_FALSE(std::isfinite(f4[1]));
  REQUIRE_FALSE(std::isfinite(topoparam::meanFinite(f4)));
}

namespace {

double wrapLen(double x, double L) {
  x -= L * std::floor(x / L);
  if (x < 0.0) {
    x += L;
  }
  if (x >= L) {
    x = 0.0;
  }
  return x;
}

// Ice-rule orientation: each oxygen donates exactly two hydrogens.
bool assignIceRules(const std::vector<std::vector<int>> &adj,
                    std::vector<std::pair<int, int>> &owned) {
  const int nO = static_cast<int>(adj.size());
  std::vector<std::pair<int, int>> bonds;
  std::vector<std::vector<int>> inc(static_cast<std::size_t>(nO));
  for (int i = 0; i < nO; i++) {
    for (int j : adj[static_cast<std::size_t>(i)]) {
      if (i < j) {
        inc[static_cast<std::size_t>(i)].push_back(
            static_cast<int>(bonds.size()));
        inc[static_cast<std::size_t>(j)].push_back(
            static_cast<int>(bonds.size()));
        bonds.push_back({i, j});
      }
    }
  }
  if (bonds.empty()) {
    return false;
  }
  std::vector<int> owner(bonds.size(), -1);
  std::vector<int> outc(static_cast<std::size_t>(nO), 0);

  auto propagate = [&]() -> bool {
    bool changed = true;
    while (changed) {
      changed = false;
      for (int v = 0; v < nO; v++) {
        int freeB = 0;
        for (int b : inc[static_cast<std::size_t>(v)]) {
          if (owner[static_cast<std::size_t>(b)] < 0) {
            ++freeB;
          }
        }
        if (outc[static_cast<std::size_t>(v)] > 2) {
          return false;
        }
        if (outc[static_cast<std::size_t>(v)] + freeB < 2) {
          return false;
        }
        if (outc[static_cast<std::size_t>(v)] == 2) {
          for (int b : inc[static_cast<std::size_t>(v)]) {
            if (owner[static_cast<std::size_t>(b)] < 0) {
              const int oth = bonds[static_cast<std::size_t>(b)].first == v
                                  ? bonds[static_cast<std::size_t>(b)].second
                                  : bonds[static_cast<std::size_t>(b)].first;
              owner[static_cast<std::size_t>(b)] = oth;
              ++outc[static_cast<std::size_t>(oth)];
              changed = true;
              if (outc[static_cast<std::size_t>(oth)] > 2) {
                return false;
              }
            }
          }
        }
        if (outc[static_cast<std::size_t>(v)] + freeB == 2 && freeB > 0) {
          for (int b : inc[static_cast<std::size_t>(v)]) {
            if (owner[static_cast<std::size_t>(b)] < 0) {
              owner[static_cast<std::size_t>(b)] = v;
              ++outc[static_cast<std::size_t>(v)];
              changed = true;
            }
          }
        }
      }
    }
    return true;
  };

  std::function<bool()> dfs = [&]() -> bool {
    if (!propagate()) {
      return false;
    }
    int undecided = -1;
    for (std::size_t b = 0; b < bonds.size(); b++) {
      if (owner[b] < 0) {
        undecided = static_cast<int>(b);
        break;
      }
    }
    if (undecided < 0) {
      for (int c : outc) {
        if (c != 2) {
          return false;
        }
      }
      return true;
    }
    const auto snapOwner = owner;
    const auto snapOut = outc;
    const int i = bonds[static_cast<std::size_t>(undecided)].first;
    const int j = bonds[static_cast<std::size_t>(undecided)].second;
    for (int cand : {i, j}) {
      owner = snapOwner;
      outc = snapOut;
      owner[static_cast<std::size_t>(undecided)] = cand;
      ++outc[static_cast<std::size_t>(cand)];
      if (dfs()) {
        return true;
      }
    }
    owner = snapOwner;
    outc = snapOut;
    return false;
  };

  if (!dfs()) {
    return false;
  }
  owned.clear();
  owned.reserve(bonds.size());
  for (std::size_t b = 0; b < bonds.size(); b++) {
    const int o = owner[b];
    const int oth =
        bonds[b].first == o ? bonds[b].second : bonds[b].first;
    owned.push_back({o, oth});
  }
  return true;
}

// Thermal-like water H: TIP3P HOH on the ice-rule donation plane
// and a 15 degree libration about the HOH bisector. Collinear 0 K
// H-on-O-O gives sI F4 ~ 0.90; this geometry sits near the Rodger
// thermal literature value 0.7.
std::array<double, 3> rodrigues(const std::array<double, 3> &v,
                                const std::array<double, 3> &k, double c,
                                double s) {
  const double kdv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
  return {v[0] * c + (k[1] * v[2] - k[2] * v[1]) * s + k[0] * kdv * (1.0 - c),
          v[1] * c + (k[2] * v[0] - k[0] * v[2]) * s + k[1] * kdv * (1.0 - c),
          v[2] * c + (k[0] * v[1] - k[1] * v[0]) * s + k[2] * kdv * (1.0 - c)};
}

void addIceHydrogens(molSys::PointCloud<molSys::Point<double>, double> &cloud,
                     const std::vector<std::pair<int, int>> &owned) {
  const int nOxy = cloud.nop;
  std::vector<std::vector<int>> donated(static_cast<std::size_t>(nOxy));
  for (const auto &bond : owned) {
    REQUIRE(bond.first >= 0);
    REQUIRE(bond.first < nOxy);
    donated[static_cast<std::size_t>(bond.first)].push_back(bond.second);
  }
  int nextId = 0;
  for (const auto &p : cloud.pts) {
    nextId = std::max(nextId, p.atomID);
  }
  ++nextId;
  constexpr double oh = 0.9572;
  constexpr double halfHoh = 0.5 * 104.52 * 3.14159265358979323846 / 180.0;
  constexpr double lib = 15.0 * 3.14159265358979323846 / 180.0;
  const double ch = std::cos(halfHoh);
  const double sh = std::sin(halfHoh);
  for (int o = 0; o < nOxy; o++) {
    REQUIRE(donated[static_cast<std::size_t>(o)].size() == 2);
    std::array<std::array<double, 3>, 2> unit{};
    for (int t = 0; t < 2; t++) {
      const int oth = donated[static_cast<std::size_t>(o)][static_cast<std::size_t>(t)];
      const auto dr = gen::relDist(cloud, oth, o);
      const double r2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
      REQUIRE(r2 > 0.0);
      const double inv = 1.0 / std::sqrt(r2);
      unit[static_cast<std::size_t>(t)] = {dr[0] * inv, dr[1] * inv, dr[2] * inv};
    }
    std::array<double, 3> mid = {unit[0][0] + unit[1][0], unit[0][1] + unit[1][1],
                                 unit[0][2] + unit[1][2]};
    const double midN = std::sqrt(mid[0] * mid[0] + mid[1] * mid[1] + mid[2] * mid[2]);
    REQUIRE(midN > 0.0);
    mid[0] /= midN;
    mid[1] /= midN;
    mid[2] /= midN;
    std::array<double, 3> nrm = {unit[0][1] * unit[1][2] - unit[0][2] * unit[1][1],
                                 unit[0][2] * unit[1][0] - unit[0][0] * unit[1][2],
                                 unit[0][0] * unit[1][1] - unit[0][1] * unit[1][0]};
    const double nrmN = std::sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
    REQUIRE(nrmN > 0.0);
    nrm[0] /= nrmN;
    nrm[1] /= nrmN;
    nrm[2] /= nrmN;
    std::array<double, 3> perp = {nrm[1] * mid[2] - nrm[2] * mid[1],
                                  nrm[2] * mid[0] - nrm[0] * mid[2],
                                  nrm[0] * mid[1] - nrm[1] * mid[0]};
    const double perpN =
        std::sqrt(perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]);
    REQUIRE(perpN > 0.0);
    perp[0] /= perpN;
    perp[1] /= perpN;
    perp[2] /= perpN;
    std::array<std::array<double, 3>, 2> vecs = {
        {{(ch * mid[0] + sh * perp[0]) * oh, (ch * mid[1] + sh * perp[1]) * oh,
          (ch * mid[2] + sh * perp[2]) * oh},
         {(ch * mid[0] - sh * perp[0]) * oh, (ch * mid[1] - sh * perp[1]) * oh,
          (ch * mid[2] - sh * perp[2]) * oh}}};
    const double ang = (o % 2 == 0) ? lib : -lib;
    const double c = std::cos(ang);
    const double s = std::sin(ang);
    vecs[0] = rodrigues(vecs[0], mid, c, s);
    vecs[1] = rodrigues(vecs[1], mid, c, s);
    for (const auto &v : vecs) {
      molSys::Point<double> h;
      h.type = 2;
      h.molID = cloud.pts[static_cast<std::size_t>(o)].molID;
      h.atomID = nextId++;
      h.x = wrapLen(cloud.pts[static_cast<std::size_t>(o)].x + v[0], cloud.box[0]);
      h.y = wrapLen(cloud.pts[static_cast<std::size_t>(o)].y + v[1], cloud.box[1]);
      h.z = wrapLen(cloud.pts[static_cast<std::size_t>(o)].z + v[2], cloud.box[2]);
      cloud.pts.push_back(h);
      cloud.idIndexMap[h.atomID] = static_cast<int>(cloud.pts.size()) - 1;
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
}

std::vector<std::vector<int>>
oxygenAdj(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
          const std::vector<std::vector<int>> &nList) {
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; i++) {
    if (static_cast<std::size_t>(i) >= nList.size() ||
        nList[static_cast<std::size_t>(i)].size() < 2) {
      continue;
    }
    for (std::size_t k = 1; k < nList[static_cast<std::size_t>(i)].size();
         k++) {
      const auto it =
          cloud.idIndexMap.find(nList[static_cast<std::size_t>(i)][k]);
      if (it == cloud.idIndexMap.end()) {
        continue;
      }
      adj[static_cast<std::size_t>(i)].push_back(it->second);
    }
  }
  return adj;
}

molSys::PointCloud<molSys::Point<double>, double> iceIhOxygens() {
  const double a = 4.5115;
  const double c = 7.3463;
  const double b = a * std::sqrt(3.0);
  const int nx = 2;
  const int ny = 2;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {nx * a, ny * b, c};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const double frac[4][3] = {{1.0 / 3.0, 2.0 / 3.0, 1.0 / 16.0},
                             {2.0 / 3.0, 1.0 / 3.0, 9.0 / 16.0},
                             {2.0 / 3.0, 1.0 / 3.0, 15.0 / 16.0},
                             {1.0 / 3.0, 2.0 / 3.0, 7.0 / 16.0}};
  for (int ix = 0; ix < nx; ix++) {
    for (int iy = 0; iy < ny; iy++) {
      for (int s = 0; s < 2; s++) {
        const double dx = (static_cast<double>(ix) + 0.5 * s) * a;
        const double dy = (static_cast<double>(iy) + 0.5 * s) * b;
        for (const auto &f : frac) {
          molSys::Point<double> p;
          p.type = 1;
          p.x = wrapLen(a * f[0] + (-0.5 * a) * f[1] + dx, cloud.box[0]);
          p.y = wrapLen((0.5 * a * std::sqrt(3.0)) * f[1] + dy, cloud.box[1]);
          p.z = wrapLen(c * f[2], cloud.box[2]);
          p.atomID = static_cast<int>(cloud.pts.size()) + 1;
          p.molID = p.atomID;
          cloud.pts.push_back(p);
          cloud.idIndexMap[p.atomID] = static_cast<int>(cloud.pts.size()) - 1;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  return cloud;
}

double f4OnOxygenCloud(
    molSys::PointCloud<molSys::Point<double>, double> oxy) {
  auto nO = nneigh::kNearestNeighbourList(oxy, 4, 3.5, 1, true);
  for (int i = 0; i < oxy.nop; i++) {
    REQUIRE(nO[static_cast<std::size_t>(i)].size() == 5);
  }
  std::vector<std::pair<int, int>> owned;
  REQUIRE(assignIceRules(oxygenAdj(oxy, nO), owned));
  addIceHydrogens(oxy, owned);
  auto nList = nneigh::kNearestNeighbourList(oxy, 4, 3.5, 1, true);
  const auto f4 = topoparam::rodgerF4(oxy, nList, 1, 2);
  const double mean = topoparam::meanFinite(f4);
  REQUIRE(std::isfinite(mean));
  return mean;
}

} // namespace

TEST_CASE("rodgerF4 is near -0.4 on ice Ih when hydrogens exist",
          "[order_parameter]") {
  const double mean = f4OnOxygenCloud(iceIhOxygens());
  UNSCOPED_INFO("F4 ice Ih mean=" << mean);
  REQUIRE(mean > -0.56);
  REQUIRE(mean < -0.40);
}

TEST_CASE("rodgerF4 is finite on exampleTraj when hydrogens are kept",
          "[order_parameter]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud = sinp::readLammpsTrj("traj/exampleTraj.lammpstrj", 1, cloud);
  REQUIRE(cloud.nop > 0);
  auto nList = nneigh::kNearestNeighbourList(cloud, 4, 3.5, 2, true);
  const auto f4 = topoparam::rodgerF4(cloud, nList, 2, 1);
  int nFinite = 0;
  for (double v : f4) {
    nFinite += std::isfinite(v) ? 1 : 0;
  }
  REQUIRE(nFinite > 0);
  REQUIRE(std::isfinite(topoparam::meanFinite(f4)));
}

TEST_CASE("rodgerF4 of an atom needs neither molecules nor an order of the atoms",
          "[order_parameter]") {
  molSys::PointCloud<molSys::Point<double>, double> labelled;
  labelled = sinp::readLammpsTrj("traj/exampleTraj.lammpstrj", 1, labelled);
  const auto f4Of = [](molSys::PointCloud<molSys::Point<double>, double> cloud) {
    const auto nList = nneigh::kNearestNeighbourList(cloud, 4, 3.5, 2, true);
    return topoparam::rodgerF4(cloud, nList, 2, 1);
  };
  const auto expected = f4Of(labelled);
  REQUIRE(expected.size() == labelled.pts.size());
  for (const auto &frame : withoutMolecules(labelled)) {
    INFO("molecule of the first atom " << frame.pts[0].molID);
    const auto bare = f4Of(frame);
    const auto turned = f4Of(backwards(frame));
    REQUIRE(bare.size() == expected.size());
    REQUIRE(turned.size() == expected.size());
    int nFinite = 0;
    for (std::size_t i = 0; i < expected.size(); i++) {
      INFO("atom " << i);
      const double back = turned[turned.size() - 1 - i];
      REQUIRE(std::isfinite(bare[i]) == std::isfinite(expected[i]));
      REQUIRE(std::isfinite(back) == std::isfinite(expected[i]));
      if (std::isfinite(expected[i])) {
        ++nFinite;
        REQUIRE(bare[i] == expected[i]);
        // The neighbours are added in another order.
        REQUIRE_THAT(back, Catch::Matchers::WithinAbs(expected[i], 1e-12));
      }
    }
    REQUIRE(nFinite > 200);
  }
}

TEST_CASE("rodgerF4 is near 0.7 on filled sI when hydrogens exist",
          "[order_parameter]") {
  molSys::PointCloud<molSys::Point<double>, double> sI;
  sI = sinp::readLammpsTrjO("traj/genice_sI.lammpstrj", 1, sI, 1);
  REQUIRE(sI.nop == 46);
  const double mean = f4OnOxygenCloud(sI);
  UNSCOPED_INFO("F4 sI mean=" << mean);
  // Thermal-like HOH + 15 deg libration: Rodger literature window.
  REQUIRE(mean > 0.55);
  REQUIRE(mean < 0.85);
}

TEST_CASE("jumpRotorTau90 is finite on a 90-degree H-H rotation",
          "[order_parameter]") {
  auto a = makeCloud({{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}}, 10.0);
  a.pts[0].type = 1;
  a.pts[1].type = 2;
  a.pts[2].type = 2;
  a.pts[0].molID = 1;
  a.pts[1].molID = 1;
  a.pts[2].molID = 1;
  auto b = a;
  b.pts[1].x = 0.0;
  b.pts[1].y = 1.0;
  b.pts[2].x = 0.0;
  b.pts[2].y = -1.0;
  const double tau = topoparam::jumpRotorTau90(a, b, 1.0, 1, 2);
  REQUIRE(std::isfinite(tau));
  REQUIRE_THAT(tau, Catch::Matchers::WithinAbs(1.0, 1e-12));
}

TEST_CASE("jumpRotorTau90 is NaN on a static ice Ih dump",
          "[order_parameter]") {
  auto ih = iceIhOxygens();
  auto nO = nneigh::kNearestNeighbourList(ih, 4, 3.5, 1, true);
  std::vector<std::pair<int, int>> owned;
  REQUIRE(assignIceRules(oxygenAdj(ih, nO), owned));
  addIceHydrogens(ih, owned);
  const double tau = topoparam::jumpRotorTau90(ih, ih, 1.0, 1, 2);
  REQUIRE_FALSE(std::isfinite(tau));
  const auto [ownIds, zeros] = withoutMolecules(ih);
  for (const auto &frame : {ih, ownIds, zeros}) {
    // The next frame of a dump can list the same atoms in another order.
    REQUIRE_FALSE(std::isfinite(
        topoparam::jumpRotorTau90(frame, backwards(frame), 1.0, 1, 2)));
    // One water turns by half a circle, so its hydrogens change places.
    auto later = frame;
    const auto first = static_cast<std::size_t>(iceIhOxygens().nop);
    std::swap(later.pts[first].x, later.pts[first + 1].x);
    std::swap(later.pts[first].y, later.pts[first + 1].y);
    std::swap(later.pts[first].z, later.pts[first + 1].z);
    REQUIRE(topoparam::jumpRotorTau90(frame, later, 2.5, 1, 2) == 2.5);
    REQUIRE(topoparam::jumpRotorTau90(frame, backwards(later), 2.5, 1, 2) == 2.5);
  }
}

TEST_CASE("jumpRotorTau90 compares only a water that keeps its hydrogens",
          "[order_parameter]") {
  // The hydrogen between two oxygens goes from the first to the second. Neither
  // pair of hydrogens turns, and the axis of the second water would run from the
  // hydrogen that came to one of its own.
  auto before = makeCloud({{4.0, 5.0, 5.0}, {5.0, 5.0, 5.0}, {3.8, 5.9, 5.0},
                           {6.6, 5.0, 5.0}, {6.8, 5.9, 5.0}, {6.8, 4.1, 5.0}},
                          20.0);
  for (int i = 0; i < before.nop; i++) {
    auto &p = before.pts[static_cast<std::size_t>(i)];
    p.type = i % 3 == 0 ? 1 : 2;
    p.atomID = i + 1;
    p.molID = p.atomID;
  }
  auto after = before;
  after.pts[1].x = 5.6;
  REQUIRE_FALSE(std::isfinite(topoparam::jumpRotorTau90(before, after, 1.0, 1, 2)));
}

TEST_CASE("CHILL+ layerCubicity reproduces the literature I_sd string",
          "[order_parameter]") {
  // Four layers along z at 0, 3.7, 7.4, 11.1 in a 14.8 box: C H C H
  std::vector<std::array<double, 3>> coords;
  for (int k = 0; k < 4; k++) {
    coords.push_back({1.0, 1.0, k * 3.7});
    coords.push_back({2.0, 2.0, k * 3.7});
  }
  auto cloud = makeCloud(coords, 14.8);
  for (int i = 0; i < 8; i++) {
    cloud.pts[static_cast<std::size_t>(i)].iceType =
        (i / 2) % 2 == 0 ? molSys::atom_state_type::cubic
                         : molSys::atom_state_type::hexagonal;
  }
  const auto st = topoparam::layerCubicity(cloud, 2, 3.7);
  REQUIRE(st.sequence == "CHCH");
  REQUIRE_THAT(st.phiC, Catch::Matchers::WithinAbs(0.5, 1e-12));
  REQUIRE(st.phiC > 0.0);
  REQUIRE(st.phiC < 1.0);
}

TEST_CASE("TUM stacking uses ring planes and stays empty without basal rings",
          "[order_parameter]") {
  // Two disjoint six-rings stacked along z, marked basal. Their centroids
  // fall in two H layers. A five-ring (clathrate face) does not vote.
  auto cloud = makeCloud({{0, 0, 0}, {2, 0, 0}, {3, 1.5, 0},
                          {2, 3, 0}, {0, 3, 0}, {-1, 1.5, 0},
                          {0, 0, 7.4}, {2, 0, 7.4}, {3, 1.5, 7.4},
                          {2, 3, 7.4}, {0, 3, 7.4}, {-1, 1.5, 7.4},
                          {1, 1, 3.7}, {2, 1, 3.7}, {2.5, 2, 3.7},
                          {1.5, 2.8, 3.7}, {0.5, 2, 3.7}},
                         14.8);
  const std::vector<std::vector<int>> rings = {
      {0, 1, 2, 3, 4, 5}, {6, 7, 8, 9, 10, 11}, {12, 13, 14, 15, 16}};
  std::vector<bool> basal = {true, true, false};
  std::vector<bool> equatorial = {false, false, false};
  const auto tum = topoparam::tumLayerStack(cloud, rings, basal, equatorial, 2, 3.7);
  REQUIRE(tum.sequence.size() == 4);
  REQUIRE(tum.sequence[0] == 'H');
  REQUIRE(tum.sequence[2] == 'H');
  REQUIRE(tum.phiC == 0.0);
  // the five-ring is not a plane: no C letter
  REQUIRE(tum.sequence.find('C') == std::string::npos);

  // A clathrate 5-ring is not a stacking plane even if a caller flags it.
  std::vector<bool> flaggedFive = {true, true, true};
  const auto five = topoparam::tumLayerStack(cloud, rings, flaggedFive,
                                            equatorial, 2, 3.7);
  REQUIRE(five.sequence == tum.sequence);
  REQUIRE(five.phiC == 0.0);

  std::vector<bool> eq = {false, true, false};
  const auto mixed = topoparam::tumLayerStack(cloud, rings, basal, eq, 2, 3.7);
  REQUIRE(mixed.phiC > 0.0);
  REQUIRE(mixed.phiC < 1.0);
  REQUIRE(mixed.sequence.find('C') != std::string::npos);
  REQUIRE(mixed.sequence.find('H') != std::string::npos);
}

TEST_CASE("layers of a tilted cell lie between its faces", "[order_parameter]") {
  // Five layers of 3.7 A across z. The first two are cubic, the third is
  // hexagonal, the fourth holds one of each and the last has no ice.
  const double width = 3.7;
  std::vector<std::array<double, 3>> coords;
  for (int k = 0; k < 5; k++) {
    coords.push_back({1.0, 1.0, (k + 0.5) * width});
    coords.push_back({12.0, 7.0, (k + 0.3) * width});
  }
  auto cloud = makeCloud(coords, 5 * width);
  const auto cubic = molSys::atom_state_type::cubic;
  const auto hexagonal = molSys::atom_state_type::hexagonal;
  const auto water = molSys::atom_state_type::water;
  const molSys::atom_state_type state[10] = {cubic,     cubic, cubic,     cubic, hexagonal,
                                             hexagonal, cubic, hexagonal, water, water};
  for (int i = 0; i < 10; i++) {
    cloud.pts[static_cast<std::size_t>(i)].iceType = state[i];
  }
  REQUIRE(topoparam::layerCubicity(cloud, 2, width).sequence == "CCHM.");
  for (const auto &cell : dseams_test::kLeaningCells) {
    INFO(cell.name);
    const auto tilted = dseams_test::rewrittenCell(cloud, cell.rows);
    const auto stack = topoparam::layerCubicity(tilted, cell.axis, width);
    REQUIRE(stack.sequence == "CCHM.");
    REQUIRE(stack.cubicPerLayer == std::vector<int>{2, 2, 0, 1, 0});
    REQUIRE(stack.hexPerLayer == std::vector<int>{0, 0, 2, 1, 0});
  }
}

TEST_CASE("ring planes of a tilted cell lie between its faces", "[order_parameter]") {
  // Three hexagons across z. The lower face cuts the first: three of its atoms
  // are below and three above, and their mean is above.
  const double width = 3.7;
  const double height = 5 * width;
  const double corners[6][2] = {{0, 0}, {2, 0}, {3, 1.5}, {2, 3}, {0, 3}, {-1, 1.5}};
  const double heights[3][2] = {{0.4, -0.1}, {2.5 * width, 2.5 * width}, {3.4 * width, 3.6 * width}};
  std::vector<std::array<double, 3>> coords;
  std::vector<std::vector<int>> rings;
  for (const auto &z : heights) {
    std::vector<int> ring;
    for (int k = 0; k < 6; k++) {
      ring.push_back(static_cast<int>(coords.size()));
      coords.push_back({4.0 + corners[k][0], 6.0 + corners[k][1], z[k % 2]});
    }
    rings.push_back(ring);
  }
  auto cloud = makeCloud(coords, height);
  for (auto &p : cloud.pts) {
    p.z -= height * std::floor(p.z / height);
  }
  const std::vector<bool> basal = {true, false, true};
  const std::vector<bool> equatorial = {false, true, false};
  const auto upright = topoparam::tumLayerStack(cloud, rings, basal, equatorial, 2, width);
  REQUIRE(upright.sequence == "H.CH.");
  for (const auto &cell : dseams_test::kLeaningCells) {
    INFO(cell.name);
    const auto tilted = dseams_test::rewrittenCell(cloud, cell.rows);
    const auto stack =
        topoparam::tumLayerStack(tilted, rings, basal, equatorial, cell.axis, width);
    REQUIRE(stack.sequence == "H.CH.");
    REQUIRE(stack.cubicPerLayer == upright.cubicPerLayer);
    REQUIRE(stack.hexPerLayer == upright.hexPerLayer);
  }
}

TEST_CASE("ions stay off the type-filtered oxygen neighbour graph",
          "[order_parameter]") {
  auto cloud = makeCloud({{0, 0, 0}, {2.8, 0, 0}, {1.4, 2.4, 0},
                          {0, 0, 2.8}, {10, 10, 10}},
                         20.0);
  cloud.pts[4].type = 3;
  cloud.pts[4].atomID = 99;
  cloud.idIndexMap.clear();
  for (int i = 0; i < cloud.nop; i++) {
    cloud.idIndexMap[cloud.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  const auto nList = nneigh::kNearestNeighbourList(cloud, 4, 5.5, 1, true);
  REQUIRE(nList.size() == static_cast<std::size_t>(cloud.nop));
  REQUIRE(nList[4].size() == 1);
  REQUIRE(nList[4][0] == 99);
  for (int i = 0; i < 4; i++) {
    REQUIRE(std::find(nList[static_cast<std::size_t>(i)].begin(),
                      nList[static_cast<std::size_t>(i)].end(),
                      99) == nList[static_cast<std::size_t>(i)].end());
  }
}

TEST_CASE("normHeightPercent uses recovered lz not tilt",
          "[order_parameter]") {
  auto cloud = makeCloud({{0.0, 0.0, 0.0}});
  cloud.box = {61.0, 12.0, 50.0, 60.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  const double h = topoparam::normHeightPercent(cloud, 10, 2.5);
  REQUIRE_THAT(h, Catch::Matchers::WithinAbs(50.0, 1e-10));
}

TEST_CASE("projAreaSingleRing unwraps a wrapping rectangle",
          "[order_parameter]") {
  auto cloud = makeCloud(
      {{0.1, 0.1, 0.0}, {9.9, 0.1, 0.0}, {9.9, 0.9, 0.0}, {0.1, 0.9, 0.0}},
      10.0);
  std::vector<int> ring = {0, 1, 2, 3};
  const auto areas = topoparam::projAreaSingleRing(cloud, ring);
  REQUIRE_THAT(areas[0], Catch::Matchers::WithinAbs(0.16, 1e-9));
}

TEST_CASE("jumpRotorTau90 does not fire when a water crosses the box face",
          "[order_parameter]") {
  auto water = [](double ox, double h1x, double h2x) {
    auto cloud = makeCloud({{ox, 5.0, 5.0}, {h1x, 5.0, 5.0}, {h2x, 5.0, 5.0}},
                           10.0);
    cloud.pts[0].type = 1;
    cloud.pts[0].molID = 1;
    cloud.pts[1].type = 2;
    cloud.pts[1].molID = 1;
    cloud.pts[2].type = 2;
    cloud.pts[2].molID = 1;
    return cloud;
  };
  const auto f0 = water(5.0, 5.1, 4.9);
  const auto f1 = water(0.05, 0.15, 9.95);
  const double tau = topoparam::jumpRotorTau90(f0, f1, 1.0, 1, 2);
  REQUIRE_FALSE(std::isfinite(tau));
}
