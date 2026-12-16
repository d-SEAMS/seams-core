#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <vector>

namespace {

molSys::PointCloud<molSys::Point<double>, double> bccCloud(int cells) {
  const double origin = -0.31;
  const double length = 7.438 * static_cast<double>(cells) / 6.0;
  const double step = length / static_cast<double>(cells);
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {length, length, length};
  cloud.boxLow = {origin, origin, origin};
  int id = 0;
  for (int iz = 0; iz < cells; ++iz) {
    for (int iy = 0; iy < cells; ++iy) {
      for (int ix = 0; ix < cells; ++ix) {
        const double x = origin + ix * step;
        const double y = origin + iy * step;
        const double z = origin + iz * step;
        const std::array<std::array<double, 3>, 2> sites = {{
            {x, y, z},
            {x + 0.5 * step, y + 0.5 * step, z + 0.5 * step},
        }};
        for (const auto &site : sites) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = 0;
          p.x = site[0];
          p.y = site[1];
          p.z = site[2];
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id;
          ++id;
        }
      }
    }
  }
  cloud.nop = id;
  return cloud;
}

void require_close(double got, double want) {
  const double scale = std::max(1.0, std::abs(want));
  REQUIRE_THAT(got, Catch::Matchers::WithinAbs(want, 1e-12 * scale));
}

} // namespace

TEST_CASE("a 16-atom body-centred cell has 560 projected triangles", "[coverage][bcc]") {
  auto cloud = bccCloud(2);
  REQUIRE(cloud.nop == 16);
  constexpr double cutoff = 3.5;
  const double sheet = cloud.box[0] * cloud.box[1];
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols, false));

  const auto streamed = topoparam::primitiveRingCoverage(cloud, offsets, cols, 6);
  // Every triple of K_16 is one chordless triangle, and each triangle is
  // emitted once, from its lowest index. C(16, 3) = 560.
  REQUIRE(streamed.n3 == 560);
  REQUIRE(streamed.n4 == 0);
  REQUIRE(streamed.n5 == 0);
  REQUIRE(streamed.n6 == 0);

  double bruteXY = 0.0;
  double bruteXZ = 0.0;
  double bruteYZ = 0.0;
  for (int i = 0; i < cloud.nop; ++i) {
    for (int j = i + 1; j < cloud.nop; ++j) {
      for (int k = j + 1; k < cloud.nop; ++k) {
        const auto area = topoparam::projAreaSingleRing(cloud, {i, j, k});
        bruteXY += area[0];
        bruteXZ += area[1];
        bruteYZ += area[2];
      }
    }
  }
  require_close(streamed.xy, bruteXY);
  require_close(streamed.xz, bruteXZ);
  require_close(streamed.yz, bruteYZ);

  const auto rings = primitive::ringNetwork(offsets, cols, 6);
  REQUIRE(static_cast<int>(rings.size()) == 560);
  const auto listed = topoparam::calcCoverageArea(cloud, rings, sheet);
  const auto viaCutoff = topoparam::calcCoverageArea(cloud, cutoff, 6, sheet);
  require_close(viaCutoff[0], listed[0]);
  require_close(viaCutoff[1], listed[1]);
  require_close(viaCutoff[2], listed[2]);
  require_close(streamed.xy / sheet * 100.0, listed[0]);
  require_close(streamed.xz / sheet * 100.0, listed[1]);
  require_close(streamed.yz / sheet * 100.0, listed[2]);
}

TEST_CASE("body-centred rings of size 3 to 6 keep their projected area", "[coverage][bcc]") {
  auto cloud = bccCloud(3);
  constexpr double cutoff = 1.6;
  const double sheet = cloud.box[0] * cloud.box[1];
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols, false));
  const auto streamed = topoparam::primitiveRingCoverage(cloud, offsets, cols, 6);
  const auto rings = primitive::ringNetwork(offsets, cols, 6);
  std::int64_t n3 = 0;
  std::int64_t n4 = 0;
  std::int64_t n5 = 0;
  std::int64_t n6 = 0;
  double bruteXY = 0.0;
  double bruteXZ = 0.0;
  double bruteYZ = 0.0;
  for (const auto &ring : rings) {
    if (ring.size() == 3) {
      ++n3;
    } else if (ring.size() == 4) {
      ++n4;
    } else if (ring.size() == 5) {
      ++n5;
    } else if (ring.size() == 6) {
      ++n6;
    }
    const auto area = topoparam::projAreaSingleRing(cloud, ring);
    bruteXY += area[0];
    bruteXZ += area[1];
    bruteYZ += area[2];
  }
  REQUIRE(streamed.n3 == n3);
  REQUIRE(streamed.n4 == n4);
  REQUIRE(streamed.n5 == n5);
  REQUIRE(streamed.n6 == n6);
  REQUIRE(n3 == 702);
  REQUIRE(n4 == 486);
  REQUIRE(n5 == 2592);
  REQUIRE(n6 == 1764);
  require_close(streamed.xy, bruteXY);
  require_close(streamed.xz, bruteXZ);
  require_close(streamed.yz, bruteYZ);
  const auto listed = topoparam::calcCoverageArea(cloud, rings, sheet);
  require_close(streamed.xy / sheet * 100.0, listed[0]);
  require_close(streamed.xz / sheet * 100.0, listed[1]);
  require_close(streamed.yz / sheet * 100.0, listed[2]);
}

TEST_CASE("a dense cutoff frame streams the same rings the stored list holds", "[coverage][bcc]") {
  auto cloud = bccCloud(6);
  REQUIRE(cloud.nop == 432);
  constexpr double cutoff = 2.75;
  constexpr int depth = 4;
  const double sheet = cloud.box[0] * cloud.box[1];
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols, false));
  int maxDegree = 0;
  for (int i = 0; i < cloud.nop; ++i) {
    maxDegree = std::max(maxDegree,
                         offsets[static_cast<std::size_t>(i) + 1] -
                             offsets[static_cast<std::size_t>(i)]);
  }
  REQUIRE(maxDegree > 64);

  const auto rings = primitive::ringNetwork(offsets, cols, depth);
  std::int64_t counts[7] = {0, 0, 0, 0, 0, 0, 0};
  for (const auto &ring : rings) {
    ++counts[ring.size()];
  }
  const auto streamed = topoparam::primitiveRingCoverage(cloud, offsets, cols, depth);
  REQUIRE(streamed.n3 == counts[3]);
  REQUIRE(streamed.n4 == counts[4]);
  REQUIRE(streamed.n5 == 0);
  REQUIRE(streamed.n6 == 0);
  REQUIRE(counts[3] == 240192);
  REQUIRE(counts[4] == 1147608);
  const auto listed = topoparam::calcCoverageArea(cloud, rings, sheet);
  const auto stored = topoparam::calcCoverageArea(cloud, cutoff, depth, sheet);
  REQUIRE(stored == listed);

  const auto forced = topoparam::calcCoverageArea(cloud, cutoff, depth, sheet, 0);
  const double scale = 100.0 / sheet;
  REQUIRE(forced[0] == streamed.xy * scale);
  REQUIRE(forced[1] == streamed.xz * scale);
  REQUIRE(forced[2] == streamed.yz * scale);
  require_close(forced[0], listed[0]);
  require_close(forced[1], listed[1]);
  require_close(forced[2], listed[2]);
}

TEST_CASE("streaming coverage rejects invalid boxes and non-monotone CSR", "[coverage][bcc]") {
  auto cloud = bccCloud(2);
  std::vector<int> offsets = {0, 2, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2};
  std::vector<int> cols = {1, 2};
  REQUIRE_THROWS_AS(topoparam::primitiveRingCoverage(cloud, offsets, cols, 6),
                    std::invalid_argument);

  cloud.box = {0.0, 0.0, 0.0};
  std::vector<int> emptyOffsets(static_cast<std::size_t>(cloud.nop) + 1, 0);
  std::vector<int> emptyCols;
  REQUIRE_THROWS_AS(topoparam::primitiveRingCoverage(cloud, emptyOffsets, emptyCols, 6),
                    std::invalid_argument);
}
