#include <bop.hpp>
#include <chill_offload.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <seams_input.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include <catch2/catch_test_macros.hpp>

TEST_CASE("specialized CHILL+ matches host getCorrelPlus on mixed TIP4P",
          "[chill][offload]") {
  molSys::PointCloud<molSys::Point<double>, double> host;
  host = sinp::readLammpsTrjO("traj/exampleTraj.lammpstrj", 1, host, 2);
  REQUIRE(host.nop > 0);
  auto nList = nneigh::kNearestNeighbourList(host, 4, 5.5, 2, true);
  auto specCloud = host;
  chill::getCorrelPlus(host, nList, false);
  chill::getIceTypePlusNoPrint(host, nList, false);
  const auto spec = chill::specializedChillPlus(specCloud, nList);
  UNSCOPED_INFO("usedDevice=" << spec.usedDevice);
  REQUIRE(spec.iceType.size() == static_cast<std::size_t>(host.nop));
  int mismatch = 0;
  for (int i = 0; i < host.nop; i++) {
    if (spec.iceType[static_cast<std::size_t>(i)] !=
        static_cast<int>(host.pts[static_cast<std::size_t>(i)].iceType)) {
      ++mismatch;
    }
  }
  REQUIRE(mismatch == 0);
}

TEST_CASE("specialized CHILL+ matches host on primitive hexagonal triclinic Ice Ih",
          "[chill][offload][triclinic]") {
  // Primitive hexagonal Ice Ih supercell (3x3x2, 72 oxygen sites) with tilt xy = -0.5 * lx.
  const double bond = 2.75;
  const double a = bond * std::sqrt(8.0 / 3.0);
  const double cLat = bond * (8.0 / 3.0);
  const int nx = 3;
  const int ny = 3;
  const int nz = 2;
  const double lx = nx * a;
  const double ly = ny * a * std::sqrt(3.0) * 0.5;
  const double lz = nz * cLat;
  const double xy = -0.5 * ny * a;
  const double xloBound = std::min(0.0, xy);
  const double xhiBound = lx + std::max(0.0, xy);

  const double basis[4][3] = {
      {1.0 / 3.0, 2.0 / 3.0, 1.0 / 16.0},
      {2.0 / 3.0, 1.0 / 3.0, 9.0 / 16.0},
      {1.0 / 3.0, 2.0 / 3.0, 7.0 / 16.0},
      {2.0 / 3.0, 1.0 / 3.0, 15.0 / 16.0},
  };

  molSys::PointCloud<molSys::Point<double>, double> host;
  host.box = {xhiBound - xloBound, ly, lz, xy, 0.0, 0.0};
  host.boxLow = {xloBound, 0.0, 0.0};
  host.currentFrame = 1;
  int id = 1;
  for (int ix = 0; ix < nx; ++ix) {
    for (int iy = 0; iy < ny; ++iy) {
      for (int iz = 0; iz < nz; ++iz) {
        for (int b = 0; b < 4; ++b) {
          const double fa = (ix + basis[b][0]) / nx;
          const double fb = (iy + basis[b][1]) / ny;
          const double fc = (iz + basis[b][2]) / nz;
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          p.x = lx * fa + xy * fb;
          p.y = ly * fb;
          p.z = lz * fc;
          host.idIndexMap[id] = static_cast<int>(host.pts.size());
          host.pts.push_back(p);
          ++id;
        }
      }
    }
  }
  host.nop = static_cast<int>(host.pts.size());
  REQUIRE(host.nop == 72);

  const auto nList = nneigh::neighListO(3.5, host, 1);
  auto specCloud = host;
  const auto hRes = chill::hostChillPlus(host, nList);
  const auto sRes = chill::specializedChillPlus(specCloud, nList);
  REQUIRE(hRes.iceType.size() == 72);
  REQUIRE(sRes.iceType.size() == 72);

  int mismatch = 0;
  for (int i = 0; i < host.nop; ++i) {
    const auto u = static_cast<std::size_t>(i);
    REQUIRE(hRes.iceType[u] == static_cast<int>(molSys::atom_state_type::hexagonal));
    if (sRes.iceType[u] != hRes.iceType[u]) {
      ++mismatch;
    }
  }
  REQUIRE(mismatch == 0);
}

TEST_CASE("specialized CHILL+ matches host on a bond close to the z axis", "[chill][offload]") {
  // Four bonds in a cone around z, the first of them 1e-8 off the axis. The
  // second opens away from it until its correlation passes -0.8. The tilt of
  // the first moves the angle where that happens by a few 1e-9.
  const std::vector<std::vector<int>> rows = {{1, 2, 3, 4, 5}, {2, 1}, {3, 1}, {4, 1}, {5, 1}};
  const auto centre = [&rows](double angle, bool specialized) {
    const auto bond = [](double length, double polar, double azimuth) {
      return std::array<double, 3>{length * std::sin(polar) * std::cos(azimuth),
                                   length * std::sin(polar) * std::sin(azimuth),
                                   length * std::cos(polar)};
    };
    const std::array<std::array<double, 3>, 5> at = {{{0.0, 0.0, 0.0},
                                                      {2.0e-8, 0.0, 2.0},
                                                      bond(2.1, angle, 0.0),
                                                      bond(2.2, 0.2, 2.0),
                                                      bond(2.3, 0.2, 4.0)}};
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    cloud.box = {20.0, 20.0, 20.0};
    cloud.boxLow = {0.0, 0.0, 0.0};
    cloud.currentFrame = 1;
    cloud.nop = static_cast<int>(at.size());
    for (const auto &r : at) {
      molSys::Point<double> p;
      p.type = 1;
      p.atomID = static_cast<int>(cloud.pts.size()) + 1;
      p.molID = p.atomID;
      p.x = 10.0 + r[0];
      p.y = 10.0 + r[1];
      p.z = 10.0 + r[2];
      cloud.idIndexMap[p.atomID] = static_cast<int>(cloud.pts.size());
      cloud.pts.push_back(p);
    }
    const auto result = specialized ? chill::specializedChillPlus(cloud, rows)
                                    : chill::hostChillPlus(cloud, rows);
    return result.iceType[0];
  };

  const int cubic = static_cast<int>(molSys::atom_state_type::cubic);
  const int water = static_cast<int>(molSys::atom_state_type::water);
  double narrow = 0.2;
  double wide = 0.5;
  REQUIRE(centre(narrow, false) == cubic);
  REQUIRE(centre(wide, false) == water);
  for (int step = 0; step < 50; ++step) {
    const double middle = 0.5 * (narrow + wide);
    (centre(middle, false) == cubic ? narrow : wide) = middle;
  }
  CHECK(centre(narrow - 1.0e-10, true) == cubic);
  CHECK(centre(wide + 1.0e-10, true) == water);
}

TEST_CASE("specialized CHILL+ matches host where the bonds of a shell cancel", "[chill][offload]") {
  // On a square lattice every atom has two pairs of opposite bonds. Their
  // harmonics of odd degree sum to rounding noise, which is no correlation.
  // Four bonds without one are eclipsed, as in a clathrate.
  constexpr int kSide = 4;
  constexpr double kSpacing = 3.0;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {kSide * kSpacing, kSide * kSpacing, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  cloud.nop = kSide * kSide;
  for (int k = 0; k < cloud.nop; ++k) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = k + 1;
    p.molID = p.atomID;
    p.x = kSpacing * (k % kSide);
    p.y = kSpacing * (k / kSide);
    p.z = 10.0;
    cloud.idIndexMap[p.atomID] = k;
    cloud.pts.push_back(p);
  }
  const auto rows = nneigh::neighListO(3.5, cloud, 1);
  auto copy = cloud;
  const std::vector<int> want(static_cast<std::size_t>(cloud.nop),
                              static_cast<int>(molSys::atom_state_type::clathrate));
  CHECK(chill::hostChillPlus(cloud, rows).iceType == want);
  CHECK(chill::specializedChillPlus(copy, rows).iceType == want);
}
