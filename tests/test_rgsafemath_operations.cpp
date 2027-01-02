// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// Each analysis that takes its arithmetic from rgsafemath, against a closed
// form, a 40 digit value from mpmath, or the exact minimum image one pair at a
// time.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Geometry>
#include <bop.hpp>
#include <frame_fit.hpp>
#include <generic.hpp>
#include <image_row.hpp>
#include <interface_order.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <phase.hpp>
#include <pore.hpp>
#include <rdf.hpp>
#include <rdf2d.hpp>
#include <real_harmonics.hpp>
#include <smooth_cv.hpp>
#include <structure_desc.hpp>
#include <trajectory.hpp>
#include <vec3.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

constexpr double kUlp = std::numeric_limits<double>::epsilon();

class Draw {
public:
  double operator()() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1p-53;
  }

private:
  std::uint64_t state_ = 7;
};

// Sites of two types at random in a straight or a sheared cell.
Cloud scattered(int n, bool sheared) {
  Cloud cloud;
  cloud.nop = n;
  cloud.currentFrame = 1;
  const double lx = 17.0;
  const double ly = 19.0;
  const double lz = 23.0;
  const double xy = sheared ? 6.0 : 0.0;
  const double xz = sheared ? 4.0 : 0.0;
  const double yz = sheared ? 7.0 : 0.0;
  if (sheared) {
    cloud.box = {lx + xy + xz, ly + yz, lz, xy, xz, yz};
  } else {
    cloud.box = {lx, ly, lz};
  }
  cloud.boxLow = {0.0, 0.0, 0.0};
  Draw draw;
  for (int i = 0; i < n; ++i) {
    const double a = draw();
    const double b = draw();
    const double c = draw();
    molSys::Point<double> p{};
    p.x = lx * a + xy * b + xz * c;
    p.y = ly * b + yz * c;
    p.z = lz * c;
    p.type = 1 + i % 2;
    p.atomID = i + 1;
    p.molID = i + 1;
    p.inSlice = true;
    cloud.pts.push_back(p);
    cloud.idIndexMap[i + 1] = i;
  }
  return cloud;
}

// The squared nearest image over every lattice shift that can win.
long double nearestSq(const gen::FracBox &box, const molSys::Point<double> &p,
                      const molSys::Point<double> &q) {
  long double best = std::numeric_limits<long double>::infinity();
  for (int i = -4; i <= 4; ++i) {
    for (int j = -4; j <= 4; ++j) {
      for (int k = -3; k <= 3; ++k) {
        const long double x =
            static_cast<long double>(p.x) - q.x + i * static_cast<long double>(box.lx) +
            j * static_cast<long double>(box.xy) + k * static_cast<long double>(box.xz);
        const long double y = static_cast<long double>(p.y) - q.y +
                              j * static_cast<long double>(box.ly) +
                              k * static_cast<long double>(box.yz);
        const long double z =
            static_cast<long double>(p.z) - q.z + k * static_cast<long double>(box.lz);
        best = std::min(best, x * x + y * y + z * z);
      }
    }
  }
  return best;
}

template <class Run> auto onThreads(int threads, Run run) {
#ifdef _OPENMP
  const int before = omp_get_max_threads();
  omp_set_num_threads(threads);
  auto out = run();
  omp_set_num_threads(before);
  return out;
#else
  (void)threads;
  return run();
#endif
}

// The bits of a result on one thread and on seven.
template <class Run> void sameOnThreads(Run run) {
  REQUIRE(onThreads(1, run) == onThreads(7, run));
}

} // namespace

TEST_CASE("one spectrum gives the optimal map of either handedness", "[rgsafemath]") {
  // Source points are the three coordinate axes and their negatives,
  // with different lengths. A cyclic permutation acts on column vectors.
  for (double sign : {-1.0, 1.0}) {
    CAPTURE(sign);
    const double h[3][3] = {{0, 0, sign * 2}, {8, 0, 0}, {0, 18, 0}};
    const double expected[3][3] = {{0, 1, 0}, {0, 0, 1}, {sign, 0, 0}};
    double map[3][3];
    seams::fit::Spectrum(h).orthogonal(map);
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        REQUIRE_THAT(map[i][j], WithinAbs(expected[i][j], 2e-15));
      }
    }
  }
}

TEST_CASE("orthogonal fits recover known maps at both signs and across scales", "[rgsafemath]") {
  Draw draw;
  for (int sample = 0; sample < 512; ++sample) {
    // Three pairs of opposite points with distinct lengths. Form
    // the covariance of a known map independently of the solver.
    Eigen::Quaterniond q;
    for (int i = 0; i < 4; ++i) {
      q.coeffs()[i] = draw() - 0.5;
    }
    Eigen::Matrix3d expected = q.normalized().toRotationMatrix();
    if (sample % 2 == 0) {
      expected.row(0) *= -1.0;
    }
    for (int exponent : {0, -400, 400}) {
      CAPTURE(sample, exponent);
      double h[3][3];
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          h[i][j] = std::ldexp((i + 1) * expected(j, i), exponent);
        }
      }
      double map[3][3];
      seams::fit::Spectrum(h).orthogonal(map);
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          REQUIRE_THAT(map[i][j], WithinAbs(expected(i, j), 5e-15));
        }
      }
    }
  }
}

TEST_CASE("a planar shell takes the proper map on a tie", "[rgsafemath]") {
  const double h[3][3] = {{2, 0, 0}, {0, -1, 0}, {0, 0, 0}};
  double map[3][3];
  seams::fit::Spectrum(h).orthogonal(map);
  REQUIRE(map[0][0] == 1.0);
  REQUIRE(map[1][1] == -1.0);
  REQUIRE(map[2][2] == -1.0);
}

TEST_CASE("a thin shell retains its orientation below the precision of the trace",
          "[rgsafemath]") {
  for (int shift : {-400, 0, 400}) {
    const double scale = std::ldexp(1.0, shift);
    for (double sign : {1.0, -1.0}) {
      CAPTURE(shift, sign);
      const double thin = sign * scale * 0x1p-300;
      const double h[3][3] = {{2 * scale, 0, 0}, {0, scale, 0}, {0, 0, thin}};
      double map[3][3];
      seams::fit::Spectrum(h).orthogonal(map);
      REQUIRE(map[0][0] == 1.0);
      REQUIRE(map[1][1] == 1.0);
      REQUIRE(map[2][2] == sign);
    }
  }
}

TEST_CASE("cancellation in the determinant preserves the sign of the last bit",
          "[rgsafemath]") {
  const double step = 0x1p-52;
  // (1 + step)(1 - step) rounds to one. The exact minor is -step^2.
  for (double sign : {1.0, -1.0}) {
    CAPTURE(sign);
    const double h[3][3] = {{1 + step, 1, 0}, {1, 1 - step, 0}, {0, 0, sign}};
    double map[3][3];
    seams::fit::Spectrum(h).orthogonal(map);
    REQUIRE_THAT(rgsafemath::geometry::triple3(map[0], map[1], map[2]),
                 WithinAbs(-sign, 3e-15));
  }
}

TEST_CASE("three-vector products are within two units of the exact ones", "[rgsafemath]") {
  Draw draw;
  for (int k = 0; k < 2000; ++k) {
    std::array<double, 3> a;
    std::array<double, 3> b;
    long double sum = 0.0L;
    long double size = 0.0L;
    long double square = 0.0L;
    for (std::size_t i = 0; i < 3; ++i) {
      a[i] = 40.0 * draw() - 20.0;
      b[i] = 40.0 * draw() - 20.0;
      sum += static_cast<long double>(a[i]) * b[i];
      size += std::fabs(static_cast<long double>(a[i]) * b[i]);
      square += static_cast<long double>(a[i]) * a[i];
    }
    REQUIRE(std::fabs(seams::vec3::dot(a, b) - sum) <= 2.0L * kUlp * size);
    REQUIRE(std::fabs(seams::vec3::squared(a) - square) <= 2.0L * kUlp * square);
    REQUIRE(std::fabs(seams::vec3::norm(a) - std::sqrt(square)) <= 2.0L * kUlp * std::sqrt(square));
  }
}

TEST_CASE("inline wraps are the library floor and round", "[rgsafemath]") {
  Draw draw;
  std::vector<double> values = {0.0,
                                -0.0,
                                0.5,
                                -0.5,
                                1.5,
                                -1.5,
                                2.5,
                                -2.5,
                                1e15,
                                -1e15,
                                0x1p51,
                                -0x1p51,
                                0x1p60,
                                0.49999999999999994,
                                -0.49999999999999994,
                                1.0,
                                -1.0,
                                0x1p-1074};
  for (int k = 0; k < 4000; ++k) {
    values.push_back((draw() - 0.5) * std::exp2(60.0 * draw()));
    values.push_back(std::floor(values.back()) + 0.5);
  }
  for (const double v : values) {
    CAPTURE(v);
    REQUIRE(rgsafemath::floor_inline(v) == std::floor(v));
    REQUIRE(rgsafemath::round_inline(v) == std::round(v));
  }
}

TEST_CASE("a row of distances is the nearest image of every site", "[rgsafemath]") {
  const bool sheared = GENERATE_COPY(false, true);
  const Cloud cloud = scattered(300, sheared);
  const gen::ImageRow images(cloud);
  const auto xyz = gen::ImageRow::pack(cloud);
  std::vector<double> row(cloud.pts.size());
  std::vector<double> near(cloud.pts.size());
  const double reach = 5.0 * 5.0;
  for (std::size_t i = 0; i < 20; ++i) {
    REQUIRE(images.squared(&xyz[3 * i], xyz.data(), row.size(), row.data()));
    REQUIRE(images.squared(&xyz[3 * i], xyz.data(), near.size(), near.data(), reach));
    for (std::size_t j = 0; j < row.size(); ++j) {
      const auto exact = static_cast<double>(nearestSq(images.box(), cloud.pts[i], cloud.pts[j]));
      REQUIRE_THAT(row[j], WithinAbs(exact, 1e-13 * (1.0 + exact)));
      if (exact <= reach) {
        REQUIRE_THAT(near[j], WithinAbs(exact, 1e-13 * (1.0 + exact)));
      } else {
        REQUIRE(near[j] > reach);
      }
    }
  }
}

TEST_CASE("searches over rows find what the pairs give", "[rgsafemath]") {
  const bool sheared = GENERATE_COPY(false, true);
  const Cloud cloud = scattered(160, sheared);
  const gen::FracBox box = gen::makeFracBox(cloud);
  const auto n = static_cast<std::size_t>(cloud.nop);

  const double rcut = 6.0;
  const auto density = phase::localDensity(cloud, rcut);
  const auto pairs = rdf::partialRdf(cloud, 1, 2, 8.0, 40);
  std::vector<int> counted(40, 0);
  double least4 = 0.0;
  double least5 = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < n; ++i) {
    std::vector<long double> row;
    int inside = 0;
    for (std::size_t j = 0; j < n; ++j) {
      if (i == j) {
        continue;
      }
      const long double d2 = nearestSq(box, cloud.pts[i], cloud.pts[j]);
      inside += d2 < static_cast<long double>(rcut) * rcut ? 1 : 0;
      row.push_back(d2);
      const long double d = std::sqrt(d2);
      if (cloud.pts[i].type == 1 && cloud.pts[j].type == 2 && d < 8.0L) {
        counted[static_cast<std::size_t>(d / 0.2L)] += 1;
      }
    }
    const double ball = 4.0 / 3.0 * std::numbers::pi * rcut * rcut * rcut;
    // The site itself is one of the count or none of it, for every site alike.
    const double self = density[i] * ball - inside;
    REQUIRE_THAT(self, WithinAbs(std::round(self), 1e-9));
    std::sort(row.begin(), row.end());
    least4 = std::max(least4, static_cast<double>(std::sqrt(row[3])));
    least5 = std::min(least5, static_cast<double>(std::sqrt(row[4])));
  }
  REQUIRE(pairs.count == counted);

  for (const auto &[i, j, r] : nneigh::nearestUnlike(cloud, 1, 2)) {
    long double best = std::numeric_limits<long double>::infinity();
    for (const auto &q : cloud.pts) {
      if (q.type == 2) {
        best = std::min(best, nearestSq(box, cloud.pts[static_cast<std::size_t>(i)], q));
      }
    }
    REQUIRE_THAT(r, WithinRel(static_cast<double>(std::sqrt(best)), 1e-14));
  }
}

TEST_CASE("orders over rows are the orders over every partner", "[rgsafemath]") {
  const bool sheared = GENERATE_COPY(false, true);
  const Cloud cloud = scattered(120, sheared);
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::vector<int> all(static_cast<std::size_t>(cloud.nop));
  std::iota(all.begin(), all.end(), 0);
  const auto q = topoparam::tetrahedralOrder(cloud, all, all,
                                             topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  const double cutoff = 5.0;
  const auto lsi = topoparam::localStructureIndex(cloud, all, all, cutoff);
  for (std::size_t i = 0; i < all.size(); ++i) {
    struct Bond {
      double r;
      std::array<double, 3> d;
    };
    std::vector<Bond> bonds;
    for (std::size_t j = 0; j < all.size(); ++j) {
      if (j != i) {
        const auto d = gen::fracDelta(box, cloud.pts[i].x, cloud.pts[i].y, cloud.pts[i].z,
                                      cloud.pts[j].x, cloud.pts[j].y, cloud.pts[j].z);
        bonds.push_back({std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), d});
      }
    }
    std::sort(bonds.begin(), bonds.end(), [](const Bond &a, const Bond &b) { return a.r < b.r; });
    double sum = 0.0;
    for (std::size_t a = 0; a < 3; ++a) {
      for (std::size_t b = a + 1; b < 4; ++b) {
        const double c = (bonds[a].d[0] * bonds[b].d[0] + bonds[a].d[1] * bonds[b].d[1] +
                          bonds[a].d[2] * bonds[b].d[2]) /
                         (bonds[a].r * bonds[b].r);
        sum += (c + 1.0 / 3.0) * (c + 1.0 / 3.0);
      }
    }
    REQUIRE_THAT(q[i], WithinAbs(1.0 - 0.375 * sum, 1e-13));

    std::vector<double> gaps;
    for (std::size_t k = 0; k + 1 < bonds.size() && bonds[k].r <= cutoff; ++k) {
      gaps.push_back(bonds[k + 1].r - bonds[k].r);
    }
    if (std::isfinite(lsi[i]) && !gaps.empty()) {
      const double mean =
          std::accumulate(gaps.begin(), gaps.end(), 0.0) / static_cast<double>(gaps.size());
      double spread = 0.0;
      for (const double gap : gaps) {
        spread += (gap - mean) * (gap - mean);
      }
      REQUIRE_THAT(lsi[i], WithinAbs(spread / static_cast<double>(gaps.size()), 1e-13));
    }
  }
}

TEST_CASE("F4 is cos 3 phi at 40 digits", "[rgsafemath]") {
  const std::vector<std::vector<int>> nList = {{1, 4}, {2}, {3}, {4, 1}, {5}, {6}};
  const std::vector<std::array<double, 2>> table = {{0.1, 0.95533648912560601964},
                                                    {0.7, -0.50484610459985745162},
                                                    {1.3, -0.72593230420014012937},
                                                    {2.2, 0.95023259195852946622},
                                                    {3.0, -0.91113026188467698837}};
  for (const auto &[phi, cos3] : table) {
    Cloud cloud;
    cloud.nop = 6;
    cloud.box = {50.0, 50.0, 50.0};
    cloud.boxLow = {0.0, 0.0, 0.0};
    const double at[6][3] = {
        {0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {3, 0, 0}, {3, std::cos(phi), std::sin(phi)}, {2, 0, 0}};
    for (int i = 0; i < 6; ++i) {
      molSys::Point<double> p{};
      p.x = at[i][0];
      p.y = at[i][1];
      p.z = at[i][2];
      p.type = i % 3 == 0 ? 1 : 2;
      p.molID = 1 + i / 3;
      p.atomID = i + 1;
      p.inSlice = true;
      cloud.pts.push_back(p);
      cloud.idIndexMap[i + 1] = i;
    }
    REQUIRE_THAT(topoparam::rodgerF4(cloud, nList, 1, 2)[0], WithinAbs(cos3, 1e-14));
  }
}

TEST_CASE("real harmonics obey the addition theorem", "[rgsafemath]") {
  Draw draw;
  for (int l = 1; l <= 8; ++l) {
    seams::harmonics::RealRow harmonics(l);
    const auto width = static_cast<std::size_t>(2 * l + 1);
    std::vector<double> first(width);
    std::vector<double> second(width);
    for (int k = 0; k < 200; ++k) {
      const std::array<double, 3> a = {draw() - 0.5, draw() - 0.5, draw() - 0.5};
      const std::array<double, 3> b = {draw() - 0.5, draw() - 0.5, draw() - 0.5};
      REQUIRE(harmonics(a, first.data()));
      REQUIRE(harmonics(b, second.data()));
      const long double c = static_cast<long double>(seams::vec3::dot(a, b)) /
                            (static_cast<long double>(seams::vec3::norm(a)) * seams::vec3::norm(b));
      long double low = 1.0L;
      long double legendre = c;
      for (int n = 1; n < l; ++n) {
        const long double next = ((2 * n + 1) * c * legendre - n * low) / (n + 1);
        low = legendre;
        legendre = next;
      }
      double got = 0.0;
      for (std::size_t m = 0; m < width; ++m) {
        got += first[m] * second[m];
      }
      const double scale = (2.0 * l + 1.0) / (4.0 * std::numbers::pi);
      REQUIRE_THAT(got, WithinAbs(scale * static_cast<double>(legendre), 4e-14 * scale));
    }
    REQUIRE_FALSE(harmonics({0.0, 0.0, 0.0}, first.data()));
  }
}

TEST_CASE("F4 does not depend on the unit of length", "[rgsafemath]") {
  // Eighth powers of these lengths are finite, and twelfth powers are not.
  const auto scaled = [](double unit) {
    Cloud cloud;
    const double at[6][3] = {{0.0, 0.0, 0.0},   {0.9, 0.3, -0.2},  {-0.4, 0.8, 0.3},
                             {2.7, 0.4, 0.5},   {3.3, -0.4, 0.6},  {3.1, 0.7, 1.3}};
    for (int i = 0; i < 6; ++i) {
      molSys::Point<double> p{};
      p.x = unit * at[i][0];
      p.y = unit * at[i][1];
      p.z = unit * at[i][2];
      p.type = i % 3 == 0 ? 2 : 1;
      p.atomID = i + 1;
      p.molID = 1 + i / 3;
      cloud.pts.push_back(p);
      cloud.idIndexMap[p.atomID] = i;
    }
    cloud.nop = 6;
    return topoparam::rodgerF4(cloud, {{1, 4}, {2}, {3}, {4, 1}, {5}, {6}}, 2, 1);
  };
  const auto one = scaled(1.0);
  REQUIRE(std::isfinite(one[0]));
  for (const double unit : {0x1p-100, 0x1p-60, 0x1p60, 0x1p100}) {
    CAPTURE(unit);
    const auto got = scaled(unit);
    REQUIRE(got[0] == one[0]);
    REQUIRE(got[3] == one[3]);
  }
}

namespace {

// Thirteen sites of an fcc crystal: one site and its nearest twelve.
Cloud cluster(std::vector<double> box) {
  Cloud cloud;
  cloud.box = std::move(box);
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const auto add = [&](double x, double y, double z) {
    molSys::Point<double> p{};
    // The cluster lies across the lower faces along x and y.
    p.x = x < -0.5 && cloud.box.size() == 3 ? x + cloud.box[0] : x;
    p.y = y < -0.5 && cloud.box.size() == 3 ? y + cloud.box[1] : y;
    p.z = z;
    p.type = 1;
    p.inSlice = true;
    p.atomID = cloud.nop;
    p.molID = cloud.nop;
    cloud.idIndexMap[p.atomID] = cloud.nop++;
    cloud.pts.push_back(p);
  };
  add(0.0, 0.0, 20.0);
  for (const double a : {-2.0, 2.0}) {
    for (const double b : {-2.0, 2.0}) {
      add(a, b, 20.0);
      add(a, 0.0, 20.0 + b);
      add(0.0, a, 20.0 + b);
    }
  }
  return cloud;
}

std::vector<std::vector<int>> clusterRows() {
  const Cloud cloud = cluster({});
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    auto &row = rows[static_cast<std::size_t>(i)];
    row.push_back(i);
    for (int j = 0; j < cloud.nop; ++j) {
      if (j != i && gen::periodicDistSq(cloud, i, j) < 9.0) {
        row.push_back(j);
      }
    }
  }
  return rows;
}

} // namespace

TEST_CASE("a cluster without a cell is the cluster in a wide cell", "[rgsafemath]") {
  // The second box has two edges, and its cluster crosses both. The third is
  // tilted and repeats along no axis.
  const std::vector<double> edges =
      GENERATE(std::vector<double>{}, std::vector<double>{64.0, 64.0, 0.0},
               std::vector<double>{64.0, 64.0, 0.0, 2.0, 0.0, 0.0});
  CAPTURE(edges);
  const auto rows = clusterRows();
  Cloud open = cluster(edges);
  Cloud wide = cluster({64.0, 64.0, 64.0});

  for (const auto route : {chill::SoapRoute::component, chill::SoapRoute::angle}) {
    const auto got = chill::soapSpectrumBy(route, open, 0, rows, 4, 6, 5.0);
    const auto want = chill::soapSpectrumBy(route, wide, 0, rows, 4, 6, 5.0);
    REQUIRE(got.size() == want.size());
    REQUIRE(std::accumulate(got.begin(), got.end(), 0.0) > 1.0);
    for (std::size_t k = 0; k < got.size(); ++k) {
      CAPTURE(k);
      REQUIRE_THAT(got[k], WithinAbs(want[k], 1e-12));
    }
  }

  const auto hits = chill::classifyTemplates(open, rows);
  REQUIRE(hits[0].kind == chill::CrystalKind::fcc);
  REQUIRE_THAT(hits[0].rmsd, WithinAbs(0.0, 1e-12));

  std::vector<int> offsets = {0};
  std::vector<int> cols;
  for (const auto &row : rows) {
    cols.insert(cols.end(), row.begin() + 1, row.end());
    offsets.push_back(static_cast<int>(cols.size()));
  }
  chill::getCorrel(open, rows, false);
  chill::getCorrel(wide, rows, false);
  const auto sameBonds = [&] {
    double total = 0.0;
    for (std::size_t i = 0; i < open.pts.size(); ++i) {
      REQUIRE(open.pts[i].iceType == wide.pts[i].iceType);
      REQUIRE(open.pts[i].c_ij.size() == wide.pts[i].c_ij.size());
      for (std::size_t k = 0; k < open.pts[i].c_ij.size(); ++k) {
        CAPTURE(i, k);
        REQUIRE_THAT(open.pts[i].c_ij[k].c_value,
                     WithinAbs(wide.pts[i].c_ij[k].c_value, 1e-12));
        total += std::fabs(open.pts[i].c_ij[k].c_value);
      }
    }
    REQUIRE(total > 1.0);
  };
  sameBonds();
  REQUIRE(chill::chillPlusFromCsr(open, offsets, cols) ==
          chill::chillPlusFromCsr(wide, offsets, cols));
  sameBonds();
}

TEST_CASE("a cell whose squared edges underflow keeps its cutoff", "[rgsafemath]") {
  const bool sheared = GENERATE(false, true);
  const double edge = 1e-170;
  Cloud cloud;
  cloud.box = sheared ? std::vector<double>{1.25 * edge, edge, edge, 0.25 * edge, 0.0, 0.0}
                      : std::vector<double>{edge, edge, edge};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 4;
  for (int i = 0; i < 4; ++i) {
    molSys::Point<double> p{};
    p.x = 0.25 * edge * i;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = i + 1;
    p.inSlice = true;
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  const auto pairs = [&](double cutoff) {
    std::size_t n = 0;
    for (const auto &row : nneigh::neighListO(cutoff, cloud, 1)) {
      n += row.size() - 1;
    }
    return n;
  };
  REQUIRE(pairs(0.1 * edge) == 0);
  REQUIRE(pairs(2.0 * edge) == 12);
}

TEST_CASE("the length of three edges has the range of its result", "[rgsafemath]") {
  for (const double unit : {0x1p-1060, 0x1p-600, 1.0, 0x1p600, 0x1p1020}) {
    CAPTURE(unit);
    REQUIRE(seams::vec3::safeNorm({2.0 * unit, 3.0 * unit, 6.0 * unit}) == 7.0 * unit);
  }
}

TEST_CASE("a clipped disk has its closed area", "[rgsafemath]") {
  const std::vector<std::array<double, 2>> square = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
  REQUIRE_THAT(pore::clippedDiskArea(square, 0.5, 2.0, 4.0),
               WithinRel(0.78539816339744830962, 1e-14));
  REQUIRE_THAT(pore::clippedDiskArea(square, 1.05, 2.0, 4.0),
               WithinRel(3.3778158868087418329, 1e-14));
  REQUIRE_THAT(pore::clippedDiskArea(square, 1.2, 2.0, 4.0),
               WithinRel(3.8036445231404326153, 1e-14));
  REQUIRE_THAT(pore::clippedDiskArea(square, 1.4, 2.0, 4.0),
               WithinRel(3.999189142735847056, 1e-14));
}

TEST_CASE("the pore centre is the circular mean of its wall", "[rgsafemath]") {
  // A wall of two atoms at fractions 0.1 and 0.3 along the pore has its mean
  // at 0.2 by symmetry.
  Cloud cloud = scattered(2, false);
  cloud.pts[0].type = 1;
  cloud.pts[1].type = 1;
  cloud.pts[0].z = 0.1 * cloud.box[2];
  cloud.pts[1].z = 0.3 * cloud.box[2];
  const auto frame = pore::poreFrame(cloud, 1, 2, nullptr, nullptr);
  REQUIRE_THAT(frame.centre_frac[2], WithinAbs(0.2, 1e-15));
}

TEST_CASE("the rational switch at 40 digits", "[rgsafemath]") {
  const auto soft = smooth::makeSwitch(2.9, 0.0, 12, 24, 5.0, 6.0);
  const double soft_table[4][3] = {{2.0, 0.98855580722291741435, -0.067879339372581338547},
                                   {2.8, 0.60374544445069666749, -1.025300926095974623},
                                   {3.1, 0.30996209950687798816, -0.82794424403677260623},
                                   {4.7, 0.0030358563546070632715, -0.0077275913126840557899}};
  for (const auto &row : soft_table) {
    double slope = 0.0;
    REQUIRE_THAT(soft(row[0], slope), WithinRel(row[1], 4e-15));
    REQUIRE_THAT(slope, WithinRel(row[2], 4e-15));
  }
  const auto hard = smooth::makeSwitch(2.9, 0.0, 100, 1100, 5.0, 6.0);
  double slope = 0.0;
  REQUIRE_THAT(hard(3.0, slope), WithinRel(1.8274841110234298134e-15, 1e-12));
  REQUIRE_THAT(hard(3.5, slope), WithinRel(2.1377334147810544511e-82, 1e-12));
}

TEST_CASE("the near switch retains the division remainder", "[rgsafemath]") {
  // Evaluate 1 / (1 + (2r - 5)^6) as a rational at these binary64
  // distances. The last entry lies just beyond a rounding midpoint.
  const auto sw = smooth::makeSwitch(0.5, 2.5, 6, 12, 3.3, 3.5);
  const double table[][2] = {{0x1.6ee978d4fdf3ap+1, 0x1.bb4000fdcc321p-1},
                             {0x1.6ee978d4fdf3bp+1, 0x1.bb4000fdcc319p-1},
                             {0x1.6ee978d4fdf3cp+1, 0x1.bb4000fdcc311p-1}};
  for (const auto &row : table) {
    double slope = 0.0;
    CAPTURE(row[0]);
    REQUIRE(sw(row[0], slope) == row[1]);
    REQUIRE(sw.evaluate(row[0], nullptr) == row[1]);
  }
}

TEST_CASE("the far side of the switch takes a power that is rounded once", "[rgsafemath]") {
  // (0.5 / (r - 2.5))^6 as a rational, rounded to double. The product of
  // rounded squares gives another last bit at each of these distances.
  const auto sw = smooth::makeSwitch(0.5, 2.5, 6, 12, 3.3, 3.5);
  const double table[4][2] = {{3.0625, 0.33032882425953103},
                              {3.125, 0.20769737842908578},
                              {3.25, 0.08070617906683476},
                              {3.3, 0.056251777556170834}};
  for (const auto &row : table) {
    double slope = 0.0;
    CAPTURE(row[0]);
    REQUIRE(sw(row[0], slope) == row[1]);
  }
}

TEST_CASE("cell edges from angles at 40 digits", "[rgsafemath]") {
  std::array<double, 6> edges{};
  REQUIRE(nneigh::edgesFromLengthsAngles(5.0, 7.0, 9.0, 75.0, 82.0, 118.0, edges));
  const double want[6] = {5.0,
                          6.1806331500124885942,
                          8.2772905297158786282,
                          -3.2863009395012354317,
                          1.252557908640588997,
                          3.3041731450058338746};
  for (std::size_t k = 0; k < 6; ++k) {
    REQUIRE_THAT(edges[k], WithinRel(want[k], 1e-15));
  }
  REQUIRE(nneigh::edgesFromLengthsAngles(4.0, 4.0, 4.0, 90.0, 90.0, 60.0, edges));
  REQUIRE(edges[3] == 2.0);
  REQUIRE(edges[4] == 0.0);
  REQUIRE(edges[5] == 0.0);
}

TEST_CASE("a uniform drift has its displacement in closed form", "[rgsafemath]") {
  constexpr std::size_t kAtoms = 700;
  const double axis[3] = {1.0, 2.0, 2.0};
  const double step[3] = {0.5, -0.25, 0.75};
  // The step along the unit axis is (0.5 - 0.5 + 1.5) / 3.
  const double along = 0.5;
  const double square = 0.875;
  traj::MsdAccumulator msd(kAtoms, 0, 1, 1.0, axis);
  Draw draw;
  std::vector<double> start(3 * kAtoms);
  for (double &x : start) {
    x = std::floor(1024.0 * draw()) / 64.0;
  }
  for (int t = 0; t < 9; ++t) {
    std::vector<double> now = start;
    for (std::size_t i = 0; i < now.size(); ++i) {
      now[i] += t * step[i % 3];
    }
    REQUIRE(msd.push(now.data(), kAtoms));
  }
  std::vector<double> lag, all, axial, lateral;
  std::vector<std::size_t> origins;
  msd.curve(lag, all, axial, lateral, origins);
  for (std::size_t k = 1; k < lag.size(); ++k) {
    const auto t2 = static_cast<double>(k * k);
    REQUIRE_THAT(all[k], WithinRel(square * t2, 1e-14));
    REQUIRE_THAT(axial[k], WithinRel(along * along * t2, 1e-14));
    REQUIRE_THAT(lateral[k], WithinRel((square - along * along) * t2, 1e-14));
  }
}

TEST_CASE("vectors that turn together have the cosine correlation", "[rgsafemath]") {
  constexpr std::size_t kVectors = 600;
  traj::ReorientationAccumulator turn(kVectors, 0, 1, 1.0);
  for (int t = 0; t < 7; ++t) {
    std::vector<double> now(3 * kVectors, 0.0);
    for (std::size_t i = 0; i < kVectors; ++i) {
      if (i % 5 == 4) {
        continue; // no direction
      }
      const double angle = 0.3 * t + 0.01 * static_cast<double>(i);
      now[3 * i] = 2.0 * std::cos(angle);
      now[3 * i + 1] = 2.0 * std::sin(angle);
    }
    REQUIRE(turn.push(now.data(), kVectors));
  }
  std::vector<double> lag, c1, c2;
  std::vector<std::size_t> origins;
  turn.curve(lag, c1, c2, origins);
  for (std::size_t k = 0; k < lag.size(); ++k) {
    const double c = std::cos(0.3 * static_cast<double>(k));
    REQUIRE_THAT(c1[k], WithinAbs(c, 2e-14));
    REQUIRE_THAT(c2[k], WithinAbs(1.5 * c * c - 0.5, 4e-14));
  }
}

TEST_CASE("batched analyses do not depend on the thread count", "[rgsafemath]") {
  const bool sheared = GENERATE_COPY(false, true);
  const Cloud cloud = scattered(400, sheared);
  std::vector<int> all(static_cast<std::size_t>(cloud.nop));
  std::iota(all.begin(), all.end(), 0);
  sameOnThreads([&] { return phase::localDensity(cloud, 6.0); });
  sameOnThreads([&] { return rdf::partialRdf(cloud, 1, 2, 8.0, 40).g; });
  sameOnThreads([&] { return rdf2::sampleRDF_AA(cloud, 7.0, 0.1, 70); });
  sameOnThreads([&] { return nneigh::nearestUnlike(cloud, 1, 2); });
  sameOnThreads([&] { return nneigh::shellSeparation(cloud, 4, 1); });
  sameOnThreads([&] {
    return topoparam::tetrahedralOrder(cloud, all, all,
                                       topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  });
  sameOnThreads([&] { return topoparam::localStructureIndex(cloud, all, all, 5.0); });
  sameOnThreads([&] { return chill::steinhardtQlVoronoi(cloud, 6.0, 6).ql; });
  for (const auto route : {chill::SoapRoute::component, chill::SoapRoute::angle}) {
    sameOnThreads([&] {
      std::vector<double> values(chill::packedSoapWidth(4, 4) * all.size());
      chill::writePackedSoap(cloud, 4, 4, 5.0, 0.5, values.data(), route);
      return values;
    });
  }
}
