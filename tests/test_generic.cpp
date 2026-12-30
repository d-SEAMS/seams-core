#include "fresh_temp.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <generic.hpp>
#include <mol_sys.hpp>
#include <ozaki.hpp>

#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

// Helper to build a simple 2-atom cloud for distance tests
static molSys::PointCloud<molSys::Point<double>, double>
makeTwoAtomCloud(double x0, double y0, double z0, double x1, double y1,
                 double z1, double boxLen = 10.0) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {boxLen, boxLen, boxLen};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;

  molSys::Point<double> p0;
  p0.type = 1;
  p0.atomID = 0;
  p0.molID = 0;
  p0.x = x0;
  p0.y = y0;
  p0.z = z0;

  molSys::Point<double> p1;
  p1.type = 1;
  p1.atomID = 1;
  p1.molID = 1;
  p1.x = x1;
  p1.y = y1;
  p1.z = z1;

  cloud.pts.push_back(p0);
  cloud.pts.push_back(p1);
  cloud.nop = 2;
  cloud.idIndexMap[0] = 0;
  cloud.idIndexMap[1] = 1;
  return cloud;
}

// -- periodicDist tests --

TEST_CASE("periodicDist for atoms within the same image", "[generic]") {
  auto cloud = makeTwoAtomCloud(1.0, 0.0, 0.0, 4.0, 0.0, 0.0);
  double d = gen::periodicDist(cloud, 0, 1);
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(3.0, 1e-10));
}

TEST_CASE("periodicDist across periodic boundary", "[generic]") {
  auto cloud = makeTwoAtomCloud(0.5, 0.0, 0.0, 9.5, 0.0, 0.0);
  double d = gen::periodicDist(cloud, 0, 1);
  // Periodic distance should be 1.0
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(1.0, 1e-10));
}

TEST_CASE("periodicDist for identical atoms is zero", "[generic]") {
  auto cloud = makeTwoAtomCloud(3.0, 4.0, 5.0, 3.0, 4.0, 5.0);
  double d = gen::periodicDist(cloud, 0, 1);
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("periodicDist wraps unfolded coordinates more than a box apart",
          "[generic]") {
  // 16 apart in a 10 box: the nearest image is 4, not the 6 of one wrap.
  auto cloud = makeTwoAtomCloud(1.0, 2.0, 3.0, 17.0, -18.0, 3.5);
  REQUIRE_THAT(gen::periodicDist(cloud, 0, 1),
               Catch::Matchers::WithinAbs(std::sqrt(16.0 + 0.0 + 0.25), 1e-12));
  const auto dr = gen::relDistFromPoint(cloud, 0, 17.0, -18.0, 3.5);
  REQUIRE_THAT(dr[0], Catch::Matchers::WithinAbs(4.0, 1e-12));
  REQUIRE_THAT(dr[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
}

TEST_CASE("an axis without a positive edge has no periodic image", "[generic]") {
  // Twelve apart along x, three along y and four along z.
  auto cloud = makeTwoAtomCloud(1.0, 1.0, 1.0, 13.0, 4.0, 5.0);
  struct Cell {
    std::vector<double> box;
    std::array<double, 3> want;
  };
  const std::vector<Cell> cells = {
      {{}, {-12.0, -3.0, -4.0}},
      {{10.0, 10.0, 0.0}, {-2.0, -3.0, -4.0}},
      {{0.0, 10.0, 6.0}, {-12.0, -3.0, 2.0}},
      // A lattice needs three edges, so a tilted box with one missing has none.
      {{15.0, 10.0, 0.0, 5.0, 0.0, 0.0}, {-12.0, -3.0, -4.0}},
      {{15.0, 0.0, 10.0, 5.0, 0.0, 0.0}, {-12.0, -3.0, -4.0}},
  };
  for (std::size_t c = 0; c < cells.size(); ++c) {
    INFO("cell " << c);
    const auto &want = cells[c].want;
    cloud.box = cells[c].box;
    cloud.boxLow = cloud.box.empty() ? std::vector<double>{} : std::vector<double>{0.0, 0.0, 0.0};
    const auto &second = cloud.pts[1];
    const auto image =
        gen::triclinicMinImage(cloud, 1.0, 1.0, 1.0, second.x, second.y, second.z);
    const auto fromPoint = gen::relDistFromPoint(cloud, 0, second.x, second.y, second.z);
    for (std::size_t k = 0; k < 3; ++k) {
      INFO("axis " << k);
      CHECK_THAT(image[k], Catch::Matchers::WithinAbs(want[k], 1e-12));
      CHECK_THAT(fromPoint[k], Catch::Matchers::WithinAbs(want[k], 1e-12));
    }
    const double wantSq = want[0] * want[0] + want[1] * want[1] + want[2] * want[2];
    CHECK_THAT(gen::periodicDistSq(cloud, 0, 1), Catch::Matchers::WithinAbs(wantSq, 1e-12));
    const int other = 1;
    double batch = -1.0;
    gen::batchPeriodicDistSq(cloud, 0, &other, 1, &batch);
    CHECK_THAT(batch, Catch::Matchers::WithinAbs(wantSq, 1e-12));
  }
}

// -- distance tests (no PBC) --

TEST_CASE("distance without PBC", "[generic]") {
  auto cloud = makeTwoAtomCloud(0.0, 0.0, 0.0, 3.0, 4.0, 0.0);
  double d = gen::distance(cloud, 0, 1);
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(5.0, 1e-10));
}

TEST_CASE("distance across box edge does NOT wrap", "[generic]") {
  auto cloud = makeTwoAtomCloud(0.5, 0.0, 0.0, 9.5, 0.0, 0.0);
  double d = gen::distance(cloud, 0, 1);
  // Without PBC, distance is 9.0
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(9.0, 1e-10));
}

// -- relDist tests --

TEST_CASE("relDist returns signed relative distances with PBC", "[generic]") {
  auto cloud = makeTwoAtomCloud(1.0, 2.0, 3.0, 4.0, 5.0, 6.0);
  auto dr = gen::relDist(cloud, 0, 1);

  REQUIRE_THAT(dr[0], Catch::Matchers::WithinAbs(-3.0, 1e-10));
  REQUIRE_THAT(dr[1], Catch::Matchers::WithinAbs(-3.0, 1e-10));
  REQUIRE_THAT(dr[2], Catch::Matchers::WithinAbs(-3.0, 1e-10));
}

TEST_CASE("relDist wraps across boundary", "[generic]") {
  auto cloud = makeTwoAtomCloud(0.5, 0.0, 0.0, 9.5, 0.0, 0.0);
  auto dr = gen::relDist(cloud, 0, 1);

  // 0.5 - 9.5 = -9.0, which is < -5.0, so wrap: -9.0 + 10.0 = 1.0
  REQUIRE_THAT(dr[0], Catch::Matchers::WithinAbs(1.0, 1e-10));
}

// -- tokenizer tests --

TEST_CASE("tokenizer splits whitespace-delimited string", "[generic]") {
  auto tokens = gen::tokenizer("hello world foo");
  REQUIRE(tokens.size() == 3);
  REQUIRE(tokens[0] == "hello");
  REQUIRE(tokens[1] == "world");
  REQUIRE(tokens[2] == "foo");
}

TEST_CASE("tokenizer on empty string returns empty vector", "[generic]") {
  auto tokens = gen::tokenizer("");
  REQUIRE(tokens.empty());
}

TEST_CASE("tokenizerDouble parses doubles from string", "[generic]") {
  auto tokens = gen::tokenizerDouble("1.5 2.7 3.14");
  REQUIRE(tokens.size() == 3);
  REQUIRE_THAT(tokens[0], Catch::Matchers::WithinAbs(1.5, 1e-10));
  REQUIRE_THAT(tokens[2], Catch::Matchers::WithinAbs(3.14, 1e-10));
}

TEST_CASE("tokenizerInt parses ints from string", "[generic]") {
  auto tokens = gen::tokenizerInt("10 20 30");
  REQUIRE(tokens.size() == 3);
  REQUIRE(tokens[0] == 10);
  REQUIRE(tokens[2] == 30);
}

// -- calcMedian tests --

TEST_CASE("calcMedian of odd-length vector", "[generic]") {
  std::vector<double> v = {5.0, 1.0, 3.0};
  double m = gen::calcMedian(&v);
  REQUIRE_THAT(m, Catch::Matchers::WithinAbs(3.0, 1e-10));
}

TEST_CASE("calcMedian of even-length vector", "[generic]") {
  std::vector<double> v = {1.0, 2.0, 3.0, 4.0};
  double m = gen::calcMedian(&v);
  REQUIRE_THAT(m, Catch::Matchers::WithinAbs(2.5, 1e-10));
}

TEST_CASE("calcMedian of single element", "[generic]") {
  std::vector<double> v = {42.0};
  double m = gen::calcMedian(&v);
  REQUIRE_THAT(m, Catch::Matchers::WithinAbs(42.0, 1e-10));
}

// -- file_exists tests --

TEST_CASE("file_exists returns true for existing file", "[generic]") {
  // /dev/null always exists on unix
  REQUIRE(gen::file_exists("/dev/null"));
}

TEST_CASE("file_exists returns false for nonexistent file", "[generic]") {
  REQUIRE_FALSE(gen::file_exists("missing/this_file_should_not_exist_12345.xyz"));
}

// -- radDeg tests --

TEST_CASE("radDeg converts pi to 180 degrees", "[generic]") {
  double deg = gen::radDeg(gen::pi);
  REQUIRE_THAT(deg, Catch::Matchers::WithinAbs(180.0, 1e-10));
}

TEST_CASE("radDeg converts 0 to 0 degrees", "[generic]") {
  REQUIRE_THAT(gen::radDeg(0.0), Catch::Matchers::WithinAbs(0.0, 1e-10));
}

// -- avgVector tests --

TEST_CASE("avgVector divides each component by neigh count", "[generic]") {
  std::vector<std::complex<double>> v = {{4.0, 2.0}, {6.0, 0.0}, {0.0, 8.0}};
  auto avg = gen::avgVector(v, 1, 2); // l=1 -> 2*1+1=3 components, neigh=2

  REQUIRE_THAT(avg[0].real(), Catch::Matchers::WithinAbs(2.0, 1e-10));
  REQUIRE_THAT(avg[0].imag(), Catch::Matchers::WithinAbs(1.0, 1e-10));
  REQUIRE_THAT(avg[1].real(), Catch::Matchers::WithinAbs(3.0, 1e-10));
  REQUIRE_THAT(avg[2].imag(), Catch::Matchers::WithinAbs(4.0, 1e-10));
}

TEST_CASE("avgVector with zero neighbours returns original", "[generic]") {
  std::vector<std::complex<double>> v = {{1.0, 2.0}, {3.0, 4.0}, {5.0, 6.0}};
  auto avg = gen::avgVector(v, 1, 0);

  REQUIRE_THAT(avg[0].real(), Catch::Matchers::WithinAbs(1.0, 1e-10));
  REQUIRE_THAT(avg[2].imag(), Catch::Matchers::WithinAbs(6.0, 1e-10));
}

// -- compareByAtomID tests --

TEST_CASE("prettyPrintYoda does not crash", "[generic]") {
  auto cloud = makeTwoAtomCloud(1.0, 0.0, 0.0, 4.0, 0.0, 0.0);
  cloud.boxLow = {0.0, 0.0, 0.0};

  std::string outFile = dseams_test::freshFile("dseams_test_prettyprint.dat").string();
  int ret = gen::prettyPrintYoda(cloud, outFile);
  REQUIRE(ret == 0);
}

TEST_CASE("compareByAtomID sorts points by atomID", "[generic]") {
  molSys::Point<double> a, b;
  a.atomID = 5;
  b.atomID = 3;

  REQUIRE_FALSE(gen::compareByAtomID(a, b)); // 5 < 3 is false
  REQUIRE(gen::compareByAtomID(b, a));       // 3 < 5 is true
}

// -- getAverageWithoutOutliers regression tests --

TEST_CASE("getAverageWithoutOutliers does not crash when all values are outliers",
          "[generic]") {
  // Use an even-sized vector where all values are identical.
  // IQR=0, fences equal the value, so no outliers.
  std::vector<double> v = {1.0, 1.0, 1.0, 1.0};
  double avg = gen::getAverageWithoutOutliers(v);
  REQUIRE_THAT(avg, Catch::Matchers::WithinAbs(1.0, 1e-10));
}

TEST_CASE("getAverageWithoutOutliers handles odd length and empty input",
          "[generic]") {
  REQUIRE(gen::getAverageWithoutOutliers({}) == 0.0);
  REQUIRE_THAT(gen::getAverageWithoutOutliers({2.0}),
               Catch::Matchers::WithinAbs(2.0, 1e-10));
  REQUIRE_THAT(gen::getAverageWithoutOutliers({1.0, 2.0, 3.0}),
               Catch::Matchers::WithinAbs(2.0, 1e-10));
}

TEST_CASE("prism quartiles and means stay finite near the binary64 limit", "[generic]") {
  const double hi = std::numeric_limits<double>::max();
  std::vector<double> pair{hi, hi};
  REQUIRE(gen::calcMedian(&pair) == hi);
  REQUIRE(gen::getAverageWithoutOutliers({hi, hi, hi, hi}) == hi);
  REQUIRE(gen::getAverageWithoutOutliers({hi, hi / 2, hi / 2, hi / 2, hi / 2, hi / 2}) ==
          hi / 2);
}

TEST_CASE("a discarded extreme cannot rescale the retained prism measurements", "[generic]") {
  const double hi = std::numeric_limits<double>::max();
  const double tiny = std::numeric_limits<double>::denorm_min();
  REQUIRE(gen::getAverageWithoutOutliers({tiny, tiny, tiny, tiny, tiny, hi}) == tiny);
  REQUIRE(gen::getAverageWithoutOutliers({tiny, tiny, 2 * tiny, 3 * tiny, 3 * tiny, hi}) ==
          2 * tiny);
  REQUIRE(gen::getAverageWithoutOutliers({-hi, -hi, hi, hi}) == 0.0);
}

TEST_CASE("the selected reduction applies to the retained prism measurements", "[generic]") {
  using seams::product::Reduction;
  const auto saved = seams::product::reduction();
  const std::vector<double> values{-1e20, -1e16, 1.0, 1e16, 1e20};
  seams::product::setReduction(Reduction::Neumaier);
  const auto compensated = gen::getAverageWithoutOutliers(values);
  seams::product::setReduction(Reduction::Repro);
  const auto reproducible = gen::getAverageWithoutOutliers(values);
  seams::product::setReduction(saved);
  REQUIRE(compensated == 0.2);
  REQUIRE(reproducible == 0.2);
}

TEST_CASE("getAverageWithoutOutliers normal case with outlier excluded",
          "[generic]") {
  // {1, 2, 3, 4, 5, 100} -- 100 is an outlier
  // Sorted: {1,2,3,4,5,100}. Median=(3+4)/2=3.5
  // Lower half: {1,2,3}, Q1=2. Upper half: {4,5,100}, Q3=5
  // IQR=3, fences: 2-4.5=-2.5 and 5+4.5=9.5
  // So 100 excluded, avg of {1,2,3,4,5} = 3.0
  std::vector<double> v = {1.0, 2.0, 3.0, 4.0, 5.0, 100.0};
  double avg = gen::getAverageWithoutOutliers(v);
  REQUIRE_THAT(avg, Catch::Matchers::WithinAbs(3.0, 1e-10));
}

// -- eigenVecAngle regression tests --

TEST_CASE("eigenVecAngle does not produce NaN for nearly parallel vectors",
          "[generic]") {
  // Two nearly identical vectors -- dot/(|a|*|b|) may slightly exceed 1.0
  std::vector<double> a = {1.0, 0.0, 0.0};
  std::vector<double> b = {1.0, 1e-16, 0.0};
  double angle = gen::eigenVecAngle(a, b);
  REQUIRE_FALSE(std::isnan(angle));
  REQUIRE_THAT(angle, Catch::Matchers::WithinAbs(0.0, 1e-10));
}

TEST_CASE("eigenVecAngle does not produce NaN for antiparallel vectors",
          "[generic]") {
  std::vector<double> a = {1.0, 0.0, 0.0};
  std::vector<double> b = {-1.0, 0.0, 0.0};
  double angle = gen::eigenVecAngle(a, b);
  REQUIRE_FALSE(std::isnan(angle));
  REQUIRE_THAT(angle, Catch::Matchers::WithinAbs(gen::pi, 1e-10));
}

TEST_CASE("bond angles retain small rotations and tolerate extreme magnitudes",
          "[generic][angle]") {
  constexpr double small = 1e-12;
  REQUIRE_THAT(gen::eigenVecAngle({1.0, 0.0, 0.0}, {1.0, small, 0.0}),
               Catch::Matchers::WithinRel(std::atan(small), 1e-13));
  REQUIRE_THAT(gen::angle3({1.0, 0.0, 0.0}, {-1.0, small, 0.0}),
               Catch::Matchers::WithinAbs(gen::pi - std::atan(small), 1e-15));
  const double hi = std::numeric_limits<double>::max();
  const double lo = std::numeric_limits<double>::denorm_min();
  REQUIRE_THAT(gen::angle3({hi, hi, 0.0}, {lo, -lo, 0.0}),
               Catch::Matchers::WithinAbs(gen::pi / 2.0, 1e-15));
  REQUIRE(std::isnan(gen::angle3({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0})));
  REQUIRE(std::isnan(gen::eigenVecAngle({1.0, 0.0}, {1.0, 0.0, 0.0})));
}

TEST_CASE("relDist mixed image disagrees with span wrap", "[generic]") {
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
  const auto dr = gen::relDist(cloud, 0, 1);
  REQUIRE_THAT(dr[0], Catch::Matchers::WithinAbs(4.5, 1e-10));
  REQUIRE_THAT(dr[1], Catch::Matchers::WithinAbs(1.160254037844386, 1e-10));
  REQUIRE_THAT(dr[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  // Independent-axis wrap of i-j uses bound spans, not the (0,-1,0) image.
  std::array<double, 3> span = {0.5 - 1.0, 0.5 - 8.0, 1.0 - 1.0};
  for (size_t k = 0; k < 3; k++) {
    span[k] -= cloud.box[k] * std::round(span[k] / cloud.box[k]);
  }
  REQUIRE(std::abs(dr[0] - span[0]) > 1.0);
  double x0, y0, z0, x1, y1, z1;
  REQUIRE(gen::unwrappedCoordShift(cloud, 0, 1, &x0, &y0, &z0, &x1, &y1,
                                   &z1) == 0);
  REQUIRE_THAT(x0, Catch::Matchers::WithinAbs(0.5, 1e-12));
  REQUIRE_THAT(y0, Catch::Matchers::WithinAbs(0.5, 1e-12));
  REQUIRE_THAT(z0, Catch::Matchers::WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(x1, Catch::Matchers::WithinAbs(-4.0, 1e-10));
  REQUIRE_THAT(y1, Catch::Matchers::WithinAbs(-0.660254037844386, 1e-10));
  REQUIRE_THAT(z1, Catch::Matchers::WithinAbs(1.0, 1e-12));
}

TEST_CASE("relDistFromPoint matches relDist and keeps -L/2", "[generic]") {
  auto cloud = makeTwoAtomCloud(0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 10.0);
  const auto drPair = gen::relDist(cloud, 0, 1);
  const auto drPt =
      gen::relDistFromPoint(cloud, 0, cloud.pts[1].x, cloud.pts[1].y,
                            cloud.pts[1].z);
  REQUIRE_THAT(drPair[0], Catch::Matchers::WithinAbs(-5.0, 1e-12));
  REQUIRE_THAT(drPt[0], Catch::Matchers::WithinAbs(-5.0, 1e-12));
  REQUIRE_THAT(drPt[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(drPt[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(gen::unWrappedDistFromPoint(cloud, 0, {5.0, 0.0, 0.0}),
               Catch::Matchers::WithinAbs(5.0, 1e-12));
}

TEST_CASE("formatDumpBox prints tilt when box.size() is 6", "[generic]") {
  REQUIRE(gen::formatDumpBox({10.0, 11.0, 12.0}) == "10 11 12");
  const auto tilted =
      gen::formatDumpBox({15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0});
  std::istringstream ts(tilted);
  double x = 0.0, y = 0.0, z = 0.0, xy = 0.0, xz = 0.0, yz = 0.0;
  std::string xyl, xzl, yzl;
  REQUIRE(static_cast<bool>(ts >> x >> y >> z >> xyl >> xy >> xzl >> xz >> yzl >>
                            yz));
  REQUIRE(xyl == "xy");
  REQUIRE(xzl == "xz");
  REQUIRE(yzl == "yz");
  REQUIRE_THAT(x, Catch::Matchers::WithinAbs(15.0, 1e-12));
  REQUIRE_THAT(y, Catch::Matchers::WithinAbs(8.660254037844386, 1e-5));
  REQUIRE_THAT(z, Catch::Matchers::WithinAbs(10.0, 1e-12));
  REQUIRE_THAT(xy, Catch::Matchers::WithinAbs(5.0, 1e-12));
  REQUIRE_THAT(xz, Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(yz, Catch::Matchers::WithinAbs(0.0, 1e-12));
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.4, -0.2};
  cloud.boxLow = {1.0, 2.0, 3.0};
  std::ostringstream os;
  gen::writeDumpBoxBounds(os, cloud);
  std::istringstream hs(os.str());
  std::string item, boxw, bounds, a, b, c, p1, p2, p3;
  REQUIRE(static_cast<bool>(hs >> item >> boxw >> bounds >> a >> b >> c >> p1 >>
                            p2 >> p3));
  REQUIRE(item == "ITEM:");
  REQUIRE(boxw == "BOX");
  REQUIRE(bounds == "BOUNDS");
  REQUIRE(a == "xy");
  REQUIRE(b == "xz");
  REQUIRE(c == "yz");
  REQUIRE(p1 == "pp");
  double xlo = 0.0, xhi = 0.0, xyt = 0.0;
  double ylo = 0.0, yhi = 0.0, xzt = 0.0;
  double zlo = 0.0, zhi = 0.0, yzt = 0.0;
  REQUIRE(static_cast<bool>(hs >> xlo >> xhi >> xyt >> ylo >> yhi >> xzt >> zlo >>
                            zhi >> yzt));
  REQUIRE_THAT(xlo, Catch::Matchers::WithinAbs(1.0, 1e-12));
  REQUIRE_THAT(xhi, Catch::Matchers::WithinAbs(16.0, 1e-12));
  REQUIRE_THAT(xyt, Catch::Matchers::WithinAbs(5.0, 1e-12));
  REQUIRE_THAT(ylo, Catch::Matchers::WithinAbs(2.0, 1e-12));
  REQUIRE_THAT(yhi, Catch::Matchers::WithinAbs(10.660254037844386, 1e-3));
  REQUIRE_THAT(xzt, Catch::Matchers::WithinAbs(0.4, 1e-12));
  REQUIRE_THAT(zlo, Catch::Matchers::WithinAbs(3.0, 1e-12));
  REQUIRE_THAT(zhi, Catch::Matchers::WithinAbs(13.0, 1e-12));
  REQUIRE_THAT(yzt, Catch::Matchers::WithinAbs(-0.2, 1e-12));
}

TEST_CASE("sheared a-image pair has periodicDistSq 0.25", "[generic]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  const double coords[2][3] = {{0.2, 0.1, 1.0}, {9.7, 0.1, 1.0}};
  for (int i = 0; i < 2; i++) {
    molSys::Point<double> pt;
    pt.x = coords[i][0];
    pt.y = coords[i][1];
    pt.z = coords[i][2];
    cloud.pts.push_back(pt);
  }
  const int jatom[1] = {1};
  double distSq[1] = {-1.0};
  gen::batchPeriodicDistSq(cloud, 0, jatom, 1, distSq);
  REQUIRE_THAT(gen::periodicDistSq(cloud, 0, 1),
               Catch::Matchers::WithinAbs(0.25, 1e-9));
  REQUIRE_THAT(distSq[0], Catch::Matchers::WithinAbs(0.25, 1e-9));
}

TEST_CASE("extreme skew pair uses the Selling image", "[generic]") {
  // a=(1,0,0), b=(0.99,0.01,0), c=(0,0,1). The bound spans are the
  // dump box. v0.1.2's Minkowski image of this pair squares to 0.1586.
  // The pull-request tip's Selling image squares to 0.0968.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {1.99, 0.01, 1.0, 0.99, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> origin;
  molSys::Point<double> far;
  far.x = -0.74;
  far.y = -0.82;
  far.z = 0.0;
  cloud.pts.push_back(origin);
  cloud.pts.push_back(far);
  const double r2 = gen::periodicDistSq(cloud, 0, 1);
  REQUIRE(r2 + 1e-8 < 0.1586);
  REQUIRE_THAT(r2, Catch::Matchers::WithinAbs(0.0968, 1e-12));
  const int jatom[1] = {1};
  double distSq[1] = {-1.0};
  gen::batchPeriodicDistSq(cloud, 0, jatom, 1, distSq);
  REQUIRE_THAT(distSq[0], Catch::Matchers::WithinAbs(r2, 1e-12));
}

TEST_CASE("x-elongated batches refine the linked minimum image", "[generic]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {10006.0, 12.0, 12.0, 3.0, 3.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> guest;
  guest.x = 5000.0;
  guest.y = 0.0;
  guest.z = 0.0;
  molSys::Point<double> framework;
  framework.x = 0.0;
  framework.y = 0.0;
  framework.z = 0.0;
  cloud.pts = {guest, framework};

  double reference = std::numeric_limits<double>::infinity();
  for (int j = -500; j <= 500; ++j) {
    for (int k = -500; k <= 500; ++k) {
      const double shiftedX = 5000.0 + 3.0 * j + 3.0 * k;
      const double i = std::round(-shiftedX / 10000.0);
      const double x = shiftedX + i * 10000.0;
      const double y = 12.0 * j;
      const double z = 12.0 * k;
      reference = std::min(reference, x * x + y * y + z * z);
    }
  }
  const int jatom[1] = {1};
  double distSq[1] = {-1.0};
  gen::batchPeriodicDistSq(cloud, 0, jatom, 1, distSq);
  REQUIRE_THAT(distSq[0], Catch::Matchers::WithinAbs(reference, 1e-8));
#ifdef SEAMS_HAS_MINIMAGE
  const auto frame = gen::makeCellFrame(cloud);
  REQUIRE(frame.ok);
  REQUIRE_THAT(gen::euclideanDistSq(frame, 0, 1),
               Catch::Matchers::WithinAbs(reference, 1e-8));
#endif
}

TEST_CASE("an undecided nearest image keeps a usable distance", "[generic]") {
  // b is 1e7 copies of a plus a vector of length 0.001. Half of that
  // vector is a tie that minimage reports as undecided. minimage keeps
  // its candidate, and the squared distance is 2.5e-7.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {1.0 + 1.0e7, 0.001, 1.0, 1.0e7, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  molSys::Point<double> origin;
  molSys::Point<double> half;
  half.y = 5.0e-4;
  cloud.pts = {origin, half};
  const double want = 2.5e-7;
  const double r2 = gen::periodicDistSq(cloud, 0, 1);
  REQUIRE_THAT(r2, Catch::Matchers::WithinAbs(want, 1e-18));
#ifdef SEAMS_HAS_MINIMAGE
  const auto frame = gen::makeCellFrame(cloud);
  REQUIRE(frame.ok);
  REQUIRE_THAT(gen::euclideanDistSq(frame, 0, 1),
               Catch::Matchers::WithinAbs(want, 1e-18));
  double dr[3] = {std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::quiet_NaN()};
  REQUIRE(gen::euclideanDelta(cloud, 0.0, 5.0e-4, 0.0, 0.0, 0.0, 0.0, dr));
  const double linked = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
  REQUIRE_THAT(linked, Catch::Matchers::WithinAbs(want, 1e-18));
#endif
}

TEST_CASE("hex-prism body diagonal is the Euclidean image", "[generic]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 2;
  const double ly = 8.660254037844386;
  const double body[3] = {10.0 * 0.49 + 5.0 * 0.49, ly * 0.49, 10.0 * 0.49};
  molSys::Point<double> origin;
  molSys::Point<double> diag;
  diag.x = body[0];
  diag.y = body[1];
  diag.z = body[2];
  cloud.pts.push_back(origin);
  cloud.pts.push_back(diag);
  const double frac2 = body[0] * body[0] + body[1] * body[1] + body[2] * body[2];
  const double r2 = gen::periodicDistSq(cloud, 0, 1);
  REQUIRE(r2 + 1e-8 < frac2);
  const int jatom[1] = {1};
  double distSq[1] = {-1.0};
  gen::batchPeriodicDistSq(cloud, 0, jatom, 1, distSq);
  REQUIRE_THAT(distSq[0], Catch::Matchers::WithinAbs(r2, 1e-12));
  const auto dr = gen::relDistFromPoint(cloud, 1, 0.0, 0.0, 0.0);
  const double dr2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
  REQUIRE_THAT(dr2, Catch::Matchers::WithinAbs(r2, 1e-12));
}

TEST_CASE("relDistFromPoint uses dump H on a mixed image", "[generic]") {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {15.0, 8.660254037844386, 10.0, 5.0, 0.0, 0.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 1;
  molSys::Point<double> a;
  a.x = 0.5;
  a.y = 0.5;
  a.z = 1.0;
  cloud.pts.push_back(a);
  const auto dr =
      gen::relDistFromPoint(cloud, 0, 1.0, 8.0, 1.0);
  REQUIRE_THAT(dr[0], Catch::Matchers::WithinAbs(4.5, 1e-10));
  REQUIRE_THAT(dr[1], Catch::Matchers::WithinAbs(1.160254037844386, 1e-10));
  REQUIRE_THAT(dr[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(gen::unWrappedDistFromPoint(cloud, 0, {1.0, 8.0, 1.0}),
               Catch::Matchers::WithinAbs(
                   std::sqrt(4.5 * 4.5 + 1.160254037844386 * 1.160254037844386),
                   1e-10));
}

TEST_CASE("a cell past the Euclidean range is a range error", "[generic]") {
  const std::array<double, 3> raw = {0.2, 0.1, 0.05};
  REQUIRE_THROWS_AS(gen::refineEuclidean(1.0e160, 1.0, 0.4, 0.3, 0.3, 0.3, raw, raw),
                    gen::mic::RangeError);
}

TEST_CASE("an off-lattice candidate is not a lattice image", "[generic]") {
  const std::array<double, 3> raw = {1.2, 0.05, -0.1};
  const std::array<double, 3> off = {1.2, 0.35, -0.1};
  REQUIRE_FALSE(gen::mic::latticeImage(10.0, 10.0, 10.0, 0.0, 0.0, 0.0, raw, off));
}

TEST_CASE("quaternion distance measures rotation modulo sign and scale", "[generic][rotation]") {
  using Catch::Matchers::WithinAbs;
  using gen::angDistDegQuaternions;
  const std::vector<double> id{1, 0, 0, 0};
  const std::vector<double> quarter{1, 1, 0, 0};
  REQUIRE(angDistDegQuaternions(quarter, quarter) == 0.0);
  REQUIRE(angDistDegQuaternions(quarter, {-1, -1, 0, 0}) == 0.0);
  REQUIRE(angDistDegQuaternions(id, {-1, 0, 0, 0}) == 0.0);
  REQUIRE_THAT(angDistDegQuaternions(quarter, {0, 1, 0, 0}), WithinAbs(90.0, 1e-12));
  REQUIRE_THAT(angDistDegQuaternions(quarter, {1, -1, 0, 0}), WithinAbs(180.0, 1e-12));
  REQUIRE_THAT(angDistDegQuaternions(quarter, {1, 0, 1, 0}), WithinAbs(120.0, 1e-12));
  const double large = std::numeric_limits<double>::max();
  const double small = std::numeric_limits<double>::denorm_min();
  REQUIRE_THAT(angDistDegQuaternions({large, large, 0, 0}, {0, -small, 0, 0}),
               WithinAbs(90.0, 1e-12));
  const double half = 1.0e-12;
  for (const double sign : {-1.0, 1.0}) {
    REQUIRE_THAT(angDistDegQuaternions(id, {sign, sign * half, 0, 0}),
                 WithinAbs(360.0 * std::atan(half) / gen::pi, 1e-24));
  }
  REQUIRE(std::isnan(angDistDegQuaternions(id, {})));
  REQUIRE(std::isnan(angDistDegQuaternions({0, 0, 0, 0}, id)));
  REQUIRE(std::isnan(angDistDegQuaternions(id, {1, 0, 0, 0, 0})));
  REQUIRE(std::isnan(angDistDegQuaternions({1, std::numeric_limits<double>::infinity(), 0, 0}, id)));
  REQUIRE(std::isnan(angDistDegQuaternions(id, {1, 0, std::numeric_limits<double>::quiet_NaN(), 0})));
}

TEST_CASE("the shortest chord survives a squared length below binary64 range", "[generic][rotation]") {
  for (const double d : {1.0e-150, 1.0e-170, 1.0e-220}) {
    for (const double sign : {-1.0, 1.0}) {
      const double angle = gen::angDistDegQuaternions({1, 0, 0, 0}, {sign, 0, 0, d});
      REQUIRE_THAT(angle / d, Catch::Matchers::WithinAbs(360.0 / gen::pi, 1e-12));
    }
  }
}
