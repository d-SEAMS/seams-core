// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// The batched kernels on rgsafemath against long double sums, closed forms and
// the operation on one pair at a time.

#include "../bench/switch_reference.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bop.hpp>
#include <delta_row.hpp>
#include <frame_fit.hpp>
#include <generic.hpp>
#include <harmonic_arithmetic.hpp>
#include <image_row.hpp>
#include <neighbours.hpp>
#include <rgsafemath.hpp>
#include <smooth_cv.hpp>
#include <ylm_batch.hpp>

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <complex>
#include <bit>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numbers>
#include <type_traits>
#include <utility>
#include <vector>

#define RGSAFEMATH_LANES_EACH "octupole_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "switch_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "coverage_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "voronoi_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "radical_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "cosine_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "edge_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>
#define RGSAFEMATH_LANES_EACH "scan_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Long = long double;
using Complex = std::complex<Long>;

constexpr double kUlp = std::numeric_limits<double>::epsilon();

class Draw {
public:
  double operator()(double low, double high) {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return low + (high - low) * (static_cast<double>(state_ >> 11) * 0x1p-53);
  }

private:
  std::uint64_t state_ = 11;
};

// Y_lm for m = -l..l from the recurrence of the associated Legendre functions.
// The azimuth counts from the y axis, as in sph::radialCoord.
std::vector<Complex> harmonics(int l, Long x, Long y, Long z) {
  const Long r = std::sqrt(x * x + y * y + z * z);
  const Long c = z / r;
  const Complex turn(y / r, x / r); // sin(theta) exp(i phi)
  std::vector<Complex> out(static_cast<std::size_t>(2 * l + 1));
  Complex power(1.0L, 0.0L);
  Long diagonal = 1.0L; // (-1)^m (2 m - 1)!!
  for (int m = 0; m <= l; ++m) {
    Long before = 0.0L;
    Long here = diagonal;
    for (int k = m + 1; k <= l; ++k) {
      const Long next =
          (static_cast<Long>(2 * k - 1) * c * here - static_cast<Long>(k + m - 1) * before) /
          static_cast<Long>(k - m);
      before = here;
      here = next;
    }
    Long ratio = 1.0L; // (l - m)! / (l + m)!
    for (int k = l - m + 1; k <= l + m; ++k) {
      ratio /= static_cast<Long>(k);
    }
    const Long norm =
        std::sqrt(static_cast<Long>(2 * l + 1) / (4.0L * std::numbers::pi_v<Long>)*ratio);
    const Complex value = norm * here * power;
    out[static_cast<std::size_t>(l + m)] = value;
    out[static_cast<std::size_t>(l - m)] = (m % 2 == 0 ? 1.0L : -1.0L) * std::conj(value);
    power *= turn;
    diagonal *= -static_cast<Long>(2 * m + 1);
  }
  return out;
}

// How far rounding may move the harmonics of ylmBatch, for m = 0..l. The terms
// of a Legendre polynomial alternate in sign, so the recurrence with a plus
// gives the sum of their sizes, 42 for l = 6 and m = 0 along the z axis. Up to
// 3 l + 1.5 m + 7 roundings act on that sum to first order: 1.5 l for the
// length of the bond, 1.5 (l - m) for the polynomial, 3 m for the power of
// y + i x and 7 for the scale.
std::vector<double> roundingOf(int l, Long x, Long y, Long z) {
  const Long r = std::sqrt(x * x + y * y + z * z);
  const Long c = std::fabs(z) / r;
  const Long s = std::hypot(x, y) / r;
  std::vector<double> out;
  Long diagonal = 1.0L; // (2 m - 1)!! s^m
  Long ratio = 1.0L;    // (l - m)! / (l + m)!
  for (int m = 0; m <= l; ++m) {
    Long before = 0.0L;
    Long here = diagonal;
    for (int k = m + 1; k <= l; ++k) {
      const Long next =
          (static_cast<Long>(2 * k - 1) * c * here + static_cast<Long>(k + m - 1) * before) /
          static_cast<Long>(k - m);
      before = here;
      here = next;
    }
    const Long norm =
        std::sqrt(static_cast<Long>(2 * l + 1) / (4.0L * std::numbers::pi_v<Long>)*ratio);
    out.push_back(static_cast<double>(norm * here * (3.0L * l + 1.5L * m + 7.0L)) * 0.5 * kUlp);
    diagonal *= static_cast<Long>(2 * m + 1) * s;
    ratio /= static_cast<Long>(l - m) * static_cast<Long>(l + m + 1);
  }
  return out;
}

Cloud cell(std::vector<double> box, int n) {
  Cloud cloud;
  cloud.box = std::move(box);
  cloud.boxLow = {0.5, -1.0, 2.0};
  cloud.nop = n;
  Draw draw;
  for (int i = 0; i < n; ++i) {
    molSys::Point<double> p{};
    // Some sites lie outside of the cell.
    p.x = draw(-12.0, 40.0);
    p.y = draw(-15.0, 30.0);
    p.z = draw(-9.0, 35.0);
    p.type = 1 + i % 3;
    p.atomID = 10 + 3 * i;
    p.molID = i + 1;
    p.inSlice = true;
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  return cloud;
}

// Keeps each operation of a reference value apart from the next.
double apart(double x) {
  volatile double v = x;
  return v;
}
double dot3(double ax, double ay, double az, double bx, double by, double bz) {
  return apart(apart(apart(ax * bx) + apart(ay * by)) + apart(az * bz));
}

// Points in a cube, padded with the first one to a multiple of eight.
std::array<std::vector<double>, 3> points(std::size_t n, double half, Draw &draw) {
  std::array<std::vector<double>, 3> at;
  for (auto &axis : at) {
    for (std::size_t i = 0; i < n; ++i) {
      axis.push_back(draw(-half, half));
    }
    axis.resize((n + 7) / 8 * 8, axis.empty() ? 0.0 : axis[0]);
  }
  return at;
}

// A straight cell, a sheared one and one with a tilt of nearly half an edge.
std::vector<double> anyBox() {
  return GENERATE(std::vector<double>{17.0, 19.0, 23.0},
                  std::vector<double>{27.0, 26.0, 23.0, 6.0, 4.0, 7.0},
                  std::vector<double>{33.8, 28.4, 23.0, 8.4, -8.4, 9.4});
}

Long determinant(const double m[3][3]) {
  Long sum = 0.0L;
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3;
    const int k = (i + 2) % 3;
    sum += static_cast<Long>(m[0][i]) *
           (static_cast<Long>(m[1][j]) * m[2][k] - static_cast<Long>(m[1][k]) * m[2][j]);
  }
  return sum;
}

// The call for every set of lanes that this processor has.
#ifdef RGSAFEMATH_LANES_X86
#define ON_EVERY_WIDTH(space, call)                                                                \
  {                                                                                                \
    space::sse2::call;                                                                             \
    if (rgsafemath::lanes::width() >= 4) {                                                         \
      space::avx2::call;                                                                           \
    }                                                                                              \
    if (rgsafemath::lanes::width() >= 8) {                                                         \
      space::avx512::call;                                                                         \
    }                                                                                              \
  }
// The same with what comes before each call and after it.
#define RESULT_ON_EVERY_WIDTH(start, space, call, end)                                             \
  {                                                                                                \
    start space::sse2::call;                                                                       \
    end;                                                                                           \
    if (rgsafemath::lanes::width() >= 4) {                                                         \
      start space::avx2::call;                                                                     \
      end;                                                                                         \
    }                                                                                              \
    if (rgsafemath::lanes::width() >= 8) {                                                         \
      start space::avx512::call;                                                                   \
      end;                                                                                         \
    }                                                                                              \
  }
#else
#define ON_EVERY_WIDTH(space, call) space::scalar::call;
#define RESULT_ON_EVERY_WIDTH(start, space, call, end)                                             \
  {                                                                                                \
    start space::scalar::call;                                                                     \
    end;                                                                                           \
  }
#endif

} // namespace

TEST_CASE("bond harmonics agree with the Legendre recurrence", "[rgsafemath][ylm]") {
  const int l = GENERATE(3, 4, 6);
  Draw draw;
  constexpr int kBonds = 37;
  std::array<std::vector<double>, 3> bond;
  for (auto &axis : bond) {
    for (int b = 0; b < kBonds; ++b) {
      axis.push_back(draw(-3.0, 3.0));
    }
  }
  // Bonds along the axes have components that are zero.
  bond[0][0] = bond[1][0] = bond[0][1] = bond[2][1] = 0.0;
  const auto width = static_cast<std::size_t>(2 * l + 1);
  std::vector<double> re(width * kBonds);
  std::vector<double> im(width * kBonds);
  seams::ylm::ylmBatch(l, bond[0].data(), bond[1].data(), bond[2].data(), kBonds, re.data(),
                       im.data());
  for (std::size_t b = 0; b < kBonds; ++b) {
    const auto want = harmonics(l, bond[0][b], bond[1][b], bond[2][b]);
    const auto limit = roundingOf(l, bond[0][b], bond[1][b], bond[2][b]);
    for (std::size_t m = 0; m < width; ++m) {
      const double near = limit[static_cast<std::size_t>(std::abs(static_cast<int>(m) - l))];
      CAPTURE(l, b, m, near);
      REQUIRE_THAT(re[b * width + m], WithinAbs(static_cast<double>(want[m].real()), near));
      REQUIRE_THAT(im[b * width + m], WithinAbs(static_cast<double>(want[m].imag()), near));
    }
  }
}

TEST_CASE("sums of l = 12 bonds agree with the Legendre recurrence", "[rgsafemath][ylm]") {
  const bool pairwise = GENERATE(false, true);
  Draw draw;
  for (int n = 1; n <= 8; ++n) {
    std::array<std::array<double, 8>, 3> bond{};
    std::array<Complex, 25> want{};
    for (int b = 0; b < n; ++b) {
      for (auto &axis : bond) {
        axis[static_cast<std::size_t>(b)] = draw(-3.0, 3.0);
      }
      const auto at = static_cast<std::size_t>(b);
      const auto one = harmonics(12, bond[0][at], bond[1][at], bond[2][at]);
      // These rows have the opposite sign for odd m.
      for (std::size_t m = 0; m < one.size(); ++m) {
        want[m] += (m % 2 == 0 ? 1.0L : -1.0L) * one[m];
      }
    }
    std::array<double, 50> sum{};
    seams::ylm::ylm12AddBonds(bond[0].data(), bond[1].data(), bond[2].data(), n, sum.data(),
                              pairwise);
    for (std::size_t m = 0; m < want.size(); ++m) {
      CAPTURE(n, m);
      const double near = 8.0 * kUlp * n;
      REQUIRE_THAT(sum[2 * m], WithinAbs(static_cast<double>(want[m].real()), near));
      REQUIRE_THAT(sum[2 * m + 1], WithinAbs(static_cast<double>(want[m].imag()), near));
    }
  }
}

TEST_CASE("angles of a bond agree with long double", "[rgsafemath]") {
  Draw draw;
  for (int k = 0; k < 4000; ++k) {
    const double size = std::exp2(draw(-300.0, 300.0));
    const std::array<double, 3> bond = {size * draw(-1.0, 1.0), size * draw(-1.0, 1.0),
                                        size * draw(-1.0, 1.0)};
    const auto angles = sph::radialCoord(bond);
    const Long x = bond[0];
    const Long y = bond[1];
    const Long z = bond[2];
    CAPTURE(bond[0], bond[1], bond[2]);
    REQUIRE_THAT(angles[0], WithinAbs(static_cast<double>(std::atan2(x, y)), 4.0 * kUlp));
    const Long polar = std::atan2(std::sqrt(x * x + y * y), z);
    REQUIRE_THAT(angles[1], WithinAbs(static_cast<double>(polar), 4.0 * kUlp));
  }
}

TEST_CASE("the coordinate span never adds the axes or hides a nonfinite axis", "[rgsafemath]") {
  Cloud cloud;
  REQUIRE(gen::coordinateSpan(cloud) == 0.0);
  cloud.pts.resize(2);
  cloud.nop = 2;
  const double top = std::numeric_limits<double>::max();
  auto &p = cloud.pts[0];
  p.x = -top;
  p.y = -top;
  p.z = top;
  auto &q = cloud.pts[1];
  q.x = q.y = q.z = 1.0;
  std::feclearexcept(FE_ALL_EXCEPT);
  const auto span = gen::coordinateSpan(cloud);
  const int raised = std::fetestexcept(FE_OVERFLOW | FE_INVALID);
  CHECK(span == top);
  CHECK(raised == 0);
  for (double *axis : {&q.x, &q.y, &q.z}) {
    for (double value : {std::numeric_limits<double>::quiet_NaN(),
                         -std::numeric_limits<double>::infinity()}) {
      *axis = value;
      REQUIRE(gen::coordinateSpan(cloud) == std::numeric_limits<double>::infinity());
    }
    *axis = 1.0;
  }
}

TEST_CASE("a row of displacements has the bits of the single ones", "[rgsafemath]") {
  const Cloud cloud = cell(anyBox(), 101);
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::array<std::vector<double>, 3> at;
  for (const auto &p : cloud.pts) {
    at[0].push_back(p.x);
    at[1].push_back(p.y);
    at[2].push_back(p.z);
  }
  const gen::DeltaRow row(box, gen::coordinateSpan(cloud));
  const std::size_t n = at[0].size();
  std::array<std::vector<double>, 4> out;
  for (auto &v : out) {
    v.resize(n);
  }
  for (int i = 0; i < cloud.nop; i += 7) {
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    row(p.x, p.y, p.z, at[0].data(), at[1].data(), at[2].data(), n, out[0].data(), out[1].data(),
        out[2].data(), out[3].data());
    for (std::size_t j = 0; j < n; ++j) {
      const auto one = gen::exactDelta(box, p.x, p.y, p.z, at[0][j], at[1][j], at[2][j]);
      CAPTURE(i, j);
      REQUIRE(std::array{out[0][j], out[1][j], out[2][j]} == one);
      REQUIRE(out[3][j] == gen::periodicDistSq(cloud, i, static_cast<int>(j)));
      // Against every lattice shift that can win.
      Long best = std::numeric_limits<Long>::infinity();
      for (int a = -6; a <= 6; ++a) {
        for (int b = -5; b <= 5; ++b) {
          for (int c = -4; c <= 4; ++c) {
            const Long x = static_cast<Long>(p.x) - at[0][j] + a * static_cast<Long>(box.lx) +
                           b * static_cast<Long>(box.xy) + c * static_cast<Long>(box.xz);
            const Long y = static_cast<Long>(p.y) - at[1][j] + b * static_cast<Long>(box.ly) +
                           c * static_cast<Long>(box.yz);
            const Long z = static_cast<Long>(p.z) - at[2][j] + c * static_cast<Long>(box.lz);
            best = std::min(best, x * x + y * y + z * z);
          }
        }
      }
      const auto exact = static_cast<double>(best);
      REQUIRE_THAT(out[3][j], WithinAbs(exact, 1e-12 * (1.0 + exact)));
    }
  }
}

TEST_CASE("a block of bonds has the bits of the single ones", "[rgsafemath]") {
  const Cloud cloud = cell(anyBox(), 101);
  const gen::FracBox box = gen::makeFracBox(cloud);
  // Every pair of the cell. Two columns of each row name no atom.
  std::vector<int> offsets{0}, cols;
  for (int i = 0; i < cloud.nop; ++i) {
    for (int j = 0; j < cloud.nop; ++j) {
      cols.push_back(j);
    }
    cols.insert(cols.end(), {-1, cloud.nop});
    offsets.push_back(static_cast<int>(cols.size()));
  }
  const gen::CsrDisplacements bonds(cloud, offsets, cols);
  std::vector<double> work;
  for (int begin = 0; begin < cloud.nop; begin += 8) {
    const int end = std::min(begin + 8, cloud.nop);
    const auto block = bonds.block(begin, end, work);
    for (int i = begin; i < end; ++i) {
      const auto &p = cloud.pts[static_cast<std::size_t>(i)];
      const int last = offsets[static_cast<std::size_t>(i) + 1];
      for (int k = offsets[static_cast<std::size_t>(i)]; k < last; ++k) {
        const int j = cols[static_cast<std::size_t>(k)];
        const auto bond = block[k];
        CAPTURE(i, j);
        if (j < 0 || j >= cloud.nop) {
          REQUIRE(bond.square == 0.0);
          continue;
        }
        const auto &q = cloud.pts[static_cast<std::size_t>(j)];
        REQUIRE(std::array{bond.x, bond.y, bond.z} ==
                gen::exactDelta(box, p.x, p.y, p.z, q.x, q.y, q.z));
        REQUIRE(bond.square == gen::periodicDistSq(cloud, i, j));
      }
    }
  }
}

TEST_CASE("packed sites and directed edges write only the active lanes", "[rgsafemath]") {
  const auto cloud = cell(anyBox(), 35);
  const auto box = gen::makeFracBox(cloud);
  const gen::DeltaRow images(cloud);
  constexpr std::size_t width = 17;
  constexpr double unused = -9999.0;
  std::vector<double> storage(gen::deltaStorage(width), unused);
  const auto &p = cloud.pts.front();
  for (bool edges : {false, true}) {
    for (std::size_t count : {0U, 1U, 5U, 16U, 17U}) {
      CAPTURE(edges, count);
      std::fill(storage.begin(), storage.end(), unused);
      const auto d = gen::deltaWork(storage, width);
      for (std::size_t j = 0; j < count; ++j) {
        const auto &q = cloud.pts[j + 1];
        if (edges) {
          d.edge(j, q, cloud.pts[j + 18]);
        } else {
          d.site(j, q);
        }
      }
      if (edges) {
        d.wrap(images, count);
      } else {
        d.wrap(images, count, p.x, p.y, p.z);
      }
      for (std::size_t j = 0; j < count; ++j) {
        const auto &a = edges ? cloud.pts[j + 18] : p;
        const auto &b = cloud.pts[j + 1];
        const auto one = gen::exactDelta(box, a.x, a.y, a.z, b.x, b.y, b.z);
        REQUIRE(std::array{d.dx[j], d.dy[j], d.dz[j]} == one);
        REQUIRE(d.r[j] == seams::vec3::squared(one));
      }
      for (const auto *column : {d.x, d.y, d.z, d.dx, d.dy, d.dz, d.r}) {
        for (std::size_t j = count; j < width; ++j) {
          REQUIRE(column[j] == unused);
        }
      }
    }
  }
}

TEST_CASE("a lattice translation preserves an exactly representable short bond", "[rgsafemath]") {
  const auto origin = GENERATE(0.0, 0x1p26);
  Cloud cloud;
  cloud.box = {41, 37, 32, 5, -4, 7};
  cloud.boxLow = {-1.25, 1.5, 2};
  cloud.pts.resize(28);
  cloud.nop = 28;
  auto &p = cloud.pts.front();
  p.x = p.z = origin;
  p.y = -origin;
  constexpr std::array bond = {0.125, -0.25, 0.375};
  std::vector<double> storage;
  const auto d = gen::deltaWork(storage, 27);
  std::size_t n = 0;
  for (int i = -1; i <= 1; ++i) {
    for (int j = -1; j <= 1; ++j) {
      for (int k = -1; k <= 1; ++k) {
        auto &q = cloud.pts[n + 1];
        q.x = p.x + bond[0] + 32 * i + 5 * j - 4 * k;
        q.y = p.y + bond[1] + 30 * j + 7 * k;
        q.z = p.z + bond[2] + 32 * k;
        d.edge(n++, p, q);
      }
    }
  }
  const auto box = gen::makeFracBox(cloud);
  d.wrap(gen::DeltaRow(cloud), n);
  for (std::size_t i = 0; i < n; ++i) {
    const auto &q = cloud.pts[i + 1];
    CAPTURE(origin, i);
    CHECK(gen::exactDelta(box, q.x, q.y, q.z, p.x, p.y, p.z) == bond);
    CHECK(std::array{d.dx[i], d.dy[i], d.dz[i]} == bond);
    CHECK(d.r[i] == 0.21875);
  }
}

TEST_CASE("every lane width chooses the scalar lattice shift in a tilted cell", "[rgsafemath]") {
  const auto cloud = cell({33.8, 28.4, 23.0, 8.4, -8.4, 9.4}, 35);
  const auto box = gen::makeFracBox(cloud);
  const auto lattice = gen::laneCell(box);
  const auto &p = cloud.pts.front();
  constexpr std::size_t width = 34;
  constexpr double guard = -9999.0;
  std::vector<double> storage(gen::deltaStorage(width), guard);
  const auto d = gen::deltaWork(storage, width);
  for (std::size_t j = 0; j < width; ++j) {
    d.site(j, cloud.pts[j + 1]);
  }
  for (std::size_t n = 0; n < width; ++n) {
    const auto check = [&] {
      for (std::size_t j = 0; j < n; ++j) {
        CAPTURE(n, j);
        const auto expected = gen::fracDelta(box, p.x, p.y, p.z, d.x[j], d.y[j], d.z[j]);
        REQUIRE(std::array{d.dx[j], d.dy[j], d.dz[j]} == expected);
        REQUIRE(d.r[j] == seams::vec3::squared(expected));
      }
      for (auto *column : {d.dx, d.dy, d.dz, d.r}) {
        REQUIRE(column[n] == guard);
        std::fill_n(column, n, guard);
      }
    };
    ON_EVERY_WIDTH(gen, wrapTilted(lattice, p.x, p.y, p.z, d.x, d.y, d.z, n, d.dx, d.dy,
                                   d.dz, d.r);
                   check())
  }
}

TEST_CASE("the squares within reach are marked on every width", "[rgsafemath]") {
  constexpr double inf = std::numeric_limits<double>::infinity();
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr std::uint64_t guard = 7;
  Draw draw;
  for (const std::size_t n : {0U, 1U, 7U, 8U, 9U, 63U, 64U, 65U, 200U}) {
    // Seven more places can be read.
    std::vector<double> square(n + 7, 0.0);
    std::generate_n(square.begin(), n, [&] { return draw(0.0, 2.0); });
    if (n > 7) {
      square[2] = 1.0;
      square[3] = nan;
      square[5] = inf;
      square[6] = 0.0;
    }
    std::fill(square.begin() + static_cast<std::ptrdiff_t>(n), square.end(), nan);
    for (const double reach : {1.0, 0.0, inf, nan}) {
      CAPTURE(n, reach);
      const std::size_t words = (n + 63) / 64;
      std::vector<std::uint64_t> word(words + 1, guard);
      std::size_t want = 0;
      for (std::size_t k = 0; k < n; ++k) {
        want += square[k] <= reach ? 1 : 0;
      }
      const auto check = [&] {
        for (std::size_t k = 0; k < 64 * words; ++k) {
          CAPTURE(k);
          REQUIRE((word[k / 64] >> (k % 64) & 1U) == (k < n && square[k] <= reach ? 1U : 0U));
        }
        REQUIRE(word.back() == guard);
        std::fill(word.begin(), word.end(), guard);
      };
      ON_EVERY_WIDTH(gen, markWithin(square.data(), n, reach, word.data()); check())
      REQUIRE(gen::markWithin(square.data(), n, reach, word.data()) == want);
    }
  }
}

TEST_CASE("the lesser squares are taken on every width", "[rgsafemath]") {
  constexpr double inf = std::numeric_limits<double>::infinity();
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  Draw draw;
  for (const std::size_t n : {0U, 1U, 7U, 8U, 9U, 33U}) {
    CAPTURE(n);
    const std::size_t eights = (n + 7) / 8;
    std::vector<double> square(8 * eights + 1, nan);
    std::generate_n(square.begin(), n, [&] { return draw(0.0, 2.0); });
    std::vector<gen::LeastEight> before(eights + 1, gen::LeastEight::none());
    for (std::size_t k = 0; k < n; k += 2) {
      before[k / 8].square[k % 8] = 1.0;
      before[k / 8].number[k % 8] = 3.0;
    }
    if (n > 7) {
      square[2] = 1.0; // No less than the one before it.
      square[4] = nan;
      square[5] = inf;
    }
    auto eight = before;
    const auto check = [&] {
      for (std::size_t k = 0; k < 8 * (eights + 1); ++k) {
        CAPTURE(k);
        const double old = before[k / 8].square[k % 8];
        const bool less = k < n && square[k] < old;
        REQUIRE(eight[k / 8].square[k % 8] == (less ? square[k] : old));
        REQUIRE(eight[k / 8].number[k % 8] == (less ? 5.0 : before[k / 8].number[k % 8]));
      }
      eight = before;
    };
    ON_EVERY_WIDTH(gen, takeLess(square.data(), n, 5.0, eight.data()); check())
    gen::takeLess(square.data(), n, 5.0, eight.data());
    check();
  }
}

TEST_CASE("a row of displacements without a cell is the plain difference", "[rgsafemath]") {
  const auto edges =
      GENERATE(std::vector<double>{}, std::vector<double>{0.0, 0.0, 0.0},
               std::vector<double>{17.0, 19.0, 0.0}, std::vector<double>{0.0, 19.0, 23.0},
               std::vector<double>{17.0}, std::vector<double>{17.0, 19.0, 0.0, 2.0, 0.0, 0.0},
               std::vector<double>{17.0, 19.0, 0.0, 0.0, 0.0, 0.0},
               std::vector<double>{0.0, 19.0, 23.0, 0.0, 0.0, 1.5});
  const Cloud cloud = cell(edges, 41);
  const gen::FracBox box = gen::makeFracBox(cloud);
  REQUIRE_FALSE(box.ok);
  std::array<std::vector<double>, 3> at;
  for (const auto &p : cloud.pts) {
    at[0].push_back(p.x);
    at[1].push_back(p.y);
    at[2].push_back(p.z);
  }
  const std::size_t n = at[0].size();
  std::array<std::vector<double>, 4> out;
  for (auto &v : out) {
    v.resize(n);
  }
  const gen::DeltaRow row(box, gen::coordinateSpan(cloud));
  for (std::size_t i = 0; i < n; ++i) {
    const std::array<double, 3> from = {at[0][i], at[1][i], at[2][i]};
    row(from[0], from[1], from[2], at[0].data(), at[1].data(), at[2].data(), n, out[0].data(),
        out[1].data(), out[2].data(), out[3].data());
    for (std::size_t j = 0; j < n; ++j) {
      CAPTURE(edges, i, j);
      REQUIRE(std::array{out[0][j], out[1][j], out[2][j]} ==
              gen::exactDelta(box, from[0], from[1], from[2], at[0][j], at[1][j], at[2][j]));
      REQUIRE(out[3][j] ==
              gen::periodicDistSq(cloud, static_cast<int>(i), static_cast<int>(j)));
      for (std::size_t k = 0; k < 3; ++k) {
        // An axis with an edge still repeats. A box with tilt slots that is no
        // cell repeats along no axis.
        const Long edge = k < edges.size() ? edges[k] : 0.0;
        Long want = static_cast<Long>(from[k]) - at[k][j];
        if (!box.triclinic && edge > 0.0L) {
          want = std::remainder(want, edge);
        }
        REQUIRE_THAT(out[k][j], WithinAbs(static_cast<double>(want), 64.0 * kUlp * 40.0));
      }
    }
  }
}

TEST_CASE("every pair within the cutoff is there once", "[rgsafemath][neighbours]") {
  const Cloud cloud = cell(anyBox(), 160);
  const auto [typeI, typeJ] = GENERATE(std::pair{1, 1}, std::pair{1, 2});
  const double rcut = 6.5;
  linkcell::PairCsr rows;
  nneigh::halfPairs(rcut, cloud, typeI, typeJ, rows);
  std::vector<std::pair<int, int>> got;
  for (std::size_t i = 0; i + 1 < rows.offsets.size(); ++i) {
    for (auto k = rows.offsets[i]; k < rows.offsets[i + 1]; ++k) {
      const int a = static_cast<int>(i);
      const int b = static_cast<int>(rows.cols[static_cast<std::size_t>(k)]);
      const int first = cloud.pts[static_cast<std::size_t>(a)].type;
      const int second = cloud.pts[static_cast<std::size_t>(b)].type;
      if ((first == typeI && second == typeJ) || (first == typeJ && second == typeI)) {
        got.emplace_back(std::min(a, b), std::max(a, b));
      }
    }
  }
  std::vector<std::pair<int, int>> want;
  for (int a = 0; a < cloud.nop; ++a) {
    for (int b = a + 1; b < cloud.nop; ++b) {
      const int first = cloud.pts[static_cast<std::size_t>(a)].type;
      const int second = cloud.pts[static_cast<std::size_t>(b)].type;
      if (((first == typeI && second == typeJ) || (first == typeJ && second == typeI)) &&
          gen::periodicDistSq(cloud, a, b) < rcut * rcut) {
        want.emplace_back(a, b);
      }
    }
  }
  std::sort(got.begin(), got.end());
  REQUIRE(got == want);
}

TEST_CASE("a frame fit gives the rotation back", "[rgsafemath]") {
  Draw draw;
  for (int k = 0; k < 500; ++k) {
    std::array<double, 4> q{};
    double size = 0.0;
    for (double &v : q) {
      v = draw(-1.0, 1.0);
      size += v * v;
    }
    for (double &v : q) {
      v /= std::sqrt(size);
    }
    double turn[3][3];
    rgsafemath::geometry::quaternion_matrix(q.data(), turn);
    const double mirror = k % 2 == 0 ? 1.0 : -1.0;
    double h[3][3] = {};
    double squares = 0.0;
    for (int p = 0; p < 9; ++p) {
      const double mobile[3] = {draw(-2.0, 2.0), draw(-2.0, 2.0), draw(-2.0, 2.0)};
      double fixed[3];
      rgsafemath::geometry::apply3(turn, mobile, fixed);
      for (int i = 0; i < 3; ++i) {
        squares += mobile[i] * mobile[i];
        for (int j = 0; j < 3; ++j) {
          h[i][j] += mirror * fixed[i] * mobile[j];
        }
      }
    }
    double found[3][3];
    const double trace = seams::fit::rotation(h, found);
    REQUIRE_THAT(static_cast<double>(determinant(found)), WithinAbs(1.0, 1e-14));
    if (mirror > 0.0) {
      REQUIRE_THAT(trace, WithinRel(squares, 1e-13));
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          REQUIRE_THAT(found[i][j], WithinAbs(turn[i][j], 1e-13));
        }
      }
    } else {
      REQUIRE(trace < squares);
    }
    // One sweep stays a rotation and leaves no more than the best trace.
    double first[3][3];
    seams::fit::firstRotation(h, first);
    REQUIRE_THAT(static_cast<double>(determinant(first)), WithinAbs(1.0, 1e-14));
    double reached = 0.0;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        reached += h[i][j] * first[i][j];
      }
    }
    REQUIRE(reached <= trace + 1e-12 * squares);
  }
}

TEST_CASE("A scaled shell retains a small orthogonal perturbation", "[rgsafemath][symmetry]") {
  // The six axial sites give a power of 6. Two opposite displacements
  // at the center add 2 d^2 to the mobile power, leaving covariance 2 I.
  double fixed[17][3] = {}, mobile[17][3] = {};
  for (int k = 0; k < 3; ++k) {
    fixed[2 * k][k] = mobile[2 * k][k] = 1.0;
    fixed[2 * k + 1][k] = mobile[2 * k + 1][k] = -1.0;
  }
  for (const double d : {0.5, 0x1p-16, 0x1p-36}) {
    CAPTURE(d);
    mobile[6][2] = d;
    mobile[7][2] = -d;
    const double expected = d / std::sqrt(3.0 + d * d);
    REQUIRE_THAT(seams::fit::scaleFreeError(fixed, mobile, 17), WithinRel(expected, 2e-14));
  }
}

TEST_CASE("Steinhardt parameters skip unknown and repeated neighbours", "[rgsafemath][bop]") {
  const Cloud cloud = cell(anyBox(), 60);
  const int l = GENERATE(3, 4, 6);
  std::vector<std::vector<int>> clean;
  std::vector<std::vector<int>> listed;
  for (int i = 0; i < cloud.nop; ++i) {
    std::vector<int> row = {cloud.pts[static_cast<std::size_t>(i)].atomID};
    for (int j = 0; j < cloud.nop; ++j) {
      if (j != i && gen::periodicDistSq(cloud, i, j) < 49.0) {
        row.push_back(cloud.pts[static_cast<std::size_t>(j)].atomID);
      }
    }
    clean.push_back(row);
    if (row.size() > 2) {
      row.insert(row.begin() + 2, {row[1], 11, -4, 1000000});
      row.push_back(row[1]);
    }
    listed.push_back(row);
  }
  const auto want = chill::steinhardtQl(cloud, clean, l);
  const auto got = chill::steinhardtQl(cloud, listed, l);
  REQUIRE(got.ql == want.ql);
  REQUIRE(got.qlBar == want.qlBar);

  const gen::FracBox box = gen::makeFracBox(cloud);
  for (std::size_t i = 0; i < clean.size(); ++i) {
    std::vector<Complex> sum(static_cast<std::size_t>(2 * l + 1));
    for (std::size_t k = 1; k < clean[i].size(); ++k) {
      const auto &p = cloud.pts[i];
      const auto &q = cloud.pts[static_cast<std::size_t>(cloud.idIndexMap.at(clean[i][k]))];
      const auto d = gen::exactDelta(box, p.x, p.y, p.z, q.x, q.y, q.z);
      const auto one = harmonics(l, d[0], d[1], d[2]);
      for (std::size_t m = 0; m < one.size(); ++m) {
        sum[m] += one[m];
      }
    }
    Long square = 0.0L;
    for (const auto &value : sum) {
      square += std::norm(value);
    }
    const auto bonds = static_cast<Long>(clean[i].size() - 1);
    const Long q =
        bonds > 0.0L
            ? std::sqrt(4.0L * std::numbers::pi_v<Long> / static_cast<Long>(2 * l + 1) * square) /
                  bonds
            : 0.0L;
    REQUIRE_THAT(got.ql[i], WithinAbs(static_cast<double>(q), 32.0 * kUlp));
  }
}

TEST_CASE("shell sums of degree three agree with the Legendre recurrence", "[rgsafemath][ylm]") {
  Draw draw;
  constexpr std::size_t kStride = 24;
  for (int count = 1; count <= 24; ++count) {
    std::array<std::array<double, kStride>, 3> bond{};
    for (auto &axis : bond) {
      for (int b = 0; b < count; ++b) {
        axis[static_cast<std::size_t>(b)] = draw(-3.0, 3.0);
      }
    }
    if (count > 5) {
      bond[0][5] = bond[1][5] = bond[2][5] = 0.0;
    }
    // The harmonics of the kernel without their norms, over the same powers.
    const std::array<double, 4> norm = {1.0, 1.0, 1.0, 1.0};
    std::array<Long, 7> want{};
    for (int b = 0; b < count; ++b) {
      const auto at = static_cast<std::size_t>(b);
      const bool apart = bond[0][at] != 0.0 || bond[1][at] != 0.0 || bond[2][at] != 0.0;
      const auto y = harmonics(3, bond[0][at], bond[1][at], apart ? bond[2][at] : 1.0L);
      constexpr Long pi = std::numbers::pi_v<Long>;
      want[0] += y[3].real() / (0.25L * std::sqrt(7.0L / pi));
      const std::array<Long, 3> scale = {0.125L * std::sqrt(21.0L / pi),
                                         0.25L * std::sqrt(105.0L / (2.0L * pi)),
                                         0.125L * std::sqrt(35.0L / pi)};
      for (std::size_t m = 1; m <= 3; ++m) {
        const Complex value = y[3 - m] / scale[m - 1];
        want[2 * m - 1] += value.real();
        want[2 * m] += value.imag();
      }
    }
    std::vector<std::array<double, 7>> sums;
    std::vector<std::vector<double>> terms;
    const auto run = [&](auto kernel) {
      std::array<double, 7> sum{};
      kernel(sum.data(), static_cast<double *>(nullptr));
      std::vector<double> each(7 * kStride);
      kernel(static_cast<double *>(nullptr), each.data());
      for (std::size_t c = 0; c < 7; ++c) {
        double total = 0.0;
        for (std::size_t b = 0; b < static_cast<std::size_t>(count); ++b) {
          total += each[c * kStride + b];
        }
        REQUIRE(total == sum[c]);
      }
      sums.push_back(sum);
      terms.push_back(each);
    };
#define ONE_SET(set)                                                                               \
  run([&](double *sum, double *each) {                                                             \
    seams::harmonics::set::octupole(bond[0].data(), bond[1].data(), bond[2].data(), count,         \
                                    norm.data(), sum, each, kStride);                              \
  })
#ifdef RGSAFEMATH_LANES_X86
    ONE_SET(sse2);
    if (rgsafemath::lanes::width() >= 4) {
      ONE_SET(avx2);
    }
    if (rgsafemath::lanes::width() >= 8) {
      ONE_SET(avx512);
    }
#else
    ONE_SET(scalar);
#endif
#undef ONE_SET
    for (std::size_t k = 0; k < sums.size(); ++k) {
      REQUIRE(sums[k] == sums[0]);
      REQUIRE(terms[k] == terms[0]);
    }
    for (std::size_t c = 0; c < 7; ++c) {
      CAPTURE(count, c);
      REQUIRE_THAT(std::fabs(sums[0][c]),
                   WithinAbs(static_cast<double>(std::fabs(want[c])), 16.0 * kUlp * count));
    }
  }
}

TEST_CASE("a bond of length zero divides by nothing", "[rgsafemath][ylm]") {
  const std::array<double, 8> x = {0.0, 1.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0};
  const std::array<double, 8> y = {0.0, 0.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0};
  const std::array<double, 8> z = {0.0, 0.0, 0.0, 0.5, 2.0, 0.0, 0.0, 0.0};
  const std::array<double, 4> norm = {1.0, 1.0, 1.0, 1.0};
  std::array<double, 7 * 8> each{};
  std::array<double, 7> sum{};
  std::feclearexcept(FE_ALL_EXCEPT);
  ON_EVERY_WIDTH(seams::harmonics, octupole(x.data(), y.data(), z.data(), 8, norm.data(),
                                            sum.data(), each.data(), 8);
                 CHECK(std::fetestexcept(FE_DIVBYZERO | FE_INVALID) == 0);
                 // The same as the bond along z.
                 for (std::size_t c = 0; c < 7; ++c) { CHECK(each[8 * c] == each[8 * c + 4]); })
}

namespace {

// The shell functions of one set of lanes, with their flags as arguments of a
// template that a macro can pass.
#define SHELL_LANES(set)                                                                           \
  struct Shell_##set {                                                                             \
    template <bool apart, bool four, class... Args> static void nearest(const Args &...args) {     \
      seams::harmonics::set::nearest<apart, four>(args...);                                        \
    }                                                                                              \
    template <bool compensated, bool exact, class... Args>                                         \
    static void shells(const Args &...args) {                                                      \
      seams::harmonics::set::shells<compensated, exact>(args...);                                  \
    }                                                                                              \
    template <bool exact, bool closed, class... Args>                                              \
    static void correlations(const Args &...args) {                                                \
      seams::harmonics::set::correlations<exact, closed>(args...);                                 \
    }                                                                                              \
  }
#ifdef RGSAFEMATH_LANES_X86
SHELL_LANES(sse2);
SHELL_LANES(avx2);
SHELL_LANES(avx512);
#else
SHELL_LANES(scalar);
#endif
#undef SHELL_LANES

// check with each set that the processor has.
template <class Check> void onEveryShellSet(const Check &check) {
#ifdef RGSAFEMATH_LANES_X86
  check(Shell_sse2{});
  if (rgsafemath::lanes::width() >= 4) check(Shell_avx2{});
  if (rgsafemath::lanes::width() >= 8) check(Shell_avx512{});
#else
  check(Shell_scalar{});
#endif
}

const std::array<double, 4> kShellNorm = {0.37, 0.32, 1.02, 0.42};

// Seven components and their norm, in the arithmetic of one shell at a time.
struct ShellRow {
  std::array<double, 8> value{};

  template <bool exact> static double product(const double *a, const double *b) {
    if constexpr (exact) {
      rgsafemath::Sum2 sum;
      for (int c = 0; c < 7; ++c) sum.add_prod(c == 0 ? a[c] : 2.0 * a[c], b[c]);
      return sum.value();
    } else {
      return rgsafemath::dot_fixed<1>(a, b) + 2.0 * rgsafemath::dot_fixed<6>(a + 1, b + 1);
    }
  }
};

} // namespace

TEST_CASE("shells side by side keep the bits of one shell at a time", "[rgsafemath][chill]") {
  constexpr int kStride = 32;
  constexpr int kBegin = 100;
  struct Bond {
    double square, atom, x, y, z;
  };
  Draw draw;
  for (const int atoms : {1, 3, 8, 13, 32}) {
    // Rows of zero to eleven bonds on a grid, where many have one length. Some
    // have none and some end at the atom itself. One that ends at no atom has no
    // length.
    std::vector<int> offsets{7};
    std::vector<std::vector<Bond>> rows(static_cast<std::size_t>(atoms));
    std::array<std::vector<double>, 5> column;
    int longest = 0;
    for (int a = 0; a < atoms; ++a) {
      const int size = static_cast<int>(draw(0.0, 12.0));
      for (int k = 0; k < size; ++k) {
        const auto grid = [&] { return 0.5 * std::floor(draw(-3.0, 4.0)); };
        Bond bond{0.0, std::floor(draw(kBegin, kBegin + atoms + 20)), grid(), grid(), grid()};
        if (draw(0.0, 1.0) < 0.05) {
          bond = {0.0, std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0, 0.0};
        }
        bond.square = bond.x * bond.x + bond.y * bond.y + bond.z * bond.z;
        rows[static_cast<std::size_t>(a)].push_back(bond);
        const double numbers[5] = {bond.square, bond.atom, bond.x, bond.y, bond.z};
        for (std::size_t c = 0; c < 5; ++c) column[c].push_back(numbers[c]);
      }
      offsets.push_back(offsets.back() + size);
      longest = std::max(longest, size);
    }
    for (auto &numbers : column) numbers.insert(numbers.end(), 8, 0.0);
    const gen::BondColumns bonds{column[0].data(), column[1].data(), column[2].data(),
                                 column[3].data(), column[4].data()};
    const auto check = [&](auto set, auto apart, auto four) {
      using Set = decltype(set);
      const int places = four ? 4 : std::max(longest, 4);
      const auto room = static_cast<std::size_t>(places * kStride);
      std::vector<double> sorted(5 * room, -7.0);
      const gen::BondColumns near{sorted.data(), sorted.data() + room, sorted.data() + 2 * room,
                                  sorted.data() + 3 * room, sorted.data() + 4 * room};
      std::array<double, kStride> count{};
      Set::template nearest<decltype(apart)::value, decltype(four)::value>(
          bonds, offsets.data(), kBegin, atoms, kStride, near, count.data());
      std::vector<std::vector<Bond>> want(static_cast<std::size_t>(atoms));
      for (int a = 0; a < atoms; ++a) {
        auto &shell = want[static_cast<std::size_t>(a)];
        for (const Bond &bond : rows[static_cast<std::size_t>(a)]) {
          const bool counts = apart ? bond.square > 0.0
                                    : bond.atom < kBegin + a || bond.atom > kBegin + a;
          if (counts) shell.push_back(bond);
        }
        std::stable_sort(shell.begin(), shell.end(), [](const Bond &p, const Bond &q) {
          return p.square < q.square || (p.square == q.square && p.atom < q.atom);
        });
        CAPTURE(atoms, a, bool(apart), bool(four));
        REQUIRE(count[static_cast<std::size_t>(a)] == static_cast<double>(shell.size()));
        if (four && shell.size() > 4) shell.resize(4);
        for (std::size_t k = 0; k < shell.size(); ++k) {
          const auto at = k * kStride + static_cast<std::size_t>(a);
          REQUIRE(near.square[at] == shell[k].square);
          REQUIRE(near.atom[at] == shell[k].atom);
          REQUIRE(near.x[at] == shell[k].x);
          REQUIRE(near.y[at] == shell[k].y);
          REQUIRE(near.z[at] == shell[k].z);
        }
        for (std::size_t k = shell.size(); k < 4; ++k) {
          REQUIRE(near.atom[k * kStride + static_cast<std::size_t>(a)] == kBegin + a);
        }
      }
      const auto sums = [&](auto compensated, auto exact) {
        constexpr bool keepsSum = decltype(compensated)::value;
        constexpr bool keepsProduct = decltype(exact)::value;
        std::vector<double> got(8 * static_cast<std::size_t>(atoms));
        Set::template shells<keepsSum, keepsProduct>(near, kStride, count.data(), atoms, places,
                                                     kShellNorm.data(), got.data());
        for (int a = 0; a < atoms; ++a) {
          std::array<rgsafemath::Sum2, 7> held;
          ShellRow row;
          for (const Bond &bond : want[static_cast<std::size_t>(a)]) {
            const std::array<double, 8> x{bond.x}, y{bond.y}, z{bond.z};
            std::array<double, 7> term{};
#ifdef RGSAFEMATH_LANES_X86
            seams::harmonics::sse2::octupole(x.data(), y.data(), z.data(), 1, kShellNorm.data(),
                                             nullptr, term.data(), 1);
#else
            seams::harmonics::scalar::octupole(x.data(), y.data(), z.data(), 1, kShellNorm.data(),
                                               nullptr, term.data(), 1);
#endif
            for (std::size_t c = 0; c < 7; ++c) {
              held[c].add(term[c]);
              row.value[c] += term[c];
            }
          }
          for (std::size_t c = 0; keepsSum && c < 7; ++c) row.value[c] = held[c].value();
          row.value[7] = ShellRow::product<keepsProduct>(row.value.data(), row.value.data());
          for (std::size_t c = 0; c < 8; ++c) {
            CAPTURE(atoms, a, c, keepsSum, keepsProduct);
            REQUIRE(got[8 * static_cast<std::size_t>(a) + c] == row.value[c]);
          }
        }
      };
      sums(std::false_type{}, std::false_type{});
      sums(std::false_type{}, std::true_type{});
      sums(std::true_type{}, std::false_type{});
      sums(std::true_type{}, std::true_type{});
    };
    onEveryShellSet([&](auto set) {
      check(set, std::true_type{}, std::true_type{});
      check(set, std::true_type{}, std::false_type{});
      check(set, std::false_type{}, std::true_type{});
      check(set, std::false_type{}, std::false_type{});
    });
  }
}

TEST_CASE("correlations side by side keep the bits of one bond at a time", "[rgsafemath][chill]") {
  constexpr int kAtoms = 53;
  constexpr int kFrom = 5;
  constexpr int kStride = 48;
  constexpr double kLeast = 1e-12;
  Draw draw;
  const auto check = [&](int slots, auto exact, auto closed) {
    constexpr bool keepsError = decltype(exact)::value;
    constexpr bool inclusive = decltype(closed)::value;
    // The two ends of a bond can have their sums in different tables. Some
    // shells cancel and have no correlation.
    std::array<std::vector<double>, 2> tables;
    for (auto &rows : tables) {
      rows.resize(8 * kAtoms);
      for (std::size_t i = 0; i < kAtoms; ++i) {
        const double size = i % 7 == 3 ? 0.0 : i % 7 == 4 ? 1e-9 : 1.0;
        for (std::size_t c = 0; c < 7; ++c) rows[8 * i + c] = size * draw(-1.0, 1.0);
        rows[8 * i + 7] = ShellRow::product<keepsError>(&rows[8 * i], &rows[8 * i]);
      }
    }
    const auto per = static_cast<std::size_t>(slots);
    std::vector<int> atom(per * kAtoms), kept(kAtoms);
    for (int &j : atom) j = static_cast<int>(draw(0.0, kAtoms));
    for (int &many : kept) many = static_cast<int>(draw(0.0, slots + 1.0));
    kept[6] = kept[8] = kept[9] = slots;
    const auto one = [&](std::size_t i, std::size_t s) {
      const double *a = &tables[0][8 * i];
      const double *b = &tables[1][8 * static_cast<std::size_t>(atom[per * i + s])];
      return a[7] > kLeast && b[7] > kLeast
                 ? ShellRow::product<keepsError>(a, b) / std::sqrt(a[7] * b[7])
                 : 0.0;
    };
    // Three of the correlations are the edges, where closed and open differ.
    std::array<double, 3> edge{one(6, 0), one(8, 1), one(9, 2)};
    std::sort(edge.begin(), edge.end());
    onEveryShellSet([&](auto set) {
      std::vector<int> staggered(kAtoms, 99), eclipsed(kAtoms, 99);
      std::vector<double> value(per * kStride, -7.0), kind(per * kStride, -7.0);
      for (const bool values : {true, false}) {
        decltype(set)::template correlations<keepsError, inclusive>(
            tables[0].data(), tables[1].data(),
            seams::harmonics::ShellEnds{atom.data(), kept.data(), slots}, kFrom, kAtoms, kLeast,
            edge.data(), staggered.data(), eclipsed.data(),
            values ? seams::harmonics::SavedColumns{value.data(), kind.data(), kStride}
                   : seams::harmonics::SavedColumns{});
        for (std::size_t i = 0; i < kAtoms; ++i) {
          CAPTURE(i, slots, keepsError, inclusive, values);
          if (i < kFrom) {
            REQUIRE(staggered[i] == 99);
            REQUIRE(eclipsed[i] == 99);
            continue;
          }
          int low = 0, middle = 0;
          for (std::size_t s = 0; s < static_cast<std::size_t>(kept[i]); ++s) {
            const double c = one(i, s);
            REQUIRE(value[s * kStride + i - kFrom] == c);
            const auto bond = chill::classifyBond(c, {edge[0], edge[1], edge[2], 4}, inclusive);
            REQUIRE(kind[s * kStride + i - kFrom] == static_cast<double>(static_cast<int>(bond)));
            low += bond == molSys::bond_type::staggered;
            middle += bond == molSys::bond_type::eclipsed;
          }
          REQUIRE(staggered[i] == low);
          REQUIRE(eclipsed[i] == middle);
        }
      }
    });
  };
  for (const int slots : {4, 7}) {
    check(slots, std::false_type{}, std::false_type{});
    check(slots, std::false_type{}, std::true_type{});
    check(slots, std::true_type{}, std::false_type{});
    check(slots, std::true_type{}, std::true_type{});
  }
}

TEST_CASE("a row of switches is the switch of every distance", "[rgsafemath][smooth_cv]") {
  const auto sw = GENERATE(smooth::makeSwitch(2.9, 0.0, 12, 24, 5.0, 6.0),
                           smooth::makeSwitch(0.5, 2.7, 6, 13, 4.0, 4.1),
                           smooth::makeSwitch(2.9, 0.0, 100, 1100, 5.0, 6.0));
  Draw draw;
  for (std::size_t n = 0; n <= 19; ++n) {
    std::vector<double> at(n);
    for (double &r : at) {
      r = draw(0.0, 6.5);
    }
    if (n > 4) {
      at[0] = 0.0;
      at[1] = sw.d0;
      at[2] = sw.d0 + sw.r0;
      at[3] = sw.dOn;
      at[4] = sw.dMax;
    }
    std::vector<double> value(n);
    std::vector<double> slope(n);
    std::vector<std::vector<double>> seen;
    ON_EVERY_WIDTH(smooth, switchRow(sw, at.data(), n, value.data(), slope.data());
                   seen.push_back(value); seen.push_back(slope))
    for (std::size_t k = 2; k < seen.size(); ++k) {
      REQUIRE(seen[k] == seen[k - 2]);
    }
    for (std::size_t k = 0; k < n; ++k) {
      double one = 0.0;
      const double single = sw(at[k], one);
      CAPTURE(n, k, at[k]);
      REQUIRE_THAT(value[k], WithinRel(single, 1e-11) || WithinAbs(single, 1e-300));
      REQUIRE_THAT(slope[k], WithinRel(one, 1e-11) || WithinAbs(one, 1e-300));
    }
  }
}

TEST_CASE("general switches retain small derivatives on every width", "[rgsafemath][smooth_cv]") {
  // Compare with the derivative of (1 - x^n) / (1 - x^m). The samples
  // include the removable singularity and powers far below one ulp at 1.
  const auto sw = GENERATE(smooth::makeSwitch(1, 0, 6, 13, 2, 3),
                           smooth::makeSwitch(1, 0, 12, 13, 2, 3),
                           smooth::makeSwitch(1, 0, 100, 1100, 2, 3),
                           smooth::makeSwitch(1, 0, 999, 1000, 2, 3));
  const double at[] = {0x1p-14, 0.125, 0.5, 0.75, 0.9375, 1.0, 1.125, 1.5, 0.25};
  constexpr std::size_t count = std::size(at);
  std::vector<double> value(count), slope(count);
  std::vector<std::vector<double>> seen;
  ON_EVERY_WIDTH(smooth, switchRow(sw, at, count, value.data(), slope.data());
                 seen.push_back(slope))
  for (const auto &row : seen) {
    REQUIRE(row == seen.front());
    for (std::size_t i = 0; i < count; ++i) {
      const long double x = at[i];
      const long double exact = dseams_test::switchDerivative(sw.n, sw.m, x);
      CAPTURE(sw.n, sw.m, x);
      // A rounded reciprocal can cost one unit per power on the far side.
      const double tolerance = x > 1 ? 2e-13 : 3e-15;
      REQUIRE_THAT(row[i], WithinRel(static_cast<double>(exact), tolerance));
    }
  }
}

TEST_CASE("Large powers retain the remainder of the distance ratio", "[rgsafemath][smooth_cv]") {
  const auto sw = GENERATE(smooth::makeSwitch(1, 0, 100, 1100, 2, 3),
                           smooth::makeSwitch(1, 0, 2047, 4095, 2, 3),
                           smooth::makeSwitch(1, 0, 2047, 4096, 2, 3),
                           smooth::makeSwitch(1, 0, 2048, 4096, 2, 3));
  // The distances are exact. The reciprocal of each rounds before
  // exponentiation in a calculation that keeps only the leading part.
  const double at[] = {9.0 / 8, 17.0 / 16, 513.0 / 512};
  constexpr auto count = std::size(at);
  std::array<double, count> value{}, slope{};
  const auto check = [&] {
    for (std::size_t i = 0; i < count; ++i) {
      CAPTURE(sw.n, sw.m, at[i]);
      const long double x = at[i];
      const auto a = std::pow(x, sw.n);
      const auto b = std::pow(x, sw.m);
      const auto s = (1 - a) / (1 - b);
      const auto ds = (sw.m * b * s - sw.n * a) / (x * (1 - b));
      REQUIRE_THAT(value[i], WithinRel(static_cast<double>(s), 2e-15));
      REQUIRE_THAT(slope[i], WithinRel(static_cast<double>(ds), 2e-15));
    }
  };
  ON_EVERY_WIDTH(smooth, switchRow(sw, at, count, value.data(), slope.data()); check())
}

TEST_CASE("A small length scale restores switch slopes on every width", "[rgsafemath][smooth_cv]") {
  // At x = 2^-242, x^5 rounds to zero, but 6 x^5 / r0 is normal.
  // On the other side, x^-6 or x^-7 vanishes before division by r.
  for (int m : {12, 13}) {
    const auto sw = smooth::makeSwitch(0x1p-520, 0, 6, m, 2, 3);
    const double far = m == 12 ? 0x1p-320 : 0x1p-355;
    const double upper = m == 12 ? -6 * 0x1p-880 : -7 * 0x1p-800;
    const double lower = -6 * 0x1p-690;
    const double at[] = {0x1p-762, far, 0, sw.r0, far, 0x1p-762, 3, 4, far};
    const double middle = -3.0 * (m - 6) / (m * sw.r0);
    const double expected[] = {lower, upper, 0, middle, upper, lower, 0, 0, upper};
    std::vector<double> value(std::size(at)), slope(std::size(at));
    std::vector<std::vector<double>> seen;
    ON_EVERY_WIDTH(smooth, switchRow(sw, at, std::size(at), value.data(), slope.data());
                   seen.push_back(slope))
    for (const auto &row : seen) {
      REQUIRE(row == seen.front());
      for (std::size_t i = 0; i < row.size(); ++i) {
        CAPTURE(i, m);
        REQUIRE_THAT(row[i], WithinRel(expected[i], 2e-15));
      }
    }
  }
}

TEST_CASE("Tapering preserves finite switch slopes at short lengths", "[rgsafemath][smooth_cv]") {
  const auto check = [](const smooth::RationalSwitch &sw, double r, double expected) {
    CAPTURE(sw.r0, sw.m, sw.dMax, r);
    const double at[] = {r, 0, sw.dMax, r, sw.dMax, r, 0, sw.dMax, r};
    std::array<double, std::size(at)> value{}, slope{};
    ON_EVERY_WIDTH(smooth, switchRow(sw, at, std::size(at), value.data(), slope.data());
                   for (std::size_t i = 0; i < std::size(at); ++i) {
                     const double want = at[i] == r ? expected : 0.0;
                     REQUIRE_THAT(slope[i], WithinRel(want, 2e-15));
                   })
  };
  for (int m : {12, 13}) {
    // At u = 2^-640, u^2 underflows before division by the width.
    check(smooth::makeSwitch(1, 0, 6, m, 0, 0x1p-380), 0x1p-1020, -30 * 0x1p-900);

    // At the midpoint both terms contribute even when x^(6-m)
    // rounds to zero. The taper is 1/2 and r times its slope is -15/16.
    const double r = m == 12 ? 0x1p-300 : 0x1p-325;
    const double factor = 0.5 * (m - 6) + 15.0 / 16;
    check(smooth::makeSwitch(0x1p-500, 0, 6, m, 0, 2 * r), r, -factor * 0x1p-900);

    // At one step below the cutoff the untapered derivative overflows.
    // Changing units must scale the derivative by the reciprocal length.
    const double end = 0x1p-1030;
    const double x = 1 - 0x1p-44;
    double unitSlope = 0;
    smooth::makeSwitch(1, 0, 6, m, 0, 1)(x, unitSlope);
    check(smooth::makeSwitch(end, 0, 6, m, 0, end), x * end, std::ldexp(unitSlope, 1030));
  }
}

TEST_CASE("Subnormal lengths retain the distance ratio", "[rgsafemath][smooth_cv]") {
  // The quotient 5/6 has a long tail. Scaling both lengths together
  // keeps that tail when a thousandth power magnifies the error.
  const auto unit = smooth::makeSwitch(1.25, 0, 100, 1100, 2, 3);
  double rate = 0;
  const double expected = unit(1.5, rate);
  const auto tiny = smooth::makeSwitch(0x1.4p-1050, 0, 100, 1100, 2, 3);
  const double r = 0x1.8p-1050;
  double value = 0, slope = 0;
  ON_EVERY_WIDTH(smooth, switchRow(tiny, &r, 1, &value, &slope);
                 REQUIRE(value == expected);
                 REQUIRE_THAT(slope, WithinRel(std::ldexp(rate, 1050), 2e-15)))
  ON_EVERY_WIDTH(smooth, switchRow(tiny, &r, 1, &value, nullptr); REQUIRE(value == expected))

  // When the far power is one, the value has fewer significant bits
  // than its derivative. The leading slope is -r0 / r^2.
  const auto linear = smooth::makeSwitch(0x1p-1074, 0, 2, 3, 2, 3);
  const double far = 0x1.8p-31;
  ON_EVERY_WIDTH(smooth, switchRow(linear, &far, 1, &value, &slope);
                 REQUIRE_THAT(slope, WithinRel(-4.0 / 9 * 0x1p-1012, 2e-15)))
}

TEST_CASE("A single switch gives the same bits as its place in a full row",
          "[rgsafemath][smooth_cv]") {
  const auto sw = GENERATE(smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, 3.2),
                           smooth::makeSwitch(0.3, 2.6, 6, 13, 3.0, 3.2),
                           smooth::makeSwitch(0.3, 2.6, 100, 1100, 3.0, 3.2));
  const auto word = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  const double at[] = {0.0, 2.6, 2.71, 3.13, 2.91, 3.2, 3.0, 2.9};
  std::array<double, std::size(at)> values{}, slopes{};
  ON_EVERY_WIDTH(smooth, switchRow(sw, at, std::size(at), values.data(), slopes.data());
                 for (std::size_t i = 0; i < std::size(at); ++i) {
                   CAPTURE(sw.m, i);
                   double slope = 0.0;
                   REQUIRE(word(sw(at[i], slope)) == word(values[i]));
                   REQUIRE(word(slope) == word(slopes[i]));
                   REQUIRE(word(sw.evaluate(at[i], nullptr)) == word(values[i]));
                 })
}

TEST_CASE("Value-only switches stop at the end of a partial row", "[rgsafemath][smooth_cv]") {
  const auto sw = GENERATE(smooth::makeSwitch(1, 0, 6, 12, 2, 3),
                           smooth::makeSwitch(1, 0, 6, 13, 2, 3),
                           smooth::makeSwitch(1, 0, 2048, 4096, 2, 3));
  const double at[] = {0, 0.75, 1, 1.125, 2, 2.25, 2.75, 3, 1.0625};
  for (std::size_t n = 1; n <= std::size(at); ++n) {
    CAPTURE(sw.n, sw.m, n);
    std::vector<double> value(n + 1, -1.0), both(n + 1, -1.0), slope(n + 1, -1.0);
    ON_EVERY_WIDTH(smooth, switchRow(sw, at, n, both.data(), slope.data());
                   REQUIRE(both[n] == -1);
                   REQUIRE(slope[n] == -1))
    ON_EVERY_WIDTH(smooth, switchRow(sw, at, n, value.data(), nullptr); REQUIRE(value == both))
  }
}

TEST_CASE("areas of five-membered rings add up on every width", "[rgsafemath][coverage]") {
  Draw draw;
  for (int nl = 1; nl <= 5; ++nl) {
    for (const int stride : {8, 16, 24}) {
      std::vector<double> left(static_cast<std::size_t>(3 * nl));
      std::vector<double> right(static_cast<std::size_t>(3 * stride));
      std::vector<double> weight(static_cast<std::size_t>(nl * stride));
      for (auto *v : {&left, &right}) {
        for (double &a : *v) {
          a = draw(-9.0, 9.0);
        }
      }
      for (double &w : weight) {
        w = draw(-1.0, 1.0) > 0.0 ? 0.5 : 0.0;
      }
      std::array<Long, 3> want{};
      for (int plane = 0; plane < 3; ++plane) {
        for (int i = 0; i < nl; ++i) {
          for (int j = 0; j < stride; ++j) {
            want[static_cast<std::size_t>(plane)] +=
                std::fabs(static_cast<Long>(left[static_cast<std::size_t>(plane * nl + i)]) +
                          right[static_cast<std::size_t>(plane * stride + j)]) *
                weight[static_cast<std::size_t>(i * stride + j)];
          }
        }
      }
      std::array<double, 3> sum{};
      std::vector<std::array<double, 3>> seen;
      ON_EVERY_WIDTH(seams::coverage,
                     pairAreas(left.data(), nl, right.data(), stride, weight.data(), sum.data());
                     seen.push_back(sum))
      for (const auto &got : seen) {
        REQUIRE(got == seen[0]);
      }
      for (std::size_t plane = 0; plane < 3; ++plane) {
        REQUIRE_THAT(sum[plane], WithinRel(static_cast<double>(want[plane]), 32.0 * kUlp));
      }
    }
  }
}

TEST_CASE("sides of the vertices of a Voronoi cell", "[rgsafemath][voronoi]") {
  Draw draw;
  constexpr double band = 0.05;
  for (std::size_t n = 1; n < 40; ++n) {
    const auto at = points(n, 1.0, draw);
    const std::array<double, 3> normal = {draw(-1.0, 1.0), draw(-1.0, 1.0), draw(-1.0, 1.0)};
    const double offset = draw(-0.8, 0.8);
    const int count = static_cast<int>(n);
    std::vector<double> want(n);
    int first = -1;
    int snappedFirst = -1;
    bool close = false;
    bool snappedClose = false;
    for (std::size_t i = 0; i < n; ++i) {
      want[i] = apart(dot3(normal[0], normal[1], normal[2], at[0][i], at[1][i], at[2][i]) - offset);
      first = first < 0 && want[i] > band ? static_cast<int>(i) : first;
      snappedFirst = snappedFirst < 0 && want[i] > 0.5 * band ? static_cast<int>(i) : snappedFirst;
      close = close || std::fabs(want[i]) <= band;
      snappedClose = snappedClose || std::fabs(want[i]) <= 0.5 * band;
    }
    std::vector<double> side(at[0].size());
    bool near = false;
    int found = -2;
    const auto check = [&] {
      REQUIRE(found == first);
      REQUIRE(near == close);
      REQUIRE(std::equal(want.begin(), want.end(), side.begin()));
      near = false;
    };
    const auto again = [&] { std::copy(want.begin(), want.end(), side.begin()); };
    const auto snapped = [&] {
      REQUIRE(found == snappedFirst);
      REQUIRE(near == snappedClose);
      for (std::size_t i = 0; i < n; ++i) {
        REQUIRE(side[i] == (std::fabs(want[i]) <= 0.5 * band ? 0.0 : want[i]));
      }
      near = false;
      again();
    };
    RESULT_ON_EVERY_WIDTH(found =, seams::voronoi,
                          vertexSides(at[0].data(), at[1].data(), at[2].data(), count, normal[0],
                                      normal[1], normal[2], offset, band, side.data(), near),
                          check());
    again();
    RESULT_ON_EVERY_WIDTH(found =, seams::voronoi, snapSides(side.data(), count, 0.5 * band, near),
                          snapped())

    // Degrees over the whole range of a byte, and limits at both ends of it.
    std::vector<std::uint8_t> degree(n);
    for (std::size_t i = 0; i < n; ++i) {
      degree[i] = static_cast<std::uint8_t>(i * 37 % 256);
    }
    for (const int least : {-1, 0, 3, 127, 128, 200, 255, 256}) {
      std::vector<int> gone;
      for (std::size_t i = 0; i < n; ++i) {
        if (want[i] > 0.0 || degree[i] < least) {
          gone.push_back(static_cast<int>(i));
        }
      }
      std::vector<int> list(n);
      RESULT_ON_EVERY_WIDTH(found =, seams::voronoi,
                            goneVertices(want.data(), degree.data(), least, count, list.data()),
                            REQUIRE(std::vector<int>(list.begin(), list.begin() + found) == gone))
    }
  }
}

TEST_CASE("neighbours whose plane reaches the hull of a cell", "[rgsafemath][voronoi]") {
  Draw draw;
  const std::array<double, 3> lower = {-0.4, -0.5, -0.3};
  const std::array<double, 3> upper = {0.5, 0.4, 0.6};
  const std::array<double, 3> p = {0.1, 0.2, -0.3};
  std::size_t kept = 0;
  std::size_t missed = 0;
  for (std::size_t n = 0; n < 60; ++n) {
    const auto at = points(n, 2.0, draw);
    for (const std::size_t room : {n + 1, std::size_t{3}}) {
      std::vector<int> want;
      std::array<std::vector<double>, 4> values;
      for (std::size_t i = 0; i < n && want.size() < room; ++i) {
        const std::array<double, 3> d = {p[0] - at[0][i], p[1] - at[1][i], p[2] - at[2][i]};
        const double square = dot3(d[0], d[1], d[2], d[0], d[1], d[2]);
        if (!(square > 0.5 && square <= 3.0)) {
          continue;
        }
        double support = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
          support += d[k] * (d[k] >= 0.0 ? upper[k] : lower[k]);
        }
        // The draw puts no plane within the margin of the hull.
        if (support < 0.5 * square) {
          ++missed;
          continue;
        }
        ++kept;
        want.push_back(static_cast<int>(i));
        for (std::size_t k = 0; k < 3; ++k) {
          values[k].push_back(d[k]);
        }
        values[3].push_back(square);
      }
      std::vector<int> index(room);
      std::array<std::vector<double>, 4> out;
      for (auto &v : out) {
        v.resize(room);
      }
      const rgsafemath::lanes::Kept hits{index.data(),  out[0].data(), out[1].data(),
                                         out[2].data(), out[3].data(), static_cast<int>(room)};
      int found = 0;
      const auto check = [&] {
        REQUIRE(std::vector<int>(index.begin(), index.begin() + found) == want);
        for (std::size_t k = 0; k < 4; ++k) {
          REQUIRE(std::equal(values[k].begin(), values[k].end(), out[k].begin()));
        }
      };
      RESULT_ON_EVERY_WIDTH(found =, seams::voronoi,
                            withinHull(p[0], p[1], p[2], at[0].data(), at[1].data(), at[2].data(),
                                       static_cast<int>(n), 0.5, 3.0, lower.data(), upper.data(),
                                       1e-14, hits),
                            check())
    }
  }
  REQUIRE(kept > 100);
  REQUIRE(missed > 100);
}

TEST_CASE("corners of a radical cell on either side of a plane", "[rgsafemath][radical]") {
  Draw draw;
  constexpr double band = 0.5;
  for (std::size_t n = 0; n < 40; ++n) {
    auto at = points(n, 1.0, draw);
    for (std::size_t i = 1; i < n; i += 3) {
      at[1][i] = std::numeric_limits<double>::quiet_NaN();
    }
    std::vector<int> want;
    std::vector<double> sides;
    int under = 0;
    for (std::size_t i = 0; i < n; ++i) {
      sides.push_back(apart(dot3(0.48, -0.6, 0.64, at[0][i], at[1][i], at[2][i]) - 0.25));
      if (sides[i] > band) {
        want.push_back(static_cast<int>(i));
      }
      under += sides[i] < -band ? 1 : 0;
    }
    std::vector<double> side(at[0].size() + 1, 7.0);
    std::vector<int> above(at[0].size() + 1, -7);
    std::pair<int, int> found;
    const auto check = [&] {
      REQUIRE(std::vector<int>(above.begin(), above.begin() + found.first) == want);
      REQUIRE(found.second == under);
      for (std::size_t i = 0; i < n; ++i) {
        const bool same = side[i] == sides[i] || (std::isnan(side[i]) && std::isnan(sides[i]));
        REQUIRE(same);
      }
      REQUIRE(side.back() == 7.0);
      REQUIRE(above.back() == -7);
    };
    RESULT_ON_EVERY_WIDTH(found =, seams::radical,
                          splitCorners(at[0].data(), at[1].data(), at[2].data(),
                                       static_cast<int>(n), 0.48, -0.6, 0.64, 0.25, band,
                                       side.data(), above.data()),
                          check())
  }
}

TEST_CASE("cosines between unit vectors add up on every width", "[rgsafemath][trajectory]") {
  Draw draw;
  for (std::size_t n = 0; n < 40; ++n) {
    const std::size_t row = (n + 7) / 8 * 8;
    std::vector<double> a(3 * row, 0.0);
    std::vector<double> b(3 * row, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (auto *v : {&a, &b}) {
        // The first pair has a cosine that rounds to more than one.
        std::array<double, 3> p = {1.0 + kUlp, 0.0, 0.0};
        if (i > 0) {
          p = {draw(-1.0, 1.0), draw(-1.0, 1.0), draw(-1.0, 1.0)};
          const double size = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
          for (double &x : p) {
            x /= size;
          }
        }
        for (std::size_t k = 0; k < 3; ++k) {
          (*v)[k * row + i] = p[k];
        }
      }
    }
    std::array<double, 8> first{};
    std::array<double, 8> second{};
    for (std::size_t i = 0; i < row; ++i) {
      const double cosine = std::clamp(
          dot3(a[i], a[row + i], a[2 * row + i], b[i], b[row + i], b[2 * row + i]), -1.0, 1.0);
      first[i % 8] = apart(first[i % 8] + cosine);
      second[i % 8] = apart(second[i % 8] + apart(cosine * cosine));
    }
    const auto total = [](const std::array<double, 8> &v) {
      return apart(apart(apart(v[0] + v[4]) + apart(v[2] + v[6])) +
                   apart(apart(v[1] + v[5]) + apart(v[3] + v[7])));
    };
    double sum = 0.25;
    double square = 0.5;
    const auto check = [&] {
      REQUIRE(sum == apart(0.25 + total(first)));
      REQUIRE(square == apart(0.5 + total(second)));
      sum = 0.25;
      square = 0.5;
    };
    RESULT_ON_EVERY_WIDTH(, traj, addCosines(a.data(), b.data(), n, row, sum, square), check())
  }
}
