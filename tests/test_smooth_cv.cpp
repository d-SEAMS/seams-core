// Copyright (c) d-SEAMS developers
// Smooth collective variables: gradients, continuity, and the 0/1 limit.
//
// Every gradient is checked against a central difference of the value with
// step h = 1e-5 A. The truncation error is h^2 |f'''| / 6. The third
// derivative of the switch used here (r0 = 0.3 A, n = 6, m = 12, taper over
// 0.5 A) stays below 1.2e3 A^-3, which bounds the error of ds/dr by 2e-8;
// a variable adds such terms over the few dozen bonds an atom reaches
// through its rings, each scaled by weights at most one. The rounding error
// is about 1e-16 |f| / h, below 1e-8 for |f| < 1e3. A bound of
// 1e-6 (1 + |g|) is above both, and an analytic gradient that is wrong in
// one term is off by the size of that term, 1e-2 or more here.

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include "ice_ih.hpp"
#include "seams.h"

#include <catch2/catch_test_macros.hpp>

#include <cage_affiliation.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <ring_count.hpp>
#include <smooth_cv.hpp>
#include <topo_bulk.hpp>
#include <topo_one_dim.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

bool algebraicRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                         const std::vector<double> &wcol, int maxRing, std::vector<double> &out);
bool ringCountJoin(int n, const std::vector<int> &off, const std::vector<int> &col,
                   const std::vector<double> &wcol, int maxRing, std::vector<double> &out);

namespace {

constexpr double kStep = 1e-5;

struct Frame {
  std::vector<double> xyz;
  double box9[9]{};
  std::size_t n = 0;
};

double lengthOf(const Frame &f, int d) { return f.box9[3 + d] - f.box9[d]; }

void wrap(Frame &f) {
  for (std::size_t i = 0; i < f.n; ++i) {
    for (int d = 0; d < 3; ++d) {
      double &x = f.xyz[3 * i + static_cast<std::size_t>(d)];
      const double l = lengthOf(f, d);
      x -= std::floor((x - f.box9[d]) / l) * l;
    }
  }
}

// Uniform [-amp, amp) from two words of mt19937. The engine sequence is
// fixed by the standard; std::uniform_real_distribution is not, so the same
// seed must not go through it.
double uniformDisplacement(std::mt19937 &rng, double amp) {
  const auto lo = static_cast<std::uint64_t>(rng());
  const auto hi = static_cast<std::uint64_t>(rng());
  const auto bits = ((hi << 32) | lo) >> 11;
  const double unit = static_cast<double>(bits) * 0x1.0p-53;
  return (unit * 2.0 - 1.0) * amp;
}

// Ideal ice Ih with every coordinate moved by up to amp, so that bond
// lengths spread over the soft part of the switch.
Frame jitteredIce(int nx, int ny, int nz, double amp, unsigned seed) {
  const IceIhCell cell = iceIhOrtho(nx, ny, nz);
  Frame f;
  f.xyz = cell.xyz;
  std::copy(cell.box9, cell.box9 + 9, f.box9);
  f.n = static_cast<std::size_t>(cell.n);
  std::mt19937 rng(seed);
  for (double &x : f.xyz) {
    x += uniformDisplacement(rng, amp);
  }
  wrap(f);
  return f;
}

// The ice atoms within radius of the cell centre, centred on `at`, not
// wrapped and with no cell.
Frame iceBall(double radius, std::array<double, 3> at, double amp, unsigned seed) {
  const Frame ice = jitteredIce(3, 3, 3, amp, seed);
  std::array<double, 3> mid{};
  for (int d = 0; d < 3; ++d) {
    mid[static_cast<std::size_t>(d)] = 0.5 * lengthOf(ice, d);
  }
  Frame f;
  for (std::size_t i = 0; i < ice.n; ++i) {
    double r2 = 0.0;
    for (std::size_t d = 0; d < 3; ++d) {
      const double x = ice.xyz[3 * i + d] - mid[d];
      r2 += x * x;
    }
    if (r2 < radius * radius) {
      for (std::size_t d = 0; d < 3; ++d) {
        f.xyz.push_back(ice.xyz[3 * i + d] - mid[d] + at[d]);
      }
      ++f.n;
    }
  }
  return f;
}

// iceBall in a cubic box of side box, so that the cluster straddles a
// periodic boundary.
Frame iceCluster(double radius, double box, std::array<double, 3> at, double amp,
                 unsigned seed) {
  Frame f = iceBall(radius, at, amp, seed);
  f.box9[3] = f.box9[4] = f.box9[5] = box;
  wrap(f);
  return f;
}

// The tilted cell of the triclinic BOP test: edges 7 A, every tilt 3.4 A.
// Its faces are 6.14 A apart, so pairs from 3.07 A to 3.5 A have a shorter
// Euclidean image than the wrapped fractional difference.
constexpr double kTilted[9] = {0.0, 0.0, 0.0, 7.0, 7.0, 7.0, 3.4, 3.4, 3.4};

// Wraps the fractional coordinates of every atom of a cell given as
// ox, oy, oz, lx, ly, lz, xy, xz, yz into [0, 1).
void wrapTilted(Frame &f) {
  const double lx = f.box9[3];
  const double ly = f.box9[4];
  const double lz = f.box9[5];
  const double xy = f.box9[6];
  const double xz = f.box9[7];
  const double yz = f.box9[8];
  for (std::size_t i = 0; i < f.n; ++i) {
    double *p = f.xyz.data() + 3 * i;
    double sz = (p[2] - f.box9[2]) / lz;
    double sy = (p[1] - f.box9[1] - yz * sz) / ly;
    double sx = (p[0] - f.box9[0] - xy * sy - xz * sz) / lx;
    sx -= std::floor(sx);
    sy -= std::floor(sy);
    sz -= std::floor(sz);
    p[0] = f.box9[0] + lx * sx + xy * sy + xz * sz;
    p[1] = f.box9[1] + ly * sy + yz * sz;
    p[2] = f.box9[2] + lz * sz;
  }
}

// Atoms whose fractional coordinates lie outside [0, 1), the ones
// wrapTilted moves through a face. A bitwise compare of the wrapped
// Cartesian point also counts a round trip that a contracted multiply-add
// perturbs, which on macOS wrapped 26 of 31 and failed the precondition.
std::size_t tiltedFacesCrossed(const Frame &f) {
  const double lx = f.box9[3];
  const double ly = f.box9[4];
  const double lz = f.box9[5];
  const double xy = f.box9[6];
  const double xz = f.box9[7];
  const double yz = f.box9[8];
  std::size_t crossed = 0;
  for (std::size_t i = 0; i < f.n; ++i) {
    const double *p = f.xyz.data() + 3 * i;
    const double sz = (p[2] - f.box9[2]) / lz;
    const double sy = (p[1] - f.box9[1] - yz * sz) / ly;
    const double sx = (p[0] - f.box9[0] - xy * sy - xz * sz) / lx;
    crossed += static_cast<std::size_t>(sx < 0.0 || sx >= 1.0 || sy < 0.0 || sy >= 1.0 ||
                                        sz < 0.0 || sz >= 1.0);
  }
  return crossed;
}

struct Api {
  seams_system *sys = nullptr;
  seams_cv *cv = nullptr;
  Frame frame;

  Api(const Frame &f, double r0, double d0, int n, int m, double dOn, double dMax,
      int maxRing)
      : frame(f) {
    sys = seams_system_create();
    REQUIRE(sys != nullptr);
    REQUIRE(seams_system_set_atoms(sys, frame.xyz.data(), frame.n, frame.box9, 9, nullptr,
                                   nullptr) == SEAMS_OK);
    REQUIRE(seams_cv_create(r0, d0, n, m, dOn, dMax, maxRing, &cv) == SEAMS_OK);
  }
  ~Api() {
    seams_cv_destroy(cv);
    seams_system_destroy(sys);
  }
  Api(const Api &) = delete;
  Api &operator=(const Api &) = delete;

  void rebuild(double skin) {
    REQUIRE(seams_cv_rebuild(cv, sys, 0, nullptr, 0, skin) == SEAMS_OK);
  }
  void place(const std::vector<double> &xyz) {
    REQUIRE(seams_system_set_positions(sys, xyz.data(), frame.n, nullptr, 0) == SEAMS_OK);
  }
  double value(int kind, int arg, std::vector<double> *grad = nullptr) {
    double v = 0.0;
    if (grad != nullptr) {
      grad->assign(3 * frame.n, 0.0);
    }
    REQUIRE(seams_cv_value(cv, sys, kind, arg, &v, grad ? grad->data() : nullptr,
                           grad ? grad->size() : 0) == SEAMS_OK);
    return v;
  }
  std::vector<double> states(std::vector<double> *grad = nullptr) {
    std::size_t count = 0;
    REQUIRE(seams_cv_states(cv, sys, nullptr, 0, &count, nullptr, 0) == SEAMS_OK);
    std::vector<double> chi(count, 0.0);
    if (grad != nullptr) {
      grad->assign(count * 3 * frame.n, 0.0);
    }
    REQUIRE(seams_cv_states(cv, sys, chi.data(), chi.size(), &count,
                            grad ? grad->data() : nullptr, grad ? grad->size() : 0) ==
            SEAMS_OK);
    return chi;
  }
};

// Central differences of f over every coordinate, with the frame restored
// after each pair of evaluations.
template <class F> std::vector<double> centralDifference(Api &api, F &&f) {
  std::vector<double> xyz = api.frame.xyz;
  std::vector<double> out(xyz.size(), 0.0);
  for (std::size_t c = 0; c < xyz.size(); ++c) {
    const double x = xyz[c];
    xyz[c] = x + kStep;
    api.place(xyz);
    const double up = f();
    xyz[c] = x - kStep;
    api.place(xyz);
    const double down = f();
    xyz[c] = x;
    out[c] = (up - down) / (2.0 * kStep);
  }
  api.place(xyz);
  return out;
}

void requireClose(const std::vector<double> &analytic, const std::vector<double> &numeric,
                  const std::string &what) {
  REQUIRE(analytic.size() == numeric.size());
  double worst = 0.0;
  double norm = 0.0;
  for (std::size_t c = 0; c < analytic.size(); ++c) {
    const double err = std::abs(analytic[c] - numeric[c]) / (1.0 + std::abs(analytic[c]));
    worst = std::max(worst, err);
    norm = std::max(norm, std::abs(analytic[c]));
  }
  INFO(what << ": worst scaled error " << worst << ", largest entry " << norm);
  REQUIRE(norm > 1e-3);
  REQUIRE(worst < 1e-6);
}

void checkGradient(Api &api, int kind, int arg, const std::string &what) {
  std::vector<double> grad;
  api.value(kind, arg, &grad);
  const auto fd = centralDifference(api, [&] { return api.value(kind, arg); });
  requireClose(grad, fd, what);
}

// Bonds whose raw coordinate difference spans more than half the cell, so
// they are measured through a periodic image.
int bondsAcrossBoundary(const Frame &f, double cutoff) {
  int count = 0;
  for (std::size_t i = 0; i < f.n; ++i) {
    for (std::size_t j = i + 1; j < f.n; ++j) {
      double r2 = 0.0;
      bool wrapped = false;
      for (int d = 0; d < 3; ++d) {
        double x = f.xyz[3 * j + static_cast<std::size_t>(d)] -
                   f.xyz[3 * i + static_cast<std::size_t>(d)];
        const double l = lengthOf(f, d);
        if (std::abs(x) > 0.5 * l) {
          wrapped = true;
          x -= std::round(x / l) * l;
        }
        r2 += x * x;
      }
      count += static_cast<int>(wrapped && r2 < cutoff * cutoff);
    }
  }
  return count;
}

// Switch shared by the soft cases: half weight near 2.85 A, taper from 3.0
// to 3.5 A, so the jittered ice bonds sit on the slope.
constexpr double kR0 = 0.3;
constexpr double kD0 = 2.6;
constexpr int kN = 6;
constexpr int kM = 12;
constexpr double kOn = 3.0;
constexpr double kMax = 3.5;

} // namespace

TEST_CASE("rational switch matches its derivative and tapers to zero", "[smooth_cv]") {
  double s = 0.0;
  double ds = 0.0;
  // x = 1 is the removable singularity of (1 - x^n) / (1 - x^m).
  REQUIRE(seams_switch_rational(kD0 + kR0, kR0, kD0, kN, kM, kOn, kMax, &s, &ds) == SEAMS_OK);
  REQUIRE(std::abs(s - static_cast<double>(kN) / kM) < 1e-14);
  REQUIRE(seams_switch_rational(1.0, kR0, kD0, kN, kM, kOn, kMax, &s, &ds) == SEAMS_OK);
  REQUIRE(s == 1.0);
  REQUIRE(ds == 0.0);
  REQUIRE(seams_switch_rational(kMax, kR0, kD0, kN, kM, kOn, kMax, &s, &ds) == SEAMS_OK);
  REQUIRE(s == 0.0);
  REQUIRE(ds == 0.0);
  for (double r = kD0 + 0.01; r < kMax; r += 0.0173) {
    double up = 0.0;
    double down = 0.0;
    double unused = 0.0;
    REQUIRE(seams_switch_rational(r, kR0, kD0, kN, kM, kOn, kMax, &s, &ds) == SEAMS_OK);
    REQUIRE(seams_switch_rational(r + kStep, kR0, kD0, kN, kM, kOn, kMax, &up, &unused) ==
            SEAMS_OK);
    REQUIRE(seams_switch_rational(r - kStep, kR0, kD0, kN, kM, kOn, kMax, &down, &unused) ==
            SEAMS_OK);
    INFO("r = " << r);
    REQUIRE(std::abs((up - down) / (2.0 * kStep) - ds) < 1e-7);
    REQUIRE(s > 0.0);
    REQUIRE(s <= 1.0);
  }
  // Near d_max the taper is (1 - u)^3 (1 + 3u + 6u^2) <= 10 (1 - u)^3 and
  // its slope 30 u^2 (1 - u)^2 / width, and the rational factor is at most
  // one, so s and ds/dr vanish as the cube and the square of the distance.
  const double width = kMax - kOn;
  for (double delta : {1e-2, 1e-3, 1e-4}) {
    REQUIRE(seams_switch_rational(kMax - delta, kR0, kD0, kN, kM, kOn, kMax, &s, &ds) ==
            SEAMS_OK);
    const double u = delta / width;
    INFO("delta = " << delta);
    REQUIRE(s <= 10.0 * u * u * u);
    REQUIRE(std::abs(ds) <= 31.0 * u * u / width);
  }
  // m = 0 selects 2n, as in PLUMED.
  double s0 = 0.0;
  REQUIRE(seams_switch_rational(2.9, kR0, kD0, kN, 0, kOn, kMax, &s0, nullptr) == SEAMS_OK);
  REQUIRE(seams_switch_rational(2.9, kR0, kD0, kN, 2 * kN, kOn, kMax, &s, nullptr) == SEAMS_OK);
  REQUIRE(s0 == s);
  REQUIRE(seams_switch_rational(2.9, 0.0, kD0, kN, kM, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_switch_rational(2.9, kR0, kD0, kN, kN, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_switch_rational(2.9, kR0, kD0, kN, kM, kMax, kOn, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_switch_rational(2.9, kR0, kOn + 0.1, kN, kM, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_switch_rational(-1.0, kR0, kD0, kN, kM, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
}

TEST_CASE("A switch that rounds to one keeps its nonzero slope", "[smooth_cv]") {
  double s = 0.0, derivative = 0.0;
  REQUIRE(seams_switch_rational(0x1p-14, 1.0, 0.0, 6, 12, 2.0, 3.0,
                                &s, &derivative) == SEAMS_OK);
  // (1 + x^6)^-1 rounds to one. Its derivative rounds to -6 x^5.
  REQUIRE(s == 1.0);
  REQUIRE(derivative == -6.0 * 0x1p-70);
}

TEST_CASE("the switch slope at d0 is the right derivative", "[smooth_cv]") {
  // Past d0, R = 1 - x^n + O(x^(n+1)) with m = 2n, so the right derivative
  // at d0 is -1 / r0 for n = 1 and 0 for n >= 2, and the forward difference
  // is within h / r0^2 = 1.2e-4 / A of it. At d0 = 0 that is the only side.
  for (const double d0 : {0.0, kD0}) {
    for (const int n : {1, 2, 3}) {
      double s = 0.0;
      double ds = 0.0;
      double up = 0.0;
      double unused = 0.0;
      REQUIRE(seams_switch_rational(d0, kR0, d0, n, 0, kOn, kMax, &s, &ds) == SEAMS_OK);
      REQUIRE(seams_switch_rational(d0 + kStep, kR0, d0, n, 0, kOn, kMax, &up, &unused) ==
              SEAMS_OK);
      const double right = n == 1 ? -1.0 / kR0 : 0.0;
      INFO("d0 = " << d0 << ", n = " << n << ", ds/dr = " << ds);
      REQUIRE(s == 1.0);
      REQUIRE(std::abs(ds - right) <= 1e-12 / kR0);
      REQUIRE(std::abs((up - s) / kStep - right) < 2e-4);
    }
  }
}

TEST_CASE("large switch exponents stay finite past x = 1", "[smooth_cv]") {
  // x^(m-1) overflows for these exponents. With m = 2n, R = 1 / (1 + x^n),
  // within a relative 1e-300 of y^n for y = 1 / x, and ds/dr is
  // -n R / (r - d0) T + R T'.
  double s = 0.0;
  double ds = 0.0;
  const double r = kD0 + 2.0 * kR0;
  REQUIRE(seams_switch_rational(r, kR0, kD0, 1000, 0, kOn, kMax, &s, &ds) == SEAMS_OK);
  const double y = kR0 / (r - kD0);
  const double u = (r - kOn) / (kMax - kOn);
  const double taper = 1.0 - u * u * u * (10.0 - 15.0 * u + 6.0 * u * u);
  const double dTaper = -30.0 * u * u * (1.0 - u) * (1.0 - u) / (kMax - kOn);
  const double rational = std::pow(y, 1000);
  INFO("s = " << s << ", ds/dr = " << ds);
  REQUIRE(rational > 1e-305);
  REQUIRE(std::abs(s - rational * taper) < 1e-10 * rational * taper);
  const double slope = -1000.0 * rational / (r - kD0) * taper + rational * dTaper;
  REQUIRE(std::abs(ds - slope) < 1e-10 * std::abs(slope));
  double up = 0.0;
  double down = 0.0;
  REQUIRE(seams_switch_rational(r + kStep, kR0, kD0, 1000, 0, kOn, kMax, &up, nullptr) ==
          SEAMS_OK);
  REQUIRE(seams_switch_rational(r - kStep, kR0, kD0, 1000, 0, kOn, kMax, &down, nullptr) ==
          SEAMS_OK);
  REQUIRE(std::abs((up - down) / (2.0 * kStep) - ds) < 1e-4 * std::abs(ds));
  // x = 40 with n = 200: R is about 1e-320, below the normal doubles.
  REQUIRE(seams_switch_rational(3.0, 0.01, kD0, 200, 400, kOn, kMax, &s, &ds) == SEAMS_OK);
  REQUIRE(std::isfinite(s));
  REQUIRE(std::isfinite(ds));
  REQUIRE(s >= 0.0);
  REQUIRE(s < 1e-300);
}

TEST_CASE("every finite switch argument gives a finite result or SEAMS_ERR_RANGE",
          "[smooth_cv]") {
  constexpr double kTiny = 1e-310;
  constexpr int kIntMax = std::numeric_limits<int>::max();
  double s = -1.0;
  double ds = -1.0;
  // A slope of order 1 / r0 or 1 / (d_max - d_on) beyond the largest double
  // is an error and leaves both outputs alone; s alone is still available.
  REQUIRE(seams_switch_rational(0.5 * kTiny, kTiny, 0.0, kN, kM, kOn, kMax, &s, &ds) ==
          SEAMS_ERR_RANGE);
  REQUIRE(s == -1.0);
  REQUIRE(ds == -1.0);
  REQUIRE(seams_switch_rational(0.5 * kTiny, kTiny, 0.0, kN, kM, kOn, kMax, &s, nullptr) ==
          SEAMS_OK);
  REQUIRE(s > 0.9);
  REQUIRE(s <= 1.0);
  s = -1.0;
  REQUIRE(seams_switch_rational(0.5 * kTiny, kR0, 0.0, kN, kM, 0.0, kTiny, &s, &ds) ==
          SEAMS_ERR_RANGE);
  REQUIRE(s == -1.0);
  REQUIRE(seams_switch_rational(0.5 * kTiny, kR0, 0.0, kN, kM, 0.0, kTiny, &s, nullptr) ==
          SEAMS_OK);
  REQUIRE(std::isfinite(s));
  // m = 0 doubles n, which must fit in an int. Exponents above 4096 are
  // rejected even when 2n still fits.
  REQUIRE(seams_switch_rational(1.0, kR0, kD0, kIntMax, 0, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_switch_rational(1.0, kR0, kD0, kIntMax / 2 + 1, 0, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  s = -1.0;
  REQUIRE(seams_switch_rational(1.0, kR0, kD0, kIntMax / 2, 0, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(s == -1.0);
  REQUIRE(std::string(seams_last_error_message()).find("4096") != std::string::npos);

  const double huge = std::numeric_limits<double>::max();
  const std::array<std::pair<int, int>, 6> exponents{
      {{1, 0}, {2, 0}, {6, 12}, {50, 0}, {1000, 0}, {999, 1000}}};
  std::size_t checked = 0;
  std::size_t refused = 0;
  for (const double r0 : {kTiny, 1e-200, 1e-6, kR0, 1e6, 1e300, huge}) {
    for (const double d0 : {0.0, kD0}) {
      const std::array<std::array<double, 2>, 3> tapers{
          {{d0, d0 + 1e-12}, {kOn, kMax}, {1e300, huge}}};
      for (const auto &[n, m] : exponents) {
        for (const auto &[on, max] : tapers) {
          for (const double r : {0.0, d0, d0 + r0, d0 + 0.5 * r0, 0.5 * (on + max), 2.99, 3.2,
                                 std::nextafter(max, 0.0), 1e299, 1e301}) {
            if (!std::isfinite(r)) {
              continue;
            }
            s = -1.0;
            ds = -1.0;
            const seams_status status = seams_switch_rational(r, r0, d0, n, m, on, max, &s, &ds);
            INFO("r = " << r << ", r0 = " << r0 << ", d0 = " << d0 << ", n = " << n
                        << ", m = " << m << ", d_on = " << on << ", d_max = " << max);
            REQUIRE((status == SEAMS_OK || status == SEAMS_ERR_RANGE));
            if (status == SEAMS_OK) {
              REQUIRE(std::isfinite(s));
              REQUIRE(std::isfinite(ds));
            } else {
              REQUIRE(s == -1.0);
              REQUIRE(ds == -1.0);
              ++refused;
            }
            REQUIRE(seams_switch_rational(r, r0, d0, n, m, on, max, &s, nullptr) == SEAMS_OK);
            REQUIRE(std::isfinite(s));
            REQUIRE(s >= 0.0);
            REQUIRE(s <= 1.0 + 1e-15);
            ++checked;
          }
        }
      }
    }
  }
  INFO(checked << " arguments, " << refused << " slopes out of range");
  REQUIRE(checked > 2000);
  REQUIRE(refused > 0);
}

TEST_CASE("weights of one reproduce the primitive rings and the HC basal test",
          "[smooth_cv]") {
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys, "traj/ice1h.lammpstrj", 1, -1) == SEAMS_OK);
  seams_neighbours *nb = nullptr;
  REQUIRE(seams_neighbours_build(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, &nb) == SEAMS_OK);
  std::size_t nOff = 0;
  std::size_t nnz = 0;
  REQUIRE(seams_neighbours_copy(nb, nullptr, 0, &nOff, nullptr, 0, &nnz) == SEAMS_OK);
  std::vector<int> off(nOff);
  std::vector<int> cols(nnz);
  REQUIRE(seams_neighbours_copy(nb, off.data(), nOff, &nOff, cols.data(), nnz, &nnz) ==
          SEAMS_OK);
  seams_neighbours_destroy(nb);
  const int n = static_cast<int>(nOff) - 1;
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
    for (int k = off[static_cast<std::size_t>(i)]; k < off[static_cast<std::size_t>(i) + 1];
         ++k) {
      rows[static_cast<std::size_t>(i)].push_back(cols[static_cast<std::size_t>(k)]);
    }
  }

  smooth::Topology topo = smooth::buildTopology(rows, 6);
  const std::vector<double> ones(topo.edges.size(), 1.0);
  smooth::indexHexPairs(topo, ones);
  const std::vector<double> w = smooth::ringWeights(topo, ones);
  std::set<std::vector<int>> soft;
  for (int r = 0; r < topo.ringCount(); ++r) {
    const double wr = w[static_cast<std::size_t>(r)];
    REQUIRE((wr == 0.0 || wr == 1.0));
    if (wr == 1.0) {
      std::vector<int> ring(topo.ringAtoms.begin() + topo.ringOff[static_cast<std::size_t>(r)],
                            topo.ringAtoms.begin() +
                                topo.ringOff[static_cast<std::size_t>(r) + 1]);
      std::sort(ring.begin(), ring.end());
      soft.insert(ring);
    }
  }

  seams_rings *rings = nullptr;
  REQUIRE(seams_rings_find(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, &rings) == SEAMS_OK);
  std::set<std::vector<int>> hard;
  std::vector<std::vector<int>> hexes;
  std::vector<int> atoms(16);
  for (int k = 0; k < seams_rings_count(rings); ++k) {
    std::size_t len = 0;
    REQUIRE(seams_rings_vertices(rings, k, atoms.data(), atoms.size(), &len) == SEAMS_OK);
    std::vector<int> ring(atoms.begin(), atoms.begin() + static_cast<std::ptrdiff_t>(len));
    if (len == 6) {
      hexes.push_back(ring);
    }
    std::sort(ring.begin(), ring.end());
    hard.insert(ring);
  }
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
  REQUIRE(hard.size() == 256);
  REQUIRE(soft == hard);

  // The oracle runs ring::basalConditions both ways on every pair of
  // primitive hexagons; the soft count must equal it at weights 0 and 1.
  int oracle = 0;
  for (std::size_t a = 0; a < hexes.size(); ++a) {
    for (std::size_t b = a + 1; b < hexes.size(); ++b) {
      oracle += static_cast<int>(ring::basalConditions(rows, hexes[a], hexes[b]) ||
                                 ring::basalConditions(rows, hexes[b], hexes[a]));
    }
  }
  REQUIRE(oracle > 0);
  const double pairs = smooth::hexBasalPairs(topo, ones, w, nullptr, nullptr);
  REQUIRE(pairs == static_cast<double>(oracle));
}

TEST_CASE("ring and hexagon-pair gradients match central differences", "[smooth_cv]") {
  Frame ice = jitteredIce(3, 2, 2, 0.15, 7);
  // Shift the crystal so the cell faces cut through rings.
  for (std::size_t i = 0; i < ice.n; ++i) {
    ice.xyz[3 * i] += 1.3;
    ice.xyz[3 * i + 1] += 0.7;
  }
  wrap(ice);
  REQUIRE(bondsAcrossBoundary(ice, kMax) > 10);
  Api api(ice, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.4);
  REQUIRE(api.value(SEAMS_CV_RING_COUNT, 6) > 1.0);
  checkGradient(api, SEAMS_CV_RING_COUNT, 0, "ring count, every size");
  checkGradient(api, SEAMS_CV_RING_COUNT, 6, "ring count, six");
  checkGradient(api, SEAMS_CV_RING_ATOMS, 6, "ring atoms, six");
  checkGradient(api, SEAMS_CV_HEX_BASAL_PAIRS, 0, "hexagon basal pairs");
}

TEST_CASE("gyration gradients match central differences across the boundary", "[smooth_cv]") {
  const Frame cluster = iceCluster(6.5, 30.0, {0.5, 29.6, 15.0}, 0.15, 11);
  REQUIRE(cluster.n > 30);
  REQUIRE(bondsAcrossBoundary(cluster, kMax) > 5);
  Api api(cluster, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.4);
  const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1);
  // The unwrapped cluster has the radius of gyration of a ball of radius
  // about 6.5 A, not one stretched over the 30 A cell.
  REQUIRE(rg2 > 9.0);
  REQUIRE(rg2 < 30.0);
  REQUIRE(api.value(SEAMS_CV_GYRATION_VOLUME, 6) > 0.0);
  checkGradient(api, SEAMS_CV_GYRATION_RG2, -1, "rg2, uniform");
  checkGradient(api, SEAMS_CV_GYRATION_RG2, 6, "rg2, six-ring weights");
  checkGradient(api, SEAMS_CV_GYRATION_VOLUME, -1, "volume, uniform");
  checkGradient(api, SEAMS_CV_GYRATION_VOLUME, 0, "volume, ring weights");
  checkGradient(api, SEAMS_CV_GYRATION_E2, -1, "e2, uniform");
  checkGradient(api, SEAMS_CV_GYRATION_E2, 6, "e2, six-ring weights");
}

TEST_CASE("translation through the boundary leaves values and gradients alone",
          "[smooth_cv]") {
  const Frame cluster = iceCluster(6.5, 30.0, {15.0, 15.0, 15.0}, 0.15, 11);
  Frame moved = cluster;
  for (std::size_t i = 0; i < moved.n; ++i) {
    moved.xyz[3 * i] += 14.6;
    moved.xyz[3 * i + 2] -= 14.8;
  }
  wrap(moved);
  REQUIRE(bondsAcrossBoundary(moved, kMax) > bondsAcrossBoundary(cluster, kMax));
  Api a(cluster, kR0, kD0, kN, kM, kOn, kMax, 6);
  Api b(moved, kR0, kD0, kN, kM, kOn, kMax, 6);
  a.rebuild(0.4);
  b.rebuild(0.4);
  const std::array<std::pair<int, int>, 7> cvs{{{SEAMS_CV_RING_COUNT, 6},
                                                {SEAMS_CV_RING_ATOMS, 0},
                                                {SEAMS_CV_HEX_BASAL_PAIRS, 0},
                                                {SEAMS_CV_GYRATION_RG2, -1},
                                                {SEAMS_CV_GYRATION_VOLUME, 6},
                                                {SEAMS_CV_GYRATION_RG2, 0},
                                                {SEAMS_CV_GYRATION_E2, -1}}};
  for (const auto &[kind, arg] : cvs) {
    std::vector<double> ga;
    std::vector<double> gb;
    const double va = a.value(kind, arg, &ga);
    const double vb = b.value(kind, arg, &gb);
    INFO("kind " << kind << " arg " << arg);
    REQUIRE(std::abs(va - vb) <= 1e-9 * (1.0 + std::abs(va)));
    for (std::size_t c = 0; c < ga.size(); ++c) {
      REQUIRE(std::abs(ga[c] - gb[c]) <= 1e-9 * (1.0 + std::abs(ga[c])));
    }
  }
}

TEST_CASE("the gyration volume has a kink where the cluster becomes flat", "[smooth_cv]") {
  // A planar hexagon has det G = 0, so V = 0 with a zero gradient. Lifting
  // one atom by h leaves the in-plane block of G alone and makes det G
  // proportional to h^2, so V = c |h|, with slopes of opposite sign on the
  // two sides of the plane.
  const double pi = std::acos(-1.0);
  Frame hex;
  hex.n = 6;
  for (int k = 0; k < 6; ++k) {
    const double t = k * pi / 3.0;
    hex.xyz.insert(hex.xyz.end(),
                   {10.0 + 2.75 * std::cos(t), 10.0 + 2.75 * std::sin(t), 10.0});
  }
  hex.box9[3] = hex.box9[4] = hex.box9[5] = 20.0;
  Api api(hex, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.3);
  std::vector<double> grad;
  REQUIRE(api.value(SEAMS_CV_GYRATION_VOLUME, -1, &grad) == 0.0);
  REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
  REQUIRE(api.value(SEAMS_CV_GYRATION_RG2, -1) > 0.0);
  double slope = 0.0;
  for (const double h : {1e-2, 1e-3, -1e-3, -1e-2}) {
    std::vector<double> xyz = hex.xyz;
    xyz[2] += h;
    api.place(xyz);
    const double v = api.value(SEAMS_CV_GYRATION_VOLUME, -1, &grad);
    if (slope == 0.0) {
      slope = v / std::abs(h);
    }
    INFO("h = " << h << ", V = " << v << ", dV/dz0 = " << grad[2]);
    REQUIRE(slope > 1.0);
    REQUIRE(std::abs(v / std::abs(h) - slope) < 1e-9 * slope);
    REQUIRE(std::abs(grad[2] - std::copysign(slope, h)) < 1e-6 * slope);
  }
}

TEST_CASE("the gyration eigenvalue product keeps a nonzero gradient on a flat cluster",
          "[smooth_cv]") {
  // A regular hexagon of radius 2.75 A lies in a plane, so det G = 0 and
  // the ellipsoid volume and its gradient are 0. The in-plane eigenvalues
  // are each r^2 / 2, so e2 = r^4 / 4. The radial derivative on the atom
  // at angle 0 is r^3 / 6.
  const double pi = std::acos(-1.0);
  const double radius = 2.75;
  Frame hex;
  hex.n = 6;
  for (int k = 0; k < 6; ++k) {
    const double t = k * pi / 3.0;
    hex.xyz.insert(hex.xyz.end(),
                   {10.0 + radius * std::cos(t), 10.0 + radius * std::sin(t), 10.0});
  }
  hex.box9[3] = hex.box9[4] = hex.box9[5] = 20.0;
  Api api(hex, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.3);
  std::vector<double> grad;
  REQUIRE(api.value(SEAMS_CV_GYRATION_VOLUME, -1, &grad) == 0.0);
  REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
  const double e2 = api.value(SEAMS_CV_GYRATION_E2, -1, &grad);
  const double r2 = radius * radius;
  INFO("e2 " << e2);
  REQUIRE(std::abs(e2 - r2 * r2 / 4.0) < 1e-9);
  REQUIRE(std::abs(grad[0] - radius * r2 / 6.0) < 1e-8);
  REQUIRE(std::abs(grad[1]) < 1e-9);
  REQUIRE(grad[2] == 0.0);
  REQUIRE(std::abs(*std::max_element(grad.begin(), grad.end(), [](double a, double b) {
            return std::abs(a) < std::abs(b);
          })) > 1.0);
  checkGradient(api, SEAMS_CV_GYRATION_E2, -1, "e2, planar hexagon");
  checkGradient(api, SEAMS_CV_GYRATION_E2, 6, "e2, planar hexagon, six-ring weights");
}

TEST_CASE("a non-compact gyration selection stays finite", "[smooth_cv]") {
  // Four corners of a square of side 4.5 A in a cell of width 10 A. The
  // diagonal is 6.36 A, more than half the cell, and no periodic image
  // shortens every pair, so the selection is not compact. No bond is
  // listed. The placement is the Euclidean minimum image from the first
  // atom. The value and the gradient stay finite, with no NaN.
  Frame f;
  f.n = 4;
  f.xyz = {0.0, 0.0, 5.0, 4.5, 0.0, 5.0, 0.0, 4.5, 5.0, 4.5, 4.5, 5.0};
  f.box9[3] = f.box9[4] = f.box9[5] = 10.0;
  Api api(f, 0.3, 0.0, 6, 12, 0.5, 1.0, 6);
  api.rebuild(0.2);
  std::size_t edges = 1;
  REQUIRE(seams_cv_topology(api.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 0);
  for (const int kind : {SEAMS_CV_GYRATION_RG2, SEAMS_CV_GYRATION_VOLUME, SEAMS_CV_GYRATION_E2}) {
    std::vector<double> grad;
    const double v = api.value(kind, -1, &grad);
    INFO("kind " << kind << " value " << v);
    REQUIRE(std::isfinite(v));
    REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return std::isfinite(g); }));
  }
  const double side = 4.5;
  const double e2 = api.value(SEAMS_CV_GYRATION_E2, -1);
  REQUIRE(std::abs(e2 - side * side * side * side / 16.0) < 1e-9);
  REQUIRE(api.value(SEAMS_CV_GYRATION_VOLUME, -1) == 0.0);
  checkGradient(api, SEAMS_CV_GYRATION_E2, -1, "e2, non-compact square");
  checkGradient(api, SEAMS_CV_GYRATION_RG2, -1, "rg2, non-compact square");
}

TEST_CASE("ring-weighted gyration drops to 0 when the last ring breaks", "[smooth_cv]") {
  // The ring-weighted values are ratios over the total participation W, so
  // an equilateral triangle keeps Rg^2 = side^2 / 3 while W fades and has
  // Rg^2 = 0 once its bonds pass d_max. With r0 = 1 A the ring weight at a
  // side of 3.49 A is still about 1e-13. Unit weights stay continuous.
  const double pi = std::acos(-1.0);
  auto triangle = [pi](double side) {
    std::vector<double> xyz;
    const double radius = side / std::sqrt(3.0);
    for (int k = 0; k < 3; ++k) {
      const double t = 2.0 * k * pi / 3.0;
      xyz.insert(xyz.end(), {10.0 + radius * std::cos(t), 10.0 + radius * std::sin(t), 10.0});
    }
    return xyz;
  };
  Frame f;
  f.n = 3;
  f.xyz = triangle(3.4);
  f.box9[3] = f.box9[4] = f.box9[5] = 20.0;
  Api api(f, 1.0, kD0, kN, kM, kOn, kMax, 3);
  api.rebuild(0.3);
  for (const double side : {3.4, 3.49, 3.51}) {
    api.place(triangle(side));
    std::vector<double> grad;
    const double ring = api.value(SEAMS_CV_RING_COUNT, 3);
    const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, 3, &grad);
    const double plain = api.value(SEAMS_CV_GYRATION_RG2, -1);
    INFO("side " << side << ": ring weight " << ring << ", ring Rg2 " << rg2);
    REQUIRE(std::abs(plain - side * side / 3.0) < 1e-12);
    const double e2 = side * side * side * side / 36.0;
    if (side < kMax) {
      REQUIRE(ring > 0.0);
      REQUIRE(std::abs(rg2 - side * side / 3.0) < 1e-9);
      REQUIRE(std::abs(api.value(SEAMS_CV_GYRATION_E2, 3, &grad) - e2) < 1e-9);
      REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return std::isfinite(g); }));
    } else {
      REQUIRE(ring == 0.0);
      REQUIRE(rg2 == 0.0);
      REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
      REQUIRE(api.value(SEAMS_CV_GYRATION_E2, 3, &grad) == 0.0);
      REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
      REQUIRE(std::abs(api.value(SEAMS_CV_GYRATION_E2, -1) - e2) < 1e-9);
    }
  }
}

TEST_CASE("triclinic gyration places an unbonded part by its Euclidean minimum image",
          "[smooth_cv][triclinic]") {
  // The pair of the triclinic BOP test is 3.330796 A apart through its
  // nearest image, while the wrapped fractional difference is 5.399463 A.
  // No bond joins them, so the second atom is placed from the first.
  Frame f;
  f.xyz = {0.0, 0.0, 0.0, 4.79, 2.26, 1.05};
  f.n = 2;
  std::copy(kTilted, kTilted + 9, f.box9);
  Api api(f, 0.2, 2.5, 6, 0, 2.7, 2.9, 6);
  api.rebuild(0.16);
  std::size_t edges = 1;
  REQUIRE(seams_cv_topology(api.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 0);
  const std::array<double, 3> d{4.79 - 7.0, 2.26, 1.05};
  const double d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  REQUIRE(std::abs(std::sqrt(d2) - 3.330796) < 1e-6);
  std::vector<double> grad;
  const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1, &grad);
  INFO("rg2 " << rg2);
  REQUIRE(std::abs(rg2 - 2.773550) < 1e-12);
  // Two atoms of weight one: Rg^2 = |d|^2 / 4 and its gradient is -/+ d / 2.
  for (std::size_t k = 0; k < 3; ++k) {
    REQUIRE(std::abs(grad[k] + 0.5 * d[k]) < 1e-12);
    REQUIRE(std::abs(grad[3 + k] - 0.5 * d[k]) < 1e-12);
  }
  checkGradient(api, SEAMS_CV_GYRATION_RG2, -1, "rg2, unbonded pair in the tilted cell");
}

TEST_CASE("triclinic gyration unwraps a bond stretched past the Smith ball",
          "[smooth_cv][triclinic]") {
  // A pair 3.00 A apart along the normal of the narrowest faces is listed
  // with d_max + skin = 3.06 A. Moving each atom 0.07 A, inside half the
  // skin, stretches it to 3.14 A, past half the face separation (3.07 A),
  // where the wrapped fractional difference is 4.50 A.
  // The first row of the inverse cell matrix, b x c up to scale.
  std::array<double, 3> normal{kTilted[4] * kTilted[5], -kTilted[6] * kTilted[5],
                               kTilted[6] * kTilted[8] - kTilted[4] * kTilted[7]};
  const double norm = std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] +
                                normal[2] * normal[2]);
  for (double &x : normal) {
    x /= norm;
  }
  const std::array<double, 3> mid{6.9, 5.2, 3.5};
  auto pair = [&](double dist) {
    Frame f;
    f.n = 2;
    std::copy(kTilted, kTilted + 9, f.box9);
    for (const double sign : {-0.5, 0.5}) {
      for (std::size_t k = 0; k < 3; ++k) {
        f.xyz.push_back(mid[k] + sign * dist * normal[k]);
      }
    }
    wrapTilted(f);
    return f;
  };
  Api api(pair(3.0), 0.2, 2.5, 6, 0, 2.7, 2.9, 6);
  api.rebuild(0.16);
  std::size_t edges = 0;
  REQUIRE(seams_cv_topology(api.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 1);
  REQUIRE(std::abs(api.value(SEAMS_CV_GYRATION_RG2, -1) - 2.25) < 1e-12);
  const Frame stretched = pair(3.14);
  api.place(stretched.xyz);
  int stale = 1;
  REQUIRE(seams_cv_needs_rebuild(api.cv, api.sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 0);
  api.frame = stretched;
  const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1);
  INFO("rg2 " << rg2);
  REQUIRE(std::abs(rg2 - 0.25 * 3.14 * 3.14) < 1e-12);
  checkGradient(api, SEAMS_CV_GYRATION_RG2, -1, "rg2, stretched bond in the tilted cell");
}

TEST_CASE("a cluster in a triclinic cell has the values and gradients of the cubic cell",
          "[smooth_cv][triclinic]") {
  // The same ice cluster, cut through the faces of a cubic and of a tilted
  // 30 A cell. Its bonds and atoms are the same minimum-image geometry in
  // both, so every variable and gradient agrees to rounding, and the tilted
  // gradients match central differences.
  // Centred on the face centre at fractional (0, 1/2, 1/2) of the tilted cell.
  const double cell[9] = {0.0, 0.0, 0.0, 30.0, 30.0, 30.0, 12.0, -9.0, 10.5};
  const std::array<double, 3> face{0.5 * (cell[6] + cell[7]), 0.5 * (cell[4] + cell[8]),
                                   0.5 * cell[5]};
  const Frame ball = iceBall(6.5, face, 0.15, 11);
  const Frame cubic = iceCluster(6.5, 30.0, face, 0.15, 11);
  Frame tilted = ball;
  std::copy(cell, cell + 9, tilted.box9);
  const std::size_t moved = tiltedFacesCrossed(tilted);
  INFO("atoms wrapped through a tilted face: " << moved << " of " << ball.n);
  REQUIRE(moved > 5);
  REQUIRE(moved + 5 < ball.n);
  wrapTilted(tilted);
  Api a(cubic, kR0, kD0, kN, kM, kOn, kMax, 6);
  Api b(tilted, kR0, kD0, kN, kM, kOn, kMax, 6);
  a.rebuild(0.4);
  b.rebuild(0.4);
  const std::array<std::pair<int, int>, 8> cvs{{{SEAMS_CV_RING_COUNT, 6},
                                                {SEAMS_CV_RING_ATOMS, 0},
                                                {SEAMS_CV_HEX_BASAL_PAIRS, 0},
                                                {SEAMS_CV_GYRATION_RG2, -1},
                                                {SEAMS_CV_GYRATION_RG2, 6},
                                                {SEAMS_CV_GYRATION_VOLUME, -1},
                                                {SEAMS_CV_GYRATION_VOLUME, 0},
                                                {SEAMS_CV_GYRATION_E2, -1}}};
  for (const auto &[kind, arg] : cvs) {
    std::vector<double> ga;
    std::vector<double> gb;
    const double va = a.value(kind, arg, &ga);
    const double vb = b.value(kind, arg, &gb);
    INFO("kind " << kind << " arg " << arg);
    REQUIRE(std::abs(va - vb) <= 1e-9 * (1.0 + std::abs(va)));
    for (std::size_t c = 0; c < ga.size(); ++c) {
      REQUIRE(std::abs(ga[c] - gb[c]) <= 1e-9 * (1.0 + std::abs(ga[c])));
    }
  }
  REQUIRE(b.value(SEAMS_CV_RING_COUNT, 6) > 1.0);
  checkGradient(b, SEAMS_CV_RING_COUNT, 6, "ring count, tilted cell");
  checkGradient(b, SEAMS_CV_HEX_BASAL_PAIRS, 0, "hexagon basal pairs, tilted cell");
  checkGradient(b, SEAMS_CV_GYRATION_RG2, 6, "rg2, six-ring weights, tilted cell");
  checkGradient(b, SEAMS_CV_GYRATION_VOLUME, -1, "volume, uniform, tilted cell");
  checkGradient(b, SEAMS_CV_GYRATION_E2, -1, "e2, uniform, tilted cell");
}

TEST_CASE("pairs beyond d_max in the list change nothing", "[smooth_cv]") {
  // Skin 0 lists pairs to d_max; skin 0.7 lists the near edge of the next
  // shell as well, which adds candidate rings, shortcut paths and hexagon
  // pairs that hold a zero bond weight. The polynomial is the same, so the
  // values and gradients agree to rounding.
  const Frame ice = jitteredIce(3, 2, 2, 0.15, 5);
  Api narrow(ice, kR0, kD0, kN, kM, kOn, kMax, 7);
  Api wide(ice, kR0, kD0, kN, kM, kOn, kMax, 7);
  narrow.rebuild(0.0);
  wide.rebuild(0.7);
  std::size_t edgesN = 0;
  std::size_t ringsN = 0;
  std::size_t edgesW = 0;
  std::size_t ringsW = 0;
  REQUIRE(seams_cv_topology(narrow.cv, &edgesN, &ringsN, nullptr) == SEAMS_OK);
  REQUIRE(seams_cv_topology(wide.cv, &edgesW, &ringsW, nullptr) == SEAMS_OK);
  REQUIRE(edgesW > edgesN);
  REQUIRE(ringsW > ringsN);
  for (const int kind : {SEAMS_CV_RING_COUNT, SEAMS_CV_RING_ATOMS}) {
    for (const int arg : {0, 3, 4, 5, 6, 7}) {
      std::vector<double> gn;
      std::vector<double> gw;
      const double vn = narrow.value(kind, arg, &gn);
      const double vw = wide.value(kind, arg, &gw);
      INFO("kind " << kind << " arg " << arg);
      REQUIRE(std::abs(vn - vw) <= 1e-12 * (1.0 + std::abs(vn)));
      for (std::size_t c = 0; c < gn.size(); ++c) {
        REQUIRE(std::abs(gn[c] - gw[c]) <= 1e-12 * (1.0 + std::abs(gn[c])));
      }
    }
  }
  std::vector<double> gn;
  std::vector<double> gw;
  const double vn = narrow.value(SEAMS_CV_HEX_BASAL_PAIRS, 0, &gn);
  const double vw = wide.value(SEAMS_CV_HEX_BASAL_PAIRS, 0, &gw);
  REQUIRE(vn > 0.0);
  REQUIRE(std::abs(vn - vw) <= 1e-12 * (1.0 + vn));
  for (std::size_t c = 0; c < gn.size(); ++c) {
    REQUIRE(std::abs(gn[c] - gw[c]) <= 1e-12 * (1.0 + std::abs(gn[c])));
  }
}

TEST_CASE("a chord crossing d_max turns a square into two triangles smoothly",
          "[smooth_cv]") {
  // A rhombus of side 2.8 A whose short diagonal sweeps from 3.8 A to
  // 2.9 A, through d_max = 3.5 A. Inside d_max the chord is a shortcut of
  // the square and an edge of two triangles. A count that kept only the
  // hard primitive rings would drop the square by its full weight, about
  // 0.7, where the chord enters; the soft count follows one polynomial on
  // both sides and must agree with a topology that holds the chord
  // throughout.
  const double side = 2.8;
  const double boxLen = 20.0;
  auto rhombus = [&](double chord) {
    Frame f;
    const double half = 0.5 * chord;
    const double h = std::sqrt(side * side - half * half);
    // Centred on x = 0, so the square straddles the periodic boundary.
    f.xyz = {-half, 10.0, 10.0, 0.0, 10.0 - h, 10.0, half, 10.0, 10.0, 0.0, 10.0 + h, 10.0};
    f.n = 4;
    f.box9[3] = f.box9[4] = f.box9[5] = boxLen;
    wrap(f);
    return f;
  };
  Api ref(rhombus(2.9), kR0, kD0, kN, kM, kOn, kMax, 6);
  ref.rebuild(0.0);
  std::size_t edges = 0;
  REQUIRE(seams_cv_topology(ref.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 5);
  // Every atom stays within 0.25 A of its place at a chord of 3.35 A, so
  // skin 0.5 keeps this topology valid over the sweep, and the long
  // diagonal, at least 4.1 A, stays outside the 4.0 A list.
  Api fixed(rhombus(3.35), kR0, kD0, kN, kM, kOn, kMax, 6);
  fixed.rebuild(0.5);
  REQUIRE(seams_cv_topology(fixed.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 5);
  double before = 0.0;
  double slopeBefore = 0.0;
  double far = 0.0;
  bool first = true;
  const double step = 2e-3;
  for (int k = 0; k <= 450; ++k) {
    const double chord = 3.8 - step * k;
    const Frame f = rhombus(chord);
    Api fresh(f, kR0, kD0, kN, kM, kOn, kMax, 6);
    fresh.rebuild(0.0);
    fixed.place(f.xyz);
    std::vector<double> grad;
    const double total = fresh.value(SEAMS_CV_RING_COUNT, 0, &grad);
    const double four = fresh.value(SEAMS_CV_RING_COUNT, 4);
    const double three = fresh.value(SEAMS_CV_RING_COUNT, 3);
    INFO("chord " << chord);
    REQUIRE(std::abs(total - four - three) < 1e-14);
    REQUIRE(std::abs(fixed.value(SEAMS_CV_RING_COUNT, 0) - total) < 1e-14);
    // d total / d chord: atoms 0 and 2 move apart along x and atoms 1 and 3
    // along y, keeping the side length.
    const double h = std::sqrt(side * side - 0.25 * chord * chord);
    const double dh = -0.25 * chord / h;
    const double slope = -0.5 * grad[0] + 0.5 * grad[6] - dh * grad[4] + dh * grad[10];
    if (first) {
      far = four;
      REQUIRE(three == 0.0);
      REQUIRE(far > 0.6);
    } else {
      // With the sides fixed the count is a + b s_c, s_c the chord weight
      // and b = 2 s^2 - s^4 < 1, so it moves by at most max |s'| step and
      // its slope by max |s''| step. Over 2.9 .. 3.8 A the switch has
      // |s'| <= 5 and |s''| <= 36 per A, far below the 0.7 per step a
      // dropped square costs.
      REQUIRE(std::abs(total - before) < 5.0 * step);
      REQUIRE(std::abs(slope - slopeBefore) < 36.0 * step);
    }
    before = total;
    slopeBefore = slope;
    first = false;
    if (k == 450) {
      // At 2.9 A the chord has weight one half: the square keeps half its
      // weight and each triangle has the chord's weight times two sides.
      REQUIRE(std::abs(four - 0.5 * far) < 1e-12);
      REQUIRE(three > 0.5);
    }
  }
}

TEST_CASE("A soft threshold retains its small tail and both slopes", "[smooth_cv]") {
  Frame f;
  f.n = 2;
  f.xyz = {0, 0, 0, 2, 0, 0};
  f.box9[3] = f.box9[4] = f.box9[5] = 20;
  Api api(f, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.0);
  REQUIRE(api.value(SEAMS_CV_GYRATION_RG2, -1) == 1.0);
  for (int k = 0; k < 4; ++k) {
    const double threshold = k < 2 ? -39.0 : 41.0;
    REQUIRE(seams_cv_state_clause(api.cv, k, SEAMS_CV_GYRATION_RG2, -1, threshold, 1.0,
                                  k % 2) == SEAMS_OK);
  }
  const long double e = std::exp(-40.0L);
  const double tail = static_cast<double>(e / (1.0L + e));
  std::vector<double> grad;
  const auto chi = api.states(&grad);
  REQUIRE(chi == api.states());
  REQUIRE(chi.size() == 4);
  for (std::size_t i = 0; i < chi.size(); ++i) {
    CAPTURE(i);
    if (i == 0 || i == 3) {
      REQUIRE(std::abs(chi[i] / tail - 1.0) < 5e-16);
    } else {
      REQUIRE(chi[i] == 1.0);
    }
    const double slope = i % 2 == 1 ? tail : -tail;
    REQUIRE(std::abs(grad[6 * i] / slope + 1.0) < 5e-16);
    REQUIRE(std::abs(grad[6 * i + 3] / slope - 1.0) < 5e-16);
  }
}

TEST_CASE("Gyration retains the fractional centroid in a translated cell", "[smooth_cv]") {
  Frame f;
  f.n = 3;
  constexpr double origin = 0x1p42;
  f.xyz = {origin, 0, 0, origin + 1, 0, 0, origin + 3, 0, 0};
  f.box9[0] = origin;
  f.box9[3] = f.box9[4] = f.box9[5] = 20;
  Api api(f, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.0);
  std::vector<double> grad;
  const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1, &grad);
  REQUIRE(std::abs(rg2 - 14.0 / 9.0) < 5e-16);
  REQUIRE(std::abs(grad[0] + 8.0 / 9.0) < 5e-16);
  REQUIRE(std::abs(grad[6] - 10.0 / 9.0) < 5e-16);
}

TEST_CASE("Gyration counts sites whose squares lie below one rounding step", "[smooth_cv]") {
  // Two unit displacements and eight smaller ones with a zero centroid.
  // The last eight squares add 15.75 * 2^-54, which rounds up to two
  // steps at 2. Adding each square directly to 2 would lose all eight.
  std::array<double, 5> radii{1.0, 0x1p-27, 0x1.4p-27, 0x1.8p-27, 0x1.cp-27};
  for (int pass = 0; pass < 2; ++pass) {
    Frame f;
    f.n = 11;
    f.box9[3] = f.box9[4] = f.box9[5] = 16;
    f.xyz = {0, 0, 0};
    for (double radius : radii) {
      f.xyz.insert(f.xyz.end(), {radius, 0, 0, -radius, 0, 0});
    }
    Api api(f, 0.18, 0.0, 6, 12, 0.3, 0.4, 6);
    api.rebuild(0.0);
    std::vector<double> grad;
    const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1, &grad);
    REQUIRE(rg2 == (2.0 + 0x1p-50) / 11.0);
    for (std::size_t i = 0; i < grad.size(); ++i) {
      REQUIRE(grad[i] == 2.0 * f.xyz[i] / 11.0);
    }
    std::reverse(radii.begin(), radii.end());
  }
}

TEST_CASE("States use the same gyration tensors and gradients as individual calls", "[smooth_cv]") {
  const auto cluster = iceCluster(6.5, 30.0, {29.8, 15.0, 0.4}, 0.15, 13);
  Api api(cluster, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.4);
  std::vector<double> expected;
  int state = 0;
  for (int arg : {-1, 6, 0}) {
    for (int kind : {SEAMS_CV_GYRATION_RG2, SEAMS_CV_GYRATION_VOLUME, SEAMS_CV_GYRATION_E2}) {
      std::vector<double> row;
      const double value = api.value(kind, arg, &row);
      REQUIRE(value > 0.0);
      REQUIRE(seams_cv_state_clause(api.cv, state, kind, arg, value, 1, 1) == SEAMS_OK);
      ++state;
      for (double entry : row) {
        expected.push_back(0.25 * entry);
      }
    }
  }
  std::vector<double> grad;
  const auto chi = api.states(&grad);
  REQUIRE(chi == std::vector<double>(9, 0.5));
  REQUIRE(grad == expected);
  REQUIRE(api.states() == chi);
}

TEST_CASE("A composed state can read the complement of a rounded unit product", "[smooth_cv]") {
  Frame f;
  f.n = 2;
  f.xyz = {0, 0, 0, 2, 0, 0};
  f.box9[3] = f.box9[4] = f.box9[5] = 20;
  Api api(f, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.0);
  for (int k = 0; k < 2; ++k) {
    REQUIRE(seams_cv_state_clause(api.cv, 0, SEAMS_CV_GYRATION_RG2, -1, -39, 1, 1) == SEAMS_OK);
  }
  REQUIRE(seams_cv_state_clause(api.cv, 1, SEAMS_CV_STATE, 0, 0, 0, 0) == SEAMS_OK);
  std::vector<double> grad;
  const auto chi = api.states(&grad);
  const double expected = 2.0 * std::exp(-40.0);
  REQUIRE(chi[0] == 1.0);
  REQUIRE(std::abs(chi[1] / expected - 1.0) < 5e-16);
  REQUIRE(std::abs(grad[6] / expected - 1.0) < 5e-16);

  // Read the first state through another threshold one tail wide.
  REQUIRE(seams_cv_state_clause(api.cv, 2, SEAMS_CV_STATE, 0, 1, expected, 1) == SEAMS_OK);
  const auto nested = api.states(&grad);
  const double reference = 1.0 / (1.0 + std::exp(1.0));
  REQUIRE(std::abs(nested[2] - reference) < 2e-16);
  REQUIRE(std::abs(grad[12] + reference * (1 - reference)) < 3e-16);

  // Each factor rounds to one, but the product no longer does.
  for (int k = 0; k < 96; ++k) {
    REQUIRE(seams_cv_state_clause(api.cv, 3, SEAMS_CV_GYRATION_RG2, -1, -39, 1, 1) == SEAMS_OK);
  }
  REQUIRE(api.states()[3] == std::exp(-96 * std::log1p(std::exp(-40.0))));
}

TEST_CASE("soft states compose and their gradients match central differences",
          "[smooth_cv]") {
  const Frame cluster = iceCluster(6.5, 30.0, {29.8, 15.0, 0.4}, 0.15, 13);
  Api api(cluster, kR0, kD0, kN, kM, kOn, kMax, 6);
  api.rebuild(0.4);
  const double six = api.value(SEAMS_CV_RING_COUNT, 6);
  const double rg2 = api.value(SEAMS_CV_GYRATION_RG2, -1);
  const double e2 = api.value(SEAMS_CV_GYRATION_E2, 6);
  const double pairs = api.value(SEAMS_CV_HEX_BASAL_PAIRS, 0);
  // State 0: many six-rings and a compact cluster. State 1: not state 0.
  // State 2: state 0 and some basal pairs. State 3: six-ring gyration e2.
  REQUIRE(seams_cv_state_clause(api.cv, 0, SEAMS_CV_RING_COUNT, 6, six - 0.5, 1.0, 1) ==
          SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 0, SEAMS_CV_GYRATION_RG2, -1, rg2 + 0.3, 0.5, 0) ==
          SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 1, SEAMS_CV_STATE, 0, 0.0, 0.0, 0) == SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 2, SEAMS_CV_STATE, 0, 0.0, 0.0, 1) == SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 2, SEAMS_CV_HEX_BASAL_PAIRS, 0, pairs - 0.2, 0.4, 1) ==
          SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 3, SEAMS_CV_GYRATION_E2, 6, e2 - 1.0, 2.0, 1) ==
          SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 5, SEAMS_CV_STATE, 0, 0.0, 0.0, 1) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_cv_state_clause(api.cv, 4, SEAMS_CV_STATE, 4, 0.0, 0.0, 1) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_cv_state_clause(api.cv, 4, SEAMS_CV_RING_COUNT, 6, 1.0, 0.0, 1) ==
          SEAMS_ERR_RANGE);

  std::vector<double> grad;
  const std::vector<double> chi = api.states(&grad);
  REQUIRE(chi.size() == 4);
  const double logistic0 = 1.0 / (1.0 + std::exp(-0.5));
  const double logistic1 = 1.0 - 1.0 / (1.0 + std::exp(-(-0.3 / 0.5)));
  REQUIRE(std::abs(chi[0] - logistic0 * logistic1) < 1e-12);
  REQUIRE(std::abs(chi[0] + chi[1] - 1.0) < 1e-14);
  REQUIRE(std::abs(chi[2] - chi[0] / (1.0 + std::exp(-0.5))) < 1e-12);
  REQUIRE(std::abs(chi[3] - logistic0) < 1e-12);
  const std::size_t dim = 3 * cluster.n;
  for (std::size_t k = 0; k < chi.size(); ++k) {
    std::vector<double> row(grad.begin() + static_cast<std::ptrdiff_t>(k * dim),
                            grad.begin() + static_cast<std::ptrdiff_t>((k + 1) * dim));
    std::vector<double> single;
    REQUIRE(std::abs(api.value(SEAMS_CV_STATE, static_cast<int>(k), &single) - chi[k]) <
            1e-14);
    for (std::size_t c = 0; c < dim; ++c) {
      REQUIRE(std::abs(single[c] - row[c]) < 1e-14);
    }
    const auto fd = centralDifference(api, [&] { return api.states()[k]; });
    requireClose(row, fd, "state " + std::to_string(k));
  }
}

TEST_CASE("the list goes stale after half the skin and selections are honoured",
          "[smooth_cv]") {
  Frame ice = jitteredIce(3, 2, 2, 0.1, 3);
  Api api(ice, kR0, kD0, kN, kM, kOn, kMax, 6);
  double v = 0.0;
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 6, &v, nullptr, 0) ==
          SEAMS_ERR_STATE);
  api.rebuild(0.4);
  int stale = -1;
  REQUIRE(seams_cv_needs_rebuild(api.cv, api.sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 0);
  std::vector<double> xyz = ice.xyz;
  xyz[3 * 5] += 0.19;
  api.place(xyz);
  REQUIRE(seams_cv_needs_rebuild(api.cv, api.sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 0);
  xyz[3 * 5] += 0.02;
  api.place(xyz);
  REQUIRE(seams_cv_needs_rebuild(api.cv, api.sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 1);
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 6, &v, nullptr, 0) ==
          SEAMS_ERR_STATE);
  api.rebuild(0.4);
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 6, &v, nullptr, 0) == SEAMS_OK);

  // A selection drops the other atoms from the graph and their gradient.
  std::vector<int> half;
  for (int i = 0; i < static_cast<int>(ice.n) / 2; ++i) {
    half.push_back(i);
  }
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 0, half.data(), half.size(), 0.4) == SEAMS_OK);
  std::vector<double> grad;
  api.value(SEAMS_CV_RING_ATOMS, 0, &grad);
  for (std::size_t i = half.size(); i < ice.n; ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      REQUIRE(grad[3 * i + d] == 0.0);
    }
  }
  const std::vector<int> twice{1, 2, 1};
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 0, twice.data(), twice.size(), 0.4) ==
          SEAMS_ERR_ARG);
  const std::vector<int> outside{1, static_cast<int>(ice.n)};
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 0, outside.data(), outside.size(), 0.4) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 0, nullptr, 0, 5.0) == SEAMS_ERR_BOX);
}

TEST_CASE("collective variables are finite or SEAMS_ERR_RANGE for every finite switch",
          "[smooth_cv]") {
  Frame square;
  square.n = 4;
  square.xyz = {5.0, 5.0, 5.0, 7.0, 5.0, 5.0, 7.0, 7.0, 5.0, 5.0, 7.0, 5.0};
  square.box9[3] = square.box9[4] = square.box9[5] = 20.0;
  {
    // Sides of 2 A at x = 200 with n = 200: R = 200^-200 underflows to 0,
    // and x^399 overflows. The square is present with weight 0.
    Api api(square, 0.002, 1.6, 200, 0, 3.0, 3.5, 4);
    api.rebuild(0.1);
    std::vector<double> grad;
    REQUIRE(api.value(SEAMS_CV_RING_COUNT, 4, &grad) == 0.0);
    REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return std::isfinite(g); }));
    REQUIRE(api.value(SEAMS_CV_GYRATION_RG2, 4, &grad) == 0.0);
    REQUIRE(api.value(SEAMS_CV_GYRATION_E2, 4, &grad) == 0.0);
    REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
  }
  // Sides of exactly d0 = 2 A with n = 1 and r0 = 1e-310 A: the slope there
  // is -1 / r0, beyond the largest double, and the diagonals sit at
  // x = 2.8e309. The square has weight one; its gradient is out of range.
  Api api(square, 1e-310, 2.0, 1, 0, 2.5, 3.0, 4);
  api.rebuild(0.1);
  std::size_t edges = 0;
  REQUIRE(seams_cv_topology(api.cv, &edges, nullptr, nullptr) == SEAMS_OK);
  REQUIRE(edges == 6);
  double v = -1.0;
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 4, &v, nullptr, 0) == SEAMS_OK);
  REQUIRE(std::abs(v - 1.0) < 1e-12);
  v = -1.0;
  std::vector<double> grad(12, -1.0);
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 4, &v, grad.data(),
                         grad.size()) == SEAMS_ERR_RANGE);
  REQUIRE(v == -1.0);
  REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == -1.0; }));
  REQUIRE(seams_cv_state_clause(api.cv, 0, SEAMS_CV_RING_COUNT, 4, 0.5, 0.1, 1) == SEAMS_OK);
  double chi = -1.0;
  std::size_t count = 0;
  REQUIRE(seams_cv_states(api.cv, api.sys, &chi, 1, &count, nullptr, 0) == SEAMS_OK);
  REQUIRE(std::isfinite(chi));
  REQUIRE(chi > 0.99);
  chi = -1.0;
  REQUIRE(seams_cv_states(api.cv, api.sys, &chi, 1, &count, grad.data(), grad.size()) ==
          SEAMS_ERR_RANGE);
  REQUIRE(chi == -1.0);
  REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == -1.0; }));
}

TEST_CASE("switch exponents stop at 4096", "[smooth_cv][limits]") {
  // At the limit, m = 0 selects 2n = 4096 and the value is the closed form
  // y^n / (1 + y^n) for y = 0.9. One past the limit is an error that names
  // 4096 and leaves the outputs untouched.
  const double r = kD0 + kR0 / 0.9;
  REQUIRE(r < kOn);
  const double y = 0.9;
  const double p = std::pow(y, 2048);
  const double expect = p / (1.0 + p);
  double s = 0.0;
  double ds = 0.0;
  REQUIRE(seams_switch_rational(r, kR0, kD0, 2048, 0, kOn, kMax, &s, &ds) == SEAMS_OK);
  INFO("s = " << s << ", expected " << expect << ", ds/dr = " << ds);
  REQUIRE(expect > 1e-300);
  REQUIRE(std::abs(s - expect) <= 1e-8 * expect);
  REQUIRE(std::isfinite(ds));
  REQUIRE(ds < 0.0);
  double up = 0.0;
  double down = 0.0;
  REQUIRE(seams_switch_rational(r + kStep, kR0, kD0, 2048, 0, kOn, kMax, &up, nullptr) ==
          SEAMS_OK);
  REQUIRE(seams_switch_rational(r - kStep, kR0, kD0, 2048, 0, kOn, kMax, &down, nullptr) ==
          SEAMS_OK);
  REQUIRE(std::abs((up - down) / (2.0 * kStep) - ds) <= 1e-2 * std::abs(ds));

  s = 1.25;
  ds = 2.5;
  REQUIRE(seams_switch_rational(r, kR0, kD0, 2049, 0, kOn, kMax, &s, &ds) == SEAMS_ERR_RANGE);
  REQUIRE(s == 1.25);
  REQUIRE(ds == 2.5);
  REQUIRE(std::string(seams_last_error_message()).find("4096") != std::string::npos);
  s = 1.25;
  REQUIRE(seams_switch_rational(r, kR0, kD0, 100, 4097, kOn, kMax, &s, nullptr) ==
          SEAMS_ERR_RANGE);
  REQUIRE(s == 1.25);
  REQUIRE(std::string(seams_last_error_message()).find("4096") != std::string::npos);
}

TEST_CASE("an atom type change invalidates a type-filtered selection", "[smooth_cv][limits]") {
  const double pi = std::acos(-1.0);
  Frame f;
  f.n = 3;
  const double side = 2.0;
  const double radius = side / std::sqrt(3.0);
  for (int k = 0; k < 3; ++k) {
    const double t = 2.0 * k * pi / 3.0;
    f.xyz.insert(f.xyz.end(), {10.0 + radius * std::cos(t), 10.0 + radius * std::sin(t), 10.0});
  }
  f.box9[3] = f.box9[4] = f.box9[5] = 30.0;
  Api api(f, 0.4, 2.5, 6, 12, 3.0, 3.5, 3);
  int types[3] = {1, 1, 1};
  REQUIRE(seams_system_set_atoms(api.sys, f.xyz.data(), f.n, f.box9, 9, types, nullptr) ==
          SEAMS_OK);
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 1, nullptr, 0, 0.2) == SEAMS_OK);
  REQUIRE(std::abs(api.value(SEAMS_CV_RING_COUNT, 3) - 1.0) < 1e-12);

  types[2] = 2;
  REQUIRE(seams_system_set_atoms(api.sys, f.xyz.data(), f.n, f.box9, 9, types, nullptr) ==
          SEAMS_OK);
  int stale = 0;
  REQUIRE(seams_cv_needs_rebuild(api.cv, api.sys, &stale) == SEAMS_OK);
  REQUIRE(stale == 1);
  REQUIRE(seams_cv_rebuild(api.cv, api.sys, 1, nullptr, 0, 0.2) == SEAMS_OK);
  const double after = api.value(SEAMS_CV_RING_COUNT, 3);

  Api fresh(f, 0.4, 2.5, 6, 12, 3.0, 3.5, 3);
  REQUIRE(seams_system_set_atoms(fresh.sys, f.xyz.data(), f.n, f.box9, 9, types, nullptr) ==
          SEAMS_OK);
  REQUIRE(seams_cv_rebuild(fresh.cv, fresh.sys, 1, nullptr, 0, 0.2) == SEAMS_OK);
  const double other = fresh.value(SEAMS_CV_RING_COUNT, 3);
  REQUIRE(after == other);
  REQUIRE(after == 0.0);
}

TEST_CASE("exactly and nearly planar clusters have zero volume and a matching gradient",
          "[smooth_cv][limits]") {
  // The plane z = 0.3 x + 0.2 y is not a coordinate plane, so the
  // determinant of G is a cancellation. A lift of 1e-8 along the normal
  // is coplanar on the scale of the cluster and must stay at volume 0
  // with a zero gradient. Central differences use a step that remains
  // inside that flat neighbourhood.
  const double pi = std::acos(-1.0);
  const double nx = -0.3;
  const double ny = -0.2;
  const double nz = 1.0;
  const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
  auto cloud = [&](double lift) {
    Frame f;
    f.n = 6;
    for (int k = 0; k < 6; ++k) {
      const double t = k * pi / 3.0;
      const double x = 10.0 + 2.75 * std::cos(t);
      const double y = 10.0 + 2.75 * std::sin(t);
      f.xyz.insert(f.xyz.end(), {x, y, 0.3 * x + 0.2 * y});
    }
    f.xyz[0] += lift * nx / nn;
    f.xyz[1] += lift * ny / nn;
    f.xyz[2] += lift * nz / nn;
    f.box9[3] = f.box9[4] = f.box9[5] = 40.0;
    return f;
  };
  for (const double lift : {0.0, 1e-8}) {
    const Frame f = cloud(lift);
    Api api(f, kR0, kD0, kN, kM, 6.0, 8.0, 6);
    api.rebuild(0.4);
    std::vector<double> grad;
    const double v = api.value(SEAMS_CV_GYRATION_VOLUME, -1, &grad);
    INFO("lift " << lift << ", V " << v);
    REQUIRE(v == 0.0);
    REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
    const auto fd = centralDifference(api, [&] { return api.value(SEAMS_CV_GYRATION_VOLUME, -1); });
    REQUIRE(fd.size() == grad.size());
    for (std::size_t c = 0; c < fd.size(); ++c) {
      INFO("component " << c << " fd " << fd[c]);
      REQUIRE(std::abs(fd[c]) < 1e-8);
    }
    const double e2 = api.value(SEAMS_CV_GYRATION_E2, -1, &grad);
    REQUIRE(e2 > 0.0);
    REQUIRE(std::abs(*std::max_element(grad.begin(), grad.end(), [](double a, double b) {
              return std::abs(a) < std::abs(b);
            })) > 1.0);
    checkGradient(api, SEAMS_CV_GYRATION_E2, -1, "e2, oblique planar hexagon");
  }
}

TEST_CASE("a dense neighbour graph stops at the ring-search limit", "[smooth_cv][limits]") {
  // Eight mutually bonded atoms are inside the budget. Every triangle has
  // weight 1 and every longer cycle has a chord, so the ring count is
  // C(8, 3) = 56. Thirty-two mutually bonded atoms with max_ring 7 hold
  // more cycles than the per-root degree-and-ring budget; the rebuild
  // names that limit and does not return a partial count.
  auto clique = [](int n, double spacing) {
    Frame f;
    f.n = static_cast<std::size_t>(n);
    const int side = 4;
    for (int i = 0; i < n; ++i) {
      f.xyz.insert(f.xyz.end(), {10.0 + spacing * static_cast<double>(i % side),
                                 10.0 + spacing * static_cast<double>((i / side) % side),
                                 10.0 + spacing * static_cast<double>(i / (side * side))});
    }
    f.box9[3] = f.box9[4] = f.box9[5] = 40.0;
    return f;
  };
  {
    const Frame small = clique(8, 0.4);
    Api api(small, 0.5, 3.0, 6, 12, 4.0, 5.0, 5);
    api.rebuild(0.2);
    REQUIRE(std::abs(api.value(SEAMS_CV_RING_COUNT, 3) - 56.0) < 1e-9);
    REQUIRE(api.value(SEAMS_CV_RING_COUNT, 4) == 0.0);
    REQUIRE(api.value(SEAMS_CV_RING_COUNT, 5) == 0.0);
    REQUIRE(std::abs(api.value(SEAMS_CV_RING_COUNT, 0) - 56.0) < 1e-9);
  }
  const Frame dense = clique(32, 0.45);
  Api api(dense, 0.5, 4.0, 6, 12, 5.0, 6.0, 7);
  double value = 1.0;
  const seams_status rc =
      seams_cv_rebuild(api.cv, api.sys, 0, nullptr, 0, 0.2);
  INFO(seams_last_error_message());
  REQUIRE(rc == SEAMS_ERR_RANGE);
  REQUIRE(value == 1.0);
  const std::string msg = seams_last_error_message();
  // D = 31, L = 3, step sum S = 31 + 31^2 + 31^3, cycle budget min(S^2, 49 S).
  std::int64_t term = 1;
  std::int64_t steps = 0;
  for (int k = 0; k < 3; ++k) {
    term *= 31;
    steps += term;
  }
  const std::int64_t budget = std::min(steps * steps, static_cast<std::int64_t>(49) * steps);
  REQUIRE(msg.find(std::to_string(budget)) != std::string::npos);
  REQUIRE(msg.find("rings") != std::string::npos);
  double kept = -1.0;
  REQUIRE(seams_cv_value(api.cv, api.sys, SEAMS_CV_RING_COUNT, 0, &kept, nullptr, 0) ==
          SEAMS_ERR_STATE);
}

namespace {

struct TestDD {
  double hi;
  double lo;
};

inline TestDD testTwoSum(double a, double b) {
  const double s = a + b;
  const double v = s - a;
  const double e = (a - (s - v)) + (b - v);
  return {s, e};
}

inline TestDD testTwoProd(double a, double b) {
  const double p = a * b;
  const double e = std::fma(a, b, -p);
  return {p, e};
}

inline TestDD testDdAdd(TestDD a, TestDD b) {
  const TestDD s = testTwoSum(a.hi, b.hi);
  const TestDD t = testTwoSum(a.lo, b.lo);
  const TestDD c = testTwoSum(s.hi, s.lo + t.hi);
  return testTwoSum(c.hi, c.lo + t.lo);
}

inline TestDD testDdMul(TestDD a, TestDD b) {
  const TestDD p = testTwoProd(a.hi, b.hi);
  return testTwoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

inline TestDD testDdMul(TestDD a, double b) {
  const TestDD p = testTwoProd(a.hi, b);
  return testTwoSum(p.hi, p.lo + a.lo * b);
}

}  // namespace

// Independent sum of simple-cycle weights. A cycle is recorded at its lowest
// vertex, in one direction. The weight is the bond product times (1 - s) at
// ring distance 2 and G at ring distance 3, with
// G(i, j) = (1 - s_ij) * prod_k (1 - s_ik * s_kj).
void independentCycleSums(const Frame &frame, const smooth::RationalSwitch &sw, double cutoff,
                          TestDD *sum, int *cycles) {
  const int n = static_cast<int>(frame.n);
  std::vector<double> bond(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
  std::vector<char> linked(bond.size(), 0);
  auto at = [&](int i, int j) {
    return bond[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
  };
  auto near = [&](int i, int j) {
    return linked[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] != 0;
  };
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double delta = frame.xyz[3 * static_cast<std::size_t>(i) + static_cast<std::size_t>(d)] -
                             frame.xyz[3 * static_cast<std::size_t>(j) + static_cast<std::size_t>(d)];
        r2 += delta * delta;
      }
      const double r = std::sqrt(r2);
      if (!(r < cutoff)) {
        continue;
      }
      double ds = 0.0;
      const double w = sw(r, ds);
      bond[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = w;
      bond[static_cast<std::size_t>(j) * static_cast<std::size_t>(n) + static_cast<std::size_t>(i)] = w;
      linked[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = 1;
      linked[static_cast<std::size_t>(j) * static_cast<std::size_t>(n) + static_cast<std::size_t>(i)] = 1;
    }
  }
  std::vector<double> gap(bond.size(), 0.0);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      if (j == i) {
        continue;
      }
      double open = 1.0 - at(i, j);
      if (open != 0.0) {
        for (int k = 0; k < n; ++k) {
          if (k == i || k == j || at(i, k) == 0.0 || at(j, k) == 0.0) {
            continue;
          }
          open *= 1.0 - at(i, k) * at(j, k);
          if (open == 0.0) {
            break;
          }
        }
      }
      gap[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = open;
    }
  }
  auto gat = [&](int i, int j) {
    return gap[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
  };
  std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      if (i != j && near(i, j)) {
        nbr[static_cast<std::size_t>(i)].push_back(j);
      }
    }
  }
  for (int len = 0; len <= 6; ++len) {
    sum[len] = {0.0, 0.0};
  }
  *cycles = 0;
  std::vector<char> on(static_cast<std::size_t>(n), 0);
  int path[8];
  for (int s = 0; s < n; ++s) {
    path[0] = s;
    on[static_cast<std::size_t>(s)] = 1;
    auto walk = [&](auto &&self, int k) -> void {
      if (k >= 3) {
        const int last = path[k - 1];
        if (path[1] < last && near(last, s)) {
          TestDD w{1.0, 0.0};
          for (int t = 0; t < k; ++t) {
            w = testDdMul(w, at(path[t], path[(t + 1) % k]));
          }
          for (int a = 0; a < k && (w.hi != 0.0 || w.lo != 0.0); ++a) {
            for (int b = a + 1; b < k; ++b) {
              const int dist = std::min(b - a, k - (b - a));
              if (dist == 2) {
                w = testDdMul(w, testTwoSum(1.0, -at(path[a], path[b])));
              } else if (dist == 3) {
                w = testDdMul(w, gat(path[a], path[b]));
              }
            }
          }
          sum[k] = testDdAdd(sum[k], w);
          ++*cycles;
        }
      }
      if (k == 6) {
        return;
      }
      const int u = path[k - 1];
      for (const int v : nbr[static_cast<std::size_t>(u)]) {
        if (v <= s || on[static_cast<std::size_t>(v)] != 0) {
          continue;
        }
        path[k] = v;
        on[static_cast<std::size_t>(v)] = 1;
        self(self, k + 1);
        on[static_cast<std::size_t>(v)] = 0;
      }
    };
    walk(walk, 1);
    on[static_cast<std::size_t>(s)] = 0;
  }
}

TEST_CASE("a ring count past the search limit is the exact cycle sum", "[smooth_cv][limits]") {
  // A square of side 2.49. The side is at most d0, so each bond weight is 1.
  // The diagonal is 2.49*sqrt(2), which sits in [d_max, d_max + skin), so the
  // chord is a neighbour of weight 0. Every cycle weight is an integer, and
  // the expected counts are the independent enumeration above.
  Frame soft;
  soft.n = 4;
  const double side = 2.49;
  const double xyz[] = {20.0, 20.0, 20.0, 20.0 + side, 20.0, 20.0,
                         20.0 + side, 20.0 + side, 20.0, 20.0, 20.0 + side, 20.0};
  soft.xyz.assign(xyz, xyz + 12);
  soft.box9[3] = soft.box9[4] = soft.box9[5] = 40.0;
  const smooth::RationalSwitch sw = smooth::makeSwitch(0.5, 2.5, 6, 0, 3.3, 3.5);
  TestDD expect[7] = {};
  int cycles = 0;
  independentCycleSums(soft, sw, 3.6, expect, &cycles);
  Api listed(soft, 0.5, 2.5, 6, 0, 3.3, 3.5, 6);
  listed.rebuild(0.1);
  std::size_t nRings = 0;
  REQUIRE(seams_cv_topology(listed.cv, nullptr, &nRings, nullptr) == SEAMS_OK);
  REQUIRE(static_cast<int>(nRings) == cycles);
  REQUIRE(listed.value(SEAMS_CV_RING_COUNT, 3) == expect[3].hi + expect[3].lo);
  REQUIRE(listed.value(SEAMS_CV_RING_COUNT, 4) == expect[4].hi + expect[4].lo);
  REQUIRE(listed.value(SEAMS_CV_RING_COUNT, 5) == expect[5].hi + expect[5].lo);
  REQUIRE(listed.value(SEAMS_CV_RING_COUNT, 6) == expect[6].hi + expect[6].lo);
  const TestDD expectTot =
      testDdAdd(testDdAdd(testDdAdd(expect[3], expect[4]), expect[5]), expect[6]);
  REQUIRE(listed.value(SEAMS_CV_RING_COUNT, 0) == expectTot.hi + expectTot.lo);

  // Thirty-two mutually bonded atoms. max_ring 6 makes the closed-form
  // cycle count larger than the per-root degree-and-ring budget, so the
  // frame is summed and stores no rings. Every chord has weight 1, so only
  // the C(32, 3) = 4960 triangles survive.
  Frame dense;
  dense.n = 32;
  for (int i = 0; i < 32; ++i) {
    dense.xyz.insert(dense.xyz.end(),
                     {10.0 + 0.45 * static_cast<double>(i % 4),
                      10.0 + 0.45 * static_cast<double>((i / 4) % 4),
                      10.0 + 0.45 * static_cast<double>(i / 16)});
  }
  dense.box9[3] = dense.box9[4] = dense.box9[5] = 40.0;
  Api summed(dense, 0.5, 4.0, 6, 12, 5.0, 6.0, 6);
  REQUIRE(seams_cv_rebuild(summed.cv, summed.sys, 0, nullptr, 0, 0.2) == SEAMS_OK);
  std::size_t edges = 0;
  std::size_t rings = 1;
  std::size_t pairs = 1;
  REQUIRE(seams_cv_topology(summed.cv, &edges, &rings, &pairs) == SEAMS_OK);
  REQUIRE(edges == 32U * 31U / 2U);
  REQUIRE(rings == 0U);
  REQUIRE(pairs == 0U);
  REQUIRE(summed.value(SEAMS_CV_RING_COUNT, 3) == 4960.0);
  REQUIRE(summed.value(SEAMS_CV_RING_COUNT, 4) == 0.0);
  REQUIRE(summed.value(SEAMS_CV_RING_COUNT, 5) == 0.0);
  REQUIRE(summed.value(SEAMS_CV_RING_COUNT, 6) == 0.0);
  REQUIRE(summed.value(SEAMS_CV_RING_COUNT, 0) == 4960.0);
  double kept = 1.0;
  const seams_status atoms =
      seams_cv_value(summed.cv, summed.sys, SEAMS_CV_RING_ATOMS, 0, &kept, nullptr, 0);
  REQUIRE(atoms == SEAMS_ERR_RANGE);
  REQUIRE(kept == 1.0);
  const std::string msg = seams_last_error_message();
  std::int64_t term = 1;
  std::int64_t steps = 0;
  for (int k = 0; k < 3; ++k) {
    term *= 31;
    steps += term;
  }
  const std::int64_t budget = std::min(steps * steps, static_cast<std::int64_t>(36) * steps);
  REQUIRE(msg.find(std::to_string(budget)) != std::string::npos);
  REQUIRE(msg.find("rings") != std::string::npos);
  std::vector<double> grad(3 * dense.n, 7.0);
  double count = 1.0;
  const seams_status differentiated =
      seams_cv_value(summed.cv, summed.sys, SEAMS_CV_RING_COUNT, 4, &count, grad.data(), grad.size());
  REQUIRE(differentiated == SEAMS_ERR_RANGE);
  REQUIRE(count == 1.0);
  REQUIRE(grad[0] == 7.0);
  REQUIRE(std::isfinite(summed.value(SEAMS_CV_GYRATION_RG2, -1)));
}

TEST_CASE("stored ring totals track the bond weights without a rebuild", "[smooth_cv]") {
  // Disjoint polygons with one soft bond length and no chord inside the skin.
  Frame f;
  const double pi = std::acos(-1.0);
  double x = 8.0;
  for (int k : {3, 4, 7}) {
    const double radius = 1.4 / std::sin(pi / k);
    for (int i = 0; i < k; ++i) {
      const double angle = 2.0 * pi * i / k;
      f.xyz.insert(f.xyz.end(), {x + radius * std::cos(angle), 8.0 + radius * std::sin(angle), 8.0});
    }
    x += 14.0;
  }
  f.n = 14;
  f.box9[3] = f.box9[4] = f.box9[5] = 48.0;
  Api api(f, kR0, kD0, 6, 12, kOn, kMax, 7);
  api.rebuild(0.2);
  const auto checkCounts = [&]() {
    std::array<double, 8> counts{};
    std::vector<double> gradient;
    for (int size : {4, 0, 7, 3, 5, 6}) {
      const double value = api.value(SEAMS_CV_RING_COUNT, size);
      REQUIRE(value == api.value(SEAMS_CV_RING_COUNT, size, &gradient));
      counts[static_cast<std::size_t>(size)] = value;
    }
    REQUIRE(counts[3] > 0.0);
    REQUIRE(counts[4] > 0.0);
    REQUIRE(counts[7] > 0.0);
    REQUIRE(counts[5] == 0.0);
    REQUIRE(counts[6] == 0.0);
    return counts;
  };
  const auto initial = checkCounts();
  auto moved = f.xyz;
  moved[0] += 0.04;
  api.place(moved);
  const auto changed = checkCounts();
  REQUIRE(changed[0] < initial[0]);
  REQUIRE(changed[3] < initial[3]);
  REQUIRE(changed[4] == initial[4]);
  REQUIRE(changed[7] == initial[7]);
  api.place(f.xyz);
  REQUIRE(checkCounts() == initial);
}

TEST_CASE("one missing bond preserves the six-ring storage boundary", "[smooth_cv][limits]") {
  const auto almostComplete = [](int n) {
    std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      auto &row = rows[static_cast<std::size_t>(i)];
      row.push_back(i);
      for (int j = 0; j < n; ++j) {
        if (i != j && (i < n - 2 || j < n - 2)) {
          row.push_back(j);
        }
      }
    }
    return smooth::buildTopology(rows, 6);
  };

  // There are P(n, k)/(2k) undirected cycles in K_n. Fixing the
  // direction of the missing edge removes P(n - 2, k - 2) of them.
  const auto stored = almostComplete(12);
  REQUIRE_FALSE(stored.summed);
  std::array<int, 7> counts{};
  for (int r = 0; r < stored.ringCount(); ++r) {
    ++counts.at(static_cast<std::size_t>(stored.ringSize(r)));
  }
  REQUIRE(counts[3] == 220 - 10);
  REQUIRE(counts[4] == 1485 - 90);
  REQUIRE(counts[5] == 9504 - 720);
  REQUIRE(counts[6] == 55440 - 5040);

  const auto summed = almostComplete(18);
  REQUIRE(summed.summed);
  REQUIRE(summed.ringCount() == 0);
  REQUIRE(summed.ringBudget == 36 * (17 + 17 * 17 + 17 * 17 * 17));
  REQUIRE(summed.maxRootRings == summed.ringBudget);
  REQUIRE(summed.maxRootRingAtom == 0);
  REQUIRE(summed.refusal == "smooth collective-variable ring search exceeded " +
                                std::to_string(summed.ringBudget) + " rings at root 0");
}

TEST_CASE("a complete graph past the step budget has the triangle count",
          "[smooth_cv][limits]") {
  // Eighty-four mutually bonded atoms. The closed-form cycle count is past
  // the per-root degree-and-ring budget, so the frame is summed and stores
  // no rings. Every chord has weight 1, so the count is C(84, 3)
  // and does not depend on the step cap. The join supplies that count.
  Frame dense;
  dense.n = 84;
  for (int i = 0; i < 84; ++i) {
    dense.xyz.insert(dense.xyz.end(),
                     {10.0 + 0.35 * static_cast<double>(i % 5),
                      10.0 + 0.35 * static_cast<double>((i / 5) % 5),
                      10.0 + 0.35 * static_cast<double>(i / 25)});
  }
  dense.box9[3] = dense.box9[4] = dense.box9[5] = 40.0;
  Api closed(dense, 0.5, 4.0, 6, 12, 5.0, 6.0, 6);
  REQUIRE(seams_cv_rebuild(closed.cv, closed.sys, 0, nullptr, 0, 0.2) == SEAMS_OK);
  std::size_t edges = 0;
  std::size_t rings = 1;
  std::size_t pairs = 1;
  REQUIRE(seams_cv_topology(closed.cv, &edges, &rings, &pairs) == SEAMS_OK);
  REQUIRE(edges == 84U * 83U / 2U);
  REQUIRE(rings == 0U);
  REQUIRE(pairs == 0U);
  const double triangles = 84.0 * 83.0 * 82.0 / 6.0;
  REQUIRE(closed.value(SEAMS_CV_RING_COUNT, 3) == triangles);
  REQUIRE(closed.value(SEAMS_CV_RING_COUNT, 4) == 0.0);
  REQUIRE(closed.value(SEAMS_CV_RING_COUNT, 5) == 0.0);
  REQUIRE(closed.value(SEAMS_CV_RING_COUNT, 6) == 0.0);
  REQUIRE(closed.value(SEAMS_CV_RING_COUNT, 0) == triangles);
  double kept = 1.0;
  const seams_status atoms =
      seams_cv_value(closed.cv, closed.sys, SEAMS_CV_RING_ATOMS, 0, &kept, nullptr, 0);
  REQUIRE(atoms == SEAMS_ERR_RANGE);
  REQUIRE(kept == 1.0);
  const std::string msg = seams_last_error_message();
  std::int64_t term = 1;
  std::int64_t steps = 0;
  for (int k = 0; k < 3; ++k) {
    term *= 83;
    steps += term;
  }
  const std::int64_t budget = std::min(steps * steps, static_cast<std::int64_t>(36) * steps);
  REQUIRE(msg.find(std::to_string(budget)) != std::string::npos);
  REQUIRE(msg.find("rings") != std::string::npos);
  std::vector<double> grad(3 * dense.n, 7.0);
  double count = 1.0;
  const seams_status differentiated =
      seams_cv_value(closed.cv, closed.sys, SEAMS_CV_RING_COUNT, 4, &count, grad.data(), grad.size());
  REQUIRE(differentiated == SEAMS_ERR_RANGE);
  REQUIRE(count == 1.0);
  REQUIRE(grad[0] == 7.0);
}

TEST_CASE("fractional chords on the summed path match the stored rings",
          "[smooth_cv][limits]") {
  // A pentagon with a chord at ring distance 2 and a hexagon with a chord
  // at ring distance 3. Each bond lies in (d0, d_on), so the switch is
  // strictly between 0 and 1, and every other pair is past d_max + skin.
  // A disjoint 32-clique makes the closed-form cycle count larger than the
  // per-root degree-and-ring budget, so the joined frame is summed. The clique is
  // inside d0, adds C(32, 3) = 4960 triangles, and shares no bond with the
  // cluster. kSummedStoredAbs is the absolute tolerance of that summed
  // count against the stored-ring count of the cluster alone.
  constexpr double kSummedStoredAbs = 1e-9;
  const double pent[5][3] = {
      {0.0, 0.0, 0.0},
      {2.8, 0.0, 0.0},
      {1.5540178571, 2.5074944665, 0.0},
      {-0.3240031243, 4.4473494078, 0.6},
      {-2.2812178968, 1.9483441450, 1.0},
  };
  const double hex[6][3] = {
      {0.0, 0.0, 0.0},
      {-0.0122595806, 2.8678778057, -0.4404401340},
      {3.0511912072, 2.8443213125, -0.4107598532},
      {2.95, 0.0, 0.0},
      {2.5610477387, -3.0553973471, -0.1178228346},
      {-0.4573998670, -2.7591644789, -0.1559215229},
  };
  const double pentAt[3] = {10.0, 10.0, 10.0};
  const double hexAt[3] = {30.0, 10.0, 10.0};
  Frame cluster;
  auto put = [](Frame &f, const double p[3], const double o[3]) {
    f.xyz.insert(f.xyz.end(), {p[0] + o[0], p[1] + o[1], p[2] + o[2]});
    ++f.n;
  };
  for (const auto &p : pent) {
    put(cluster, p, pentAt);
  }
  for (const auto &p : hex) {
    put(cluster, p, hexAt);
  }
  cluster.box9[3] = cluster.box9[4] = cluster.box9[5] = 90.0;

  Api stored(cluster, 0.5, 2.5, 6, 0, 3.3, 3.5, 6);
  stored.rebuild(0.1);
  std::size_t storedRings = 0;
  REQUIRE(seams_cv_topology(stored.cv, nullptr, &storedRings, nullptr) ==
          SEAMS_OK);
  REQUIRE(storedRings > 0U);
  const double n3 = stored.value(SEAMS_CV_RING_COUNT, 3);
  const double n4 = stored.value(SEAMS_CV_RING_COUNT, 4);
  const double n5 = stored.value(SEAMS_CV_RING_COUNT, 5);
  const double n6 = stored.value(SEAMS_CV_RING_COUNT, 6);
  const double n0 = stored.value(SEAMS_CV_RING_COUNT, 0);
  REQUIRE(n5 > 0.0);
  REQUIRE(n5 < 1.0);
  REQUIRE(n6 > 0.0);
  REQUIRE(n6 < 1.0);

  Frame joined;
  for (int i = 0; i < 32; ++i) {
    joined.xyz.insert(joined.xyz.end(),
                      {55.0 + 0.45 * static_cast<double>(i % 4),
                       55.0 + 0.45 * static_cast<double>((i / 4) % 4),
                       55.0 + 0.45 * static_cast<double>(i / 16)});
  }
  joined.xyz.insert(joined.xyz.end(), cluster.xyz.begin(), cluster.xyz.end());
  joined.n = 32 + cluster.n;
  joined.box9[3] = joined.box9[4] = joined.box9[5] = 90.0;
  Api summed(joined, 0.5, 2.5, 6, 0, 3.3, 3.5, 6);
  REQUIRE(seams_cv_rebuild(summed.cv, summed.sys, 0, nullptr, 0, 0.1) ==
          SEAMS_OK);
  std::size_t rings = 1;
  std::size_t pairs = 1;
  REQUIRE(seams_cv_topology(summed.cv, nullptr, &rings, &pairs) == SEAMS_OK);
  REQUIRE(rings == 0U);
  REQUIRE(pairs == 0U);
  REQUIRE(std::abs(summed.value(SEAMS_CV_RING_COUNT, 3) - (n3 + 4960.0)) <
          kSummedStoredAbs);
  REQUIRE(std::abs(summed.value(SEAMS_CV_RING_COUNT, 4) - n4) <
          kSummedStoredAbs);
  REQUIRE(std::abs(summed.value(SEAMS_CV_RING_COUNT, 5) - n5) <
          kSummedStoredAbs);
  REQUIRE(std::abs(summed.value(SEAMS_CV_RING_COUNT, 6) - n6) <
          kSummedStoredAbs);
  REQUIRE(std::abs(summed.value(SEAMS_CV_RING_COUNT, 0) - (n0 + 4960.0)) <
          kSummedStoredAbs);
}

TEST_CASE("summed hexagons retain small positive weights with competing paths",
          "[smooth_cv][limits]") {
  // A regular hexagon with two additional path vertices displaced out of
  // its plane. Distance-two chords are just outside d0, so their weights
  // are close to one and opposite pairs have several shortcut paths.
  constexpr double radius = 2.5;
  constexpr double r0 = 0.5;
  constexpr double d0 = 4.31;
  constexpr double dOn = 4.8;
  constexpr double dMax = 5.2;
  constexpr double skin = 0.1;
  Frame cluster;
  cluster.box9[3] = cluster.box9[4] = cluster.box9[5] = 90.0;
  for (int i = 0; i < 6; ++i) {
    const double theta = std::acos(-1.0) * static_cast<double>(i) / 3.0;
    cluster.xyz.insert(cluster.xyz.end(),
                       {20.0 + radius * std::cos(theta),
                        20.0 + radius * std::sin(theta), 20.0});
  }
  for (const auto &[site, height] : {std::pair{2, 0.12}, std::pair{4, 0.18}}) {
    const auto base = static_cast<std::size_t>(3 * site);
    cluster.xyz.insert(
        cluster.xyz.end(),
        {cluster.xyz[base], cluster.xyz[base + 1], 20.0 + height});
  }
  cluster.n = cluster.xyz.size() / 3;
  const auto sw = smooth::makeSwitch(r0, d0, 6, 12, dOn, dMax);
  TestDD expect[7] = {};
  int cycles = 0;
  independentCycleSums(cluster, sw, dMax + skin, expect, &cycles);
  REQUIRE(cycles > 0);
  const double expect6 = expect[6].hi + expect[6].lo;
  REQUIRE(expect6 > 0.0);
  Api stored(cluster, r0, d0, 6, 12, dOn, dMax, 6);
  stored.rebuild(skin);
  const double reference = stored.value(SEAMS_CV_RING_COUNT, 6);
  REQUIRE(reference > 0.0);
  // Each near-unity switch weight is evaluated in double. The relative
  // tolerance includes the rounding of its tiny complementary weight.
  constexpr double relativeTolerance = 5e-6;
  REQUIRE(std::abs(reference / expect6 - 1.0) <
          relativeTolerance);

  // The independent fully bonded clique forces the summed path while
  // contributing no hexagons. It is well separated from the test cluster.
  Frame joined = cluster;
  for (int i = 0; i < 32; ++i) {
    joined.xyz.insert(joined.xyz.end(),
                      {55.0 + 0.45 * static_cast<double>(i % 4),
                       55.0 + 0.45 * static_cast<double>((i / 4) % 4),
                       55.0 + 0.45 * static_cast<double>(i / 16)});
  }
  joined.n = joined.xyz.size() / 3;
  Api summed(joined, r0, d0, 6, 12, dOn, dMax, 6);
  summed.rebuild(skin);
  std::size_t rings = 1;
  REQUIRE(seams_cv_topology(summed.cv, nullptr, &rings, nullptr) == SEAMS_OK);
  REQUIRE(rings == 0U);
  const double value = summed.value(SEAMS_CV_RING_COUNT, 6);
  REQUIRE(value > 0.0);
  // Both workspace evaluations use the same double-precision switch
  // weights, so this comparison needs only an accumulation tolerance.
  constexpr double accumulationTolerance = 1e-12;
  REQUIRE(std::abs(value / reference - 1.0) < accumulationTolerance);
}

TEST_CASE("the general ring sum matches the cycle walk on mixed degrees", "[smooth_cv]") {
  // Explicit weights, so the polynomial and the walk see one graph. Degrees
  // differ by vertex. The dense matrix and the neighbour lookup are the
  // same polynomial.
  auto same = [](double left, double right, const std::string &what) {
    char a[64];
    char b[64];
    std::snprintf(a, sizeof a, "%.17g", left);
    std::snprintf(b, sizeof b, "%.17g", right);
    INFO(what << " " << a << " vs " << b);
    REQUIRE(std::string(a) == b);
  };
  for (const unsigned seed : {1u, 4u, 9u, 17u, 42u}) {
    constexpr int n = 11;
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> uni(0.05, 0.95);
    std::vector<double> bond(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int span = 2 + static_cast<int>((seed + static_cast<unsigned>(i) * 3u) % 7u);
      for (int k = 1; k <= span; ++k) {
        const int j = (i + k * (1 + (i % 3))) % n;
        if (j == i) {
          continue;
        }
        const double w = uni(rng);
        bond[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)] = w;
        bond[static_cast<std::size_t>(j) * n + static_cast<std::size_t>(i)] = w;
      }
    }
    std::vector<std::vector<int>> nbr(static_cast<std::size_t>(n));
    std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> col;
    std::vector<double> wcol;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        const double w =
            bond[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)];
        if (i != j && w != 0.0) {
          nbr[static_cast<std::size_t>(i)].push_back(j);
          col.push_back(j);
          wcol.push_back(w);
        }
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
    }
    auto at = [&](int i, int j) {
      return bond[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)];
    };
    std::vector<double> gap(bond.size(), 0.0);
    std::vector<int> dist(static_cast<std::size_t>(n), -1);
    std::vector<int> bfs(static_cast<std::size_t>(n));
    std::vector<int> seen(static_cast<std::size_t>(n), 0);
    int mark = 0;
    for (int i = 0; i < n; ++i) {
      ++mark;
      int head = 0;
      int tail = 0;
      seen[static_cast<std::size_t>(i)] = mark;
      dist[static_cast<std::size_t>(i)] = 0;
      bfs[static_cast<std::size_t>(tail++)] = i;
      while (head < tail) {
        const int u = bfs[static_cast<std::size_t>(head++)];
        if (dist[static_cast<std::size_t>(u)] == 3) {
          continue;
        }
        for (const int v : nbr[static_cast<std::size_t>(u)]) {
          if (seen[static_cast<std::size_t>(v)] == mark) {
            continue;
          }
          seen[static_cast<std::size_t>(v)] = mark;
          dist[static_cast<std::size_t>(v)] = dist[static_cast<std::size_t>(u)] + 1;
          bfs[static_cast<std::size_t>(tail++)] = v;
        }
      }
      for (int t = 0; t < tail; ++t) {
        const int j = bfs[static_cast<std::size_t>(t)];
        if (j <= i) {
          continue;
        }
        const int dij = dist[static_cast<std::size_t>(j)];
        if (dij <= 0 || dij > 3) {
          continue;
        }
        double open = 1.0 - at(i, j);
        if (open == 0.0) {
          continue;
        }
        for (const int k : nbr[static_cast<std::size_t>(j)]) {
          const double bik = at(i, k);
          if (bik == 0.0) {
            continue;
          }
          open *= 1.0 - bik * at(j, k);
          if (open == 0.0) {
            break;
          }
        }
        if (!(open > 1e-18)) {
          continue;
        }
        gap[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)] = open;
        gap[static_cast<std::size_t>(j) * n + static_cast<std::size_t>(i)] = open;
      }
      for (int t = 0; t < tail; ++t) {
        dist[static_cast<std::size_t>(bfs[static_cast<std::size_t>(t)])] = -1;
      }
    }
    auto gat = [&](int i, int j) {
      return gap[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)];
    };
    TestDD sum[7] = {};
    std::vector<char> on(static_cast<std::size_t>(n), 0);
    int path[8];
    for (int s = 0; s < n; ++s) {
      TestDD part[7] = {};
      path[0] = s;
      on[static_cast<std::size_t>(s)] = 1;
      auto walk = [&](auto &&self, int k) -> void {
        if (k >= 3) {
          const int last = path[k - 1];
          if (path[1] < last && at(last, s) != 0.0) {
            TestDD w{1.0, 0.0};
            for (int t = 0; t < k; ++t) {
              w = testDdMul(w, at(path[t], path[(t + 1) % k]));
            }
            for (int a = 0; a < k && (w.hi != 0.0 || w.lo != 0.0); ++a) {
              for (int b = a + 1; b < k; ++b) {
                const int distab = std::min(b - a, k - (b - a));
                if (distab == 2) {
                  w = testDdMul(w, testTwoSum(1.0, -at(path[a], path[b])));
                } else if (distab == 3) {
                  w = testDdMul(w, gat(path[a], path[b]));
                }
              }
            }
            part[k] = testDdAdd(part[k], w);
          }
        }
        if (k == 6) {
          return;
        }
        const int u = path[k - 1];
        for (const int v : nbr[static_cast<std::size_t>(u)]) {
          if (v <= s || on[static_cast<std::size_t>(v)] != 0) {
            continue;
          }
          path[k] = v;
          on[static_cast<std::size_t>(v)] = 1;
          self(self, k + 1);
          on[static_cast<std::size_t>(v)] = 0;
        }
      };
      walk(walk, 1);
      on[static_cast<std::size_t>(s)] = 0;
      for (int k = 3; k <= 6; ++k) {
        sum[k] = testDdAdd(sum[k], part[k]);
      }
    }
    {
      TestDD hex{0.0, 0.0};
      const std::size_t nSz = static_cast<std::size_t>(n);
  struct LongPath {
    int u = 0;
    int v = 0;
    double w = 0.0;
  };
  std::vector<std::vector<LongPath>> longs(nSz);
  std::vector<int> hexTouch;
  std::vector<int> group;
  std::vector<int> stop;
  std::vector<int> ds;
  std::vector<double> gd;
  for (int s = 0; s < n; ++s) {
    TestDD part{0.0, 0.0};
    hexTouch.clear();
    const int b0 = off[static_cast<std::size_t>(s)];
    const int b1 = off[static_cast<std::size_t>(s) + 1];
    for (int ia = b0; ia < b1; ++ia) {
      const int u = col[static_cast<std::size_t>(ia)];
      const double su = at(s, u);
      if (u <= s || su == 0.0) {
        continue;
      }
      for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
           ++ib) {
        const int v = col[static_cast<std::size_t>(ib)];
        const double suv = at(u, v);
        const double fsv = 1.0 - at(s, v);
        if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
          continue;
        }
        const double left = su * suv * fsv;
        for (int ic = off[static_cast<std::size_t>(v)]; ic < off[static_cast<std::size_t>(v) + 1];
             ++ic) {
          const int c = col[static_cast<std::size_t>(ic)];
          if (c <= s || c == u || c == v || gat(s, c) == 0.0 || at(v, c) == 0.0 ||
              1.0 - at(u, c) == 0.0) {
            continue;
          }
          if (longs[static_cast<std::size_t>(c)].empty()) {
            hexTouch.push_back(c);
          }
          longs[static_cast<std::size_t>(c)].push_back(
              {u, v, left * at(v, c) * (1.0 - at(u, c))});
        }
      }
    }
    std::sort(hexTouch.begin(), hexTouch.end());
    for (const int c : hexTouch) {
      auto &ps = longs[static_cast<std::size_t>(c)];
      if (ps.size() < 2) {
        ps.clear();
        continue;
      }
      const double gsc = gat(s, c);
      if (gsc == 0.0) {
        ps.clear();
        continue;
      }
      std::sort(ps.begin(), ps.end(), [](const LongPath &a, const LongPath &b) {
        return a.u < b.u || (a.u == b.u && a.v < b.v);
      });
      group.clear();
      stop.clear();
      for (int i = 0; i < static_cast<int>(ps.size());) {
        const int u = ps[static_cast<std::size_t>(i)].u;
        int j = i + 1;
        while (j < static_cast<int>(ps.size()) && ps[static_cast<std::size_t>(j)].u == u) {
          ++j;
        }
        group.push_back(i);
        stop.push_back(j);
        i = j;
      }
      TestDD joined{0.0, 0.0};
      for (int ia = 0; ia < static_cast<int>(group.size()); ++ia) {
        const int a = ps[static_cast<std::size_t>(group[static_cast<std::size_t>(ia)])].u;
        for (int ie = ia + 1; ie < static_cast<int>(group.size()); ++ie) {
          const int e = ps[static_cast<std::size_t>(group[static_cast<std::size_t>(ie)])].u;
          const double chord = 1.0 - at(a, e);
          if (chord == 0.0) {
            continue;
          }
          ds.clear();
          gd.clear();
          for (int i = group[static_cast<std::size_t>(ie)]; i < stop[static_cast<std::size_t>(ie)];
               ++i) {
            const int d = ps[static_cast<std::size_t>(i)].v;
            if (d == a || d == e) {
              continue;
            }
            const double gad = gat(a, d);
            if (gad == 0.0) {
              continue;
            }
            ds.push_back(d);
            gd.push_back(ps[static_cast<std::size_t>(i)].w * gad);
          }
          if (ds.empty()) {
            continue;
          }
          TestDD acc{0.0, 0.0};
          for (int i = group[static_cast<std::size_t>(ia)]; i < stop[static_cast<std::size_t>(ia)];
               ++i) {
            const int b = ps[static_cast<std::size_t>(i)].v;
            if (b == e) {
              continue;
            }
            const double gbe = gat(b, e);
            if (gbe == 0.0) {
              continue;
            }
            TestDD compatible{0.0, 0.0};
            for (int k = 0; k < static_cast<int>(ds.size()); ++k) {
              const int d = ds[static_cast<std::size_t>(k)];
              if (d != b) {
                compatible = testDdAdd(
                    compatible, testTwoProd(gd[static_cast<std::size_t>(k)], 1.0 - at(b, d)));
              }
            }
            acc = testDdAdd(acc, testDdMul(testTwoProd(ps[static_cast<std::size_t>(i)].w, gbe),
                                           compatible));
          }
          joined = testDdAdd(joined, testDdMul(acc, chord));
        }
      }
      part = testDdAdd(part, testDdMul(joined, gsc));
      ps.clear();
    }
    hex = testDdAdd(hex, part);
  }

      sum[6] = hex;
    }
    const double enumerated[3] = {sum[3].hi + sum[3].lo, sum[4].hi + sum[4].lo,
                                  sum[5].hi + sum[5].lo};
    TestDD tri{0.0, 0.0};
    TestDD sq{0.0, 0.0};
    struct SqPath {
      int u;
      int c;
      double w;
    };
    std::vector<SqPath> paths;
    std::vector<int> link;
    std::vector<int> touched;
    std::vector<int> idx;
    std::vector<int> head(static_cast<std::size_t>(n), -1);
    for (int s = 0; s < n; ++s) {
      TestDD triS{0.0, 0.0};
      TestDD sqS{0.0, 0.0};
      const int b0 = off[static_cast<std::size_t>(s)];
      const int b1 = off[static_cast<std::size_t>(s) + 1];
      for (int ia = b0; ia < b1; ++ia) {
        const int a = col[static_cast<std::size_t>(ia)];
        if (a <= s || at(s, a) == 0.0) {
          continue;
        }
        for (int ib = ia + 1; ib < b1; ++ib) {
          const int b = col[static_cast<std::size_t>(ib)];
          const double sab = at(a, b);
          if (b <= a || sab == 0.0) {
            continue;
          }
          triS = testDdAdd(triS, testDdMul(testTwoProd(at(s, a), at(s, b)), sab));
        }
      }
      tri = testDdAdd(tri, triS);
      paths.clear();
      touched.clear();
      for (int ia = b0; ia < b1; ++ia) {
        const int u = col[static_cast<std::size_t>(ia)];
        const double su = at(s, u);
        if (u <= s || su == 0.0) {
          continue;
        }
        for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
             ++ib) {
          const int c = col[static_cast<std::size_t>(ib)];
          const double suc = at(u, c);
          if (c <= s || c == u || suc == 0.0) {
            continue;
          }
          paths.push_back({u, c, su * suc});
        }
      }
      link.resize(paths.size());
      for (int i = 0; i < static_cast<int>(paths.size()); ++i) {
        const int c = paths[static_cast<std::size_t>(i)].c;
        if (head[static_cast<std::size_t>(c)] < 0) {
          touched.push_back(c);
        }
        link[static_cast<std::size_t>(i)] = head[static_cast<std::size_t>(c)];
        head[static_cast<std::size_t>(c)] = i;
      }
      for (const int c : touched) {
        idx.clear();
        for (int i = head[static_cast<std::size_t>(c)]; i >= 0;
             i = link[static_cast<std::size_t>(i)]) {
          idx.push_back(i);
        }
        head[static_cast<std::size_t>(c)] = -1;
        const double fsc = 1.0 - at(s, c);
        if (fsc == 0.0) {
          continue;
        }
        for (std::size_t i = 0; i < idx.size(); ++i) {
          const SqPath &pi = paths[static_cast<std::size_t>(idx[i])];
          for (std::size_t j = 0; j < i; ++j) {
            const SqPath &pj = paths[static_cast<std::size_t>(idx[j])];
            if (pi.u == pj.u) {
              continue;
            }
            const double fuv = 1.0 - at(pi.u, pj.u);
            if (fuv == 0.0) {
              continue;
            }
            sqS = testDdAdd(sqS, testDdMul(testDdMul(testTwoProd(pi.w, pj.w), fsc), fuv));
          }
        }
      }
      sq = testDdAdd(sq, sqS);
    }
    TestDD pent{0.0, 0.0};
    {
      struct PLong {
        int u;
        int v;
        TestDD w;
      };
      std::vector<std::vector<std::pair<int, TestDD>>> shorts(static_cast<std::size_t>(n));
      std::vector<std::vector<PLong>> longs(static_cast<std::size_t>(n));
      for (int s = 0; s < n; ++s) {
        TestDD part{0.0, 0.0};
        std::vector<int> shortTouch;
        std::vector<int> longTouch;
        const int b0 = off[static_cast<std::size_t>(s)];
        const int b1 = off[static_cast<std::size_t>(s) + 1];
        for (int ia = b0; ia < b1; ++ia) {
          const int u = col[static_cast<std::size_t>(ia)];
          const double su = at(s, u);
          if (u <= s || su == 0.0) {
            continue;
          }
          for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
               ++ib) {
            const int c = col[static_cast<std::size_t>(ib)];
            if (c <= s || c == u || at(u, c) == 0.0 || 1.0 - at(s, c) == 0.0) {
              continue;
            }
            if (shorts[static_cast<std::size_t>(c)].empty()) {
              shortTouch.push_back(c);
            }
            shorts[static_cast<std::size_t>(c)].push_back({u, testTwoProd(su, at(u, c))});
          }
        }
        for (int ia = b0; ia < b1; ++ia) {
          const int u = col[static_cast<std::size_t>(ia)];
          const double su = at(s, u);
          if (u <= s || su == 0.0) {
            continue;
          }
          for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
               ++ib) {
            const int v = col[static_cast<std::size_t>(ib)];
            const double suv = at(u, v);
            const double fsv = 1.0 - at(s, v);
            if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
              continue;
            }
            const TestDD left = testDdMul(testTwoProd(su, suv), testTwoSum(1.0, -at(s, v)));
            for (int ic = off[static_cast<std::size_t>(v)];
                 ic < off[static_cast<std::size_t>(v) + 1]; ++ic) {
              const int c = col[static_cast<std::size_t>(ic)];
              if (c <= s || c == u || c == v || shorts[static_cast<std::size_t>(c)].empty() ||
                  at(v, c) == 0.0 || 1.0 - at(u, c) == 0.0) {
                continue;
              }
              if (longs[static_cast<std::size_t>(c)].empty()) {
                longTouch.push_back(c);
              }
              longs[static_cast<std::size_t>(c)].push_back(
                  {u, v, testDdMul(testDdMul(left, at(v, c)), testTwoSum(1.0, -at(u, c)))});
            }
          }
        }
        std::sort(shortTouch.begin(), shortTouch.end());
        for (const int c : shortTouch) {
          const TestDD fsc = testTwoSum(1.0, -at(s, c));
          for (const auto &sh : shorts[static_cast<std::size_t>(c)]) {
            for (const auto &lg : longs[static_cast<std::size_t>(c)]) {
              if (sh.first >= lg.u || sh.first == lg.v) {
                continue;
              }
              const double fad = 1.0 - at(sh.first, lg.v);
              const double fab = 1.0 - at(sh.first, lg.u);
              if (fad == 0.0 || fab == 0.0) {
                continue;
              }
              part = testDdAdd(
                  part,
                  testDdMul(testDdMul(testDdMul(testDdMul(sh.second, lg.w), fsc),
                                      testTwoSum(1.0, -at(sh.first, lg.v))),
                            testTwoSum(1.0, -at(sh.first, lg.u))));
            }
          }
        }
        for (const int c : shortTouch) {
          shorts[static_cast<std::size_t>(c)].clear();
        }
        for (const int c : longTouch) {
          longs[static_cast<std::size_t>(c)].clear();
        }
        pent = testDdAdd(pent, part);
      }
    }
    sum[3] = tri;
    sum[4] = sq;
    sum[5] = pent;
    const TestDD total = testDdAdd(testDdAdd(testDdAdd(sum[3], sum[4]), sum[5]), sum[6]);
    std::vector<double> got(7, 0.0);
    REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, got));
    const double want[4] = {sum[3].hi + sum[3].lo, sum[4].hi + sum[4].lo,
                            sum[5].hi + sum[5].lo, sum[6].hi + sum[6].lo};
    const int slot[4] = {3, 4, 5, 6};
    for (int k = 0; k < 3; ++k) {
      same(want[k], enumerated[k],
           "seed " + std::to_string(seed) + " enum " + std::to_string(slot[k]));
    }
    for (int k = 0; k < 4; ++k) {
      same(got[static_cast<std::size_t>(slot[k])], want[k],
           "seed " + std::to_string(seed) + " slot " + std::to_string(slot[k]));
    }
    same(got[0], total.hi + total.lo, "seed " + std::to_string(seed) + " slot 0");
  }
}

namespace {

bool sameBits(double left, double right) {
  std::uint64_t a = 0;
  std::uint64_t b = 0;
  std::memcpy(&a, &left, sizeof a);
  std::memcpy(&b, &right, sizeof b);
  return a == b;
}

void packCirculant(unsigned seed, int n, int span, std::vector<int> &off, std::vector<int> &col,
                   std::vector<double> &wcol) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.05, 0.95);
  std::vector<double> bond(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    for (int k = 1; k <= span; ++k) {
      const int j = (i + k) % n;
      const double w = uni(rng);
      bond[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = w;
      bond[static_cast<std::size_t>(j) * static_cast<std::size_t>(n) + static_cast<std::size_t>(i)] = w;
    }
  }
  off.assign(static_cast<std::size_t>(n) + 1, 0);
  col.clear();
  wcol.clear();
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      const double w =
          bond[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
      if (i != j && w != 0.0) {
        col.push_back(j);
        wcol.push_back(w);
      }
    }
    off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
  }
}

}  // namespace

TEST_CASE("algebraicRingCounts stays on the positive join across dense and sparse graphs",
          "[smooth_cv]") {
  for (const unsigned seed : {1u, 4u, 9u, 17u, 42u}) {
    for (const int n : {8, 11, 16}) {
      std::vector<int> off;
      std::vector<int> col;
      std::vector<double> wcol;
      packCirculant(seed, n, n - 1, off, col, wcol);
      std::vector<double> join(7, 0.0);
      std::vector<double> alg(7, 0.0);
      REQUIRE(ringCountJoin(n, off, col, wcol, 6, join));
      REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, alg));
      for (int slot = 0; slot <= 6; ++slot) {
        INFO("seed " << seed << " n " << n << " slot " << slot);
        REQUIRE(sameBits(join[static_cast<std::size_t>(slot)],
                         alg[static_cast<std::size_t>(slot)]));
      }
    }
  }

  // Dense n=85, maxDegree>=80 graph with near-unit weights where the true
  // pentagon count is zero. Positive accumulation stays exact zero.
  for (const double w : {0.999, 0.999999}) {
    constexpr int n = 85;
    std::vector<double> bond(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    for (int j = 1; j <= 80; ++j) {
      bond[static_cast<std::size_t>(j)] = 1.0;
      bond[static_cast<std::size_t>(j) * n] = 1.0;
    }
    bond[1 * n + 81] = bond[81 * n + 1] = 1.0;
    bond[81 * n + 82] = bond[82 * n + 81] = 1.0;
    bond[82 * n + 83] = bond[83 * n + 82] = 1.0;
    bond[83 * n + 2] = bond[2 * n + 83] = 1.0;
    for (int t = 1; t <= 20; ++t) {
      bond[static_cast<std::size_t>(t) * n + 81] = bond[81 * n + static_cast<std::size_t>(t)] = 1.0;
      bond[static_cast<std::size_t>(t) * n + 83] = bond[83 * n + static_cast<std::size_t>(t)] = 1.0;
      bond[static_cast<std::size_t>(t) * n + 82] = bond[82 * n + static_cast<std::size_t>(t)] = w;
    }
    bond[81 * n + 83] = bond[83 * n + 81] = w;
    std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> col;
    std::vector<double> wcol;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        const double wij = bond[static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)];
        if (i != j && wij != 0.0) {
          col.push_back(j);
          wcol.push_back(wij);
        }
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
    }
    std::vector<double> alg(7, 0.0);
    REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, alg));
    REQUIRE(alg[5] == 0.0);
    REQUIRE(alg[6] == 0.0);
  }

  // Sparse path (n > kMatrixAtoms = 2048): 350 disjoint 6-cycles of weight 0.5.
  {
    constexpr int rings = 350;
    constexpr int n = rings * 6;
    std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> col;
    std::vector<double> wcol;
    col.reserve(static_cast<std::size_t>(n) * 2);
    wcol.reserve(static_cast<std::size_t>(n) * 2);
    for (int r = 0; r < rings; ++r) {
      const int base = r * 6;
      for (int k = 0; k < 6; ++k) {
        int a = base + (k + 5) % 6;
        int b = base + (k + 1) % 6;
        if (a > b) {
          std::swap(a, b);
        }
        col.push_back(a);
        wcol.push_back(0.5);
        col.push_back(b);
        wcol.push_back(0.5);
        off[static_cast<std::size_t>(base + k) + 1] = static_cast<int>(col.size());
      }
    }
    std::vector<double> got6(7, 0.0);
    REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, got6));
    const double want = static_cast<double>(rings) / 64.0;
    REQUIRE(got6[3] == 0.0);
    REQUIRE(got6[4] == 0.0);
    REQUIRE(got6[5] == 0.0);
    REQUIRE(got6[6] == want);
    REQUIRE(got6[0] == want);

    std::vector<double> got5(6, 0.0);
    REQUIRE(algebraicRingCounts(n, off, col, wcol, 5, got5));
    REQUIRE(got5[0] == 0.0);
  }
}

TEST_CASE("the ring sum matches the exact rational on a small graph", "[smooth_cv]") {
  const int n = 6;
  double bond[6][6] = {};
  const struct Edge {
    int i;
    int j;
    double w;
  } edges[] = {{0, 1, 0.5},  {1, 2, 0.25}, {2, 3, 0.5},   {3, 4, 0.125}, {4, 5, 0.5},
               {5, 0, 0.25}, {0, 2, 0.125}, {1, 3, 0.25}, {2, 4, 0.5},    {3, 5, 0.125},
               {4, 0, 0.25}, {5, 1, 0.5},   {0, 3, 0.125}};
  for (const Edge &edge : edges) {
    bond[edge.i][edge.j] = edge.w;
    bond[edge.j][edge.i] = edge.w;
  }
  std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
  std::vector<int> col;
  std::vector<double> wcol;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      if (i != j && bond[i][j] != 0.0) {
        col.push_back(j);
        wcol.push_back(bond[i][j]);
      }
    }
    off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
  }
  std::vector<double> join(7, 0.0);
  std::vector<double> alg(7, 0.0);
  REQUIRE(ringCountJoin(n, off, col, wcol, 6, join));
  REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, alg));
  // Exact products of these dyadic weights, summed as rationals and rounded
  // once to double. fractions.Fraction of the same graph.
  const double rational[7] = {0.41104763729980254, 0.0, 0.0, 0.2421875, 0.13592529296875,
                              0.031757354736328125, 0.0011774895947244033};
  for (int slot = 0; slot <= 6; ++slot) {
    REQUIRE(sameBits(join[static_cast<std::size_t>(slot)], rational[static_cast<std::size_t>(slot)]));
    REQUIRE(sameBits(alg[static_cast<std::size_t>(slot)], rational[static_cast<std::size_t>(slot)]));
  }

  std::vector<int> off11;
  std::vector<int> col11;
  std::vector<double> w11;
  packCirculant(1u, 11, 10, off11, col11, w11);
  std::vector<double> join11(7, 0.0);
  std::vector<double> alg11(7, 0.0);
  REQUIRE(ringCountJoin(11, off11, col11, w11, 6, join11));
  REQUIRE(algebraicRingCounts(11, off11, col11, w11, 6, alg11));
  // Pentagon on this seed, from the same rational product of the stored doubles.
  constexpr double pentagon = 6.7992245314909914;
  REQUIRE(sameBits(join11[5], pentagon));
  REQUIRE(sameBits(alg11[5], pentagon));
}

namespace {

void requirePrinted(double value, const char *want, const std::string &what) {
  char printed[64];
  std::snprintf(printed, sizeof printed, "%.17g", value);
  INFO(what << " got " << printed << " want " << want);
  REQUIRE(std::string(printed) == want);
}

struct PublishedFrame {
  const char *file;
  const char *n3;
  const char *n4;
  const char *n5;
  const char *n6;
  const char *n0;
};

void checkPublished(const std::string &path, const PublishedFrame &frame) {
  std::unique_ptr<seams_system, decltype(&seams_system_destroy)> sys(seams_system_create(),
                                                                     &seams_system_destroy);
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys.get(), path.c_str(), 1, 1) == SEAMS_OK);
  seams_cv *raw = nullptr;
  REQUIRE(seams_cv_create(0.5, 2.5, 6, 0, 3.3, 3.5, 6, &raw) == SEAMS_OK);
  std::unique_ptr<seams_cv, decltype(&seams_cv_destroy)> cv(raw, &seams_cv_destroy);
  REQUIRE(seams_cv_rebuild(cv.get(), sys.get(), 0, nullptr, 0, 0.1) == SEAMS_OK);
  const int slots[] = {3, 4, 5, 6, 0};
  const char *want[] = {frame.n3, frame.n4, frame.n5, frame.n6, frame.n0};
  for (int i = 0; i < 5; ++i) {
    double value = 0.0;
    REQUIRE(seams_cv_value(cv.get(), sys.get(), SEAMS_CV_RING_COUNT, slots[i], &value, nullptr,
                           0) == SEAMS_OK);
    requirePrinted(value, want[i], path + " slot " + std::to_string(slots[i]));
  }
}

}  // namespace

TEST_CASE("published frames keep the naive-sum ring counts", "[smooth_cv]") {
  // develop frame 1, type 1. The stored weights are a Neumaier sum in
  // double, rounded once. The printed digits are that rounding.
#ifdef SEAMS_HAS_CHEMFILES
  const PublishedFrame ice1h{"traj/ice1h.lammpstrj", "0", "0", "0", "223.25918830373843",
                             "223.25918830373843"};
#else
  const PublishedFrame ice1h{"traj/ice1h.lammpstrj", "0", "0", "0", "223.25918830373845",
                             "223.25918830373845"};
#endif
  checkPublished(ice1h.file, ice1h);
}

TEST_CASE("published external frames keep the naive-sum ring counts",
          "[smooth_cv][published_inputs]") {
  const char *dir = std::getenv("SEAMS_TEST_INPUTS_DIR");
  REQUIRE(dir != nullptr);
  REQUIRE(dir[0] != '\0');
  const PublishedFrame frames[] = {
#ifdef SEAMS_HAS_CHEMFILES
      {"dump-l.lammpstrj", "51047.597028053846", "35753.632634358146", "278661.97522865981",
       "873086.70742355147", "1238549.9123146231"},
      {"dump-bcc.lammpstrj", "513110.84822969488", "5220574.2146113245", "180793989.51009396",
       "102477.35661396926", "186630151.92954895"},
      {"dump-320.lammpstrj", "23376.838442582339", "7642.5367201961626", "14585.999604914354",
       "2974.2695301340727", "48579.644297826926"},
      {"dump-6-320-310.lammpstrj", "23376.859836793836", "7642.5480884361141",
       "14586.005363944276", "2974.26701633414", "48579.680305508366"},
#else
      {"dump-l.lammpstrj", "51047.597028053846", "35753.632634358146", "278661.97522865981",
       "873086.70742355159", "1238549.9123146234"},
      {"dump-bcc.lammpstrj", "513110.84822969488", "5220574.2146113236", "180793989.51009393",
       "102477.3566139693", "186630151.92954892"},
      {"dump-320.lammpstrj", "23376.838442582335", "7642.5367201961599", "14585.999604914352",
       "2974.2695301340714", "48579.644297826919"},
      {"dump-6-320-310.lammpstrj", "23376.859836793832", "7642.5480884361114",
       "14586.005363944274", "2974.2670163341386", "48579.680305508358"},
#endif
  };
  for (const PublishedFrame &frame : frames) {
    const std::filesystem::path full = std::filesystem::path(dir) / frame.file;
    INFO(full.string());
    REQUIRE(std::filesystem::is_regular_file(full));
    checkPublished(full.string(), frame);
  }
}

TEST_CASE("dense crystal ring counts match join on BCC 3x3x3 and complete graph", "[smooth_cv]") {
  // Complete graph K_16: C(16,3) = 560 triangles and no chordless 4-, 5-, or 6-ring.
  {
    const int n = 16;
    std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> col;
    std::vector<double> wcol;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i != j) {
          col.push_back(j);
          wcol.push_back(1.0);
        }
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
    }
    std::vector<double> join(7, 0.0);
    std::vector<double> dense(7, 0.0);
    REQUIRE(ringCountJoin(n, off, col, wcol, 6, join));
    REQUIRE(denseCrystalRingCounts(n, off, col, wcol, 6, dense));
    const double exact[7] = {560.0, 0.0, 0.0, 560.0, 0.0, 0.0, 0.0};
    for (int slot = 0; slot <= 6; ++slot) {
      INFO("K_16 slot " << slot);
      REQUIRE(sameBits(join[static_cast<std::size_t>(slot)], exact[slot]));
      REQUIRE(sameBits(dense[static_cast<std::size_t>(slot)], exact[slot]));
    }
  }

  // Periodic BCC 3x3x3 (54 atoms, a = 2.8665).
  {
    const double a = 2.8665;
    const double L = 3.0 * a;
    std::vector<double> xyz;
    std::vector<int> ids;
    std::vector<int> types;
    int id = 1;
    for (int ix = 0; ix < 3; ++ix) {
      for (int iy = 0; iy < 3; ++iy) {
        for (int iz = 0; iz < 3; ++iz) {
          xyz.push_back(ix * a);
          xyz.push_back(iy * a);
          xyz.push_back(iz * a);
          ids.push_back(id++);
          types.push_back(1);
          xyz.push_back((ix + 0.5) * a);
          xyz.push_back((iy + 0.5) * a);
          xyz.push_back((iz + 0.5) * a);
          ids.push_back(id++);
          types.push_back(1);
        }
      }
    }
    const double box9[9] = {0.0, 0.0, 0.0, L, L, L, 0.0, 0.0, 0.0};
    seams_system *sys = seams_system_create();
    REQUIRE(sys != nullptr);
    REQUIRE(seams_system_set_atoms(sys, xyz.data(), ids.size(), box9, 9, types.data(),
                                   ids.data()) == SEAMS_OK);
    seams_cv *cv = nullptr;
    REQUIRE(seams_cv_create(0.5, 2.5, 6, 0, 3.3, 3.5, 6, &cv) == SEAMS_OK);
    REQUIRE(seams_cv_rebuild(cv, sys, 0, nullptr, 0, 0.1) == SEAMS_OK);

    const int n = static_cast<int>(ids.size());
    std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
    std::vector<int> col;
    std::vector<double> wcol;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == j) {
          continue;
        }
        double dx = xyz[static_cast<std::size_t>(3 * i)] - xyz[static_cast<std::size_t>(3 * j)];
        double dy = xyz[static_cast<std::size_t>(3 * i + 1)] - xyz[static_cast<std::size_t>(3 * j + 1)];
        double dz = xyz[static_cast<std::size_t>(3 * i + 2)] - xyz[static_cast<std::size_t>(3 * j + 2)];
        dx -= L * std::round(dx / L);
        dy -= L * std::round(dy / L);
        dz -= L * std::round(dz / L);
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 3.5) {
          double w = 0.0;
          REQUIRE(seams_switch_rational(r, 0.5, 2.5, 6, 0, 3.3, 3.5, &w, nullptr) == SEAMS_OK);
          if (w > 0.0) {
            col.push_back(j);
            wcol.push_back(w);
          }
        }
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
    }
    std::vector<double> join(7, 0.0);
    std::vector<double> dense(7, 0.0);
    REQUIRE(ringCountJoin(n, off, col, wcol, 6, join));
    REQUIRE(denseCrystalRingCounts(n, off, col, wcol, 6, dense));
    const int slots[] = {3, 4, 5, 6, 0};
    for (const int slot : slots) {
      double cvVal = 0.0;
      REQUIRE(seams_cv_value(cv, sys, SEAMS_CV_RING_COUNT, slot, &cvVal, nullptr, 0) == SEAMS_OK);
      INFO("BCC 3x3x3 slot " << slot);
      REQUIRE(sameBits(dense[static_cast<std::size_t>(slot)], join[static_cast<std::size_t>(slot)]));
      REQUIRE(sameBits(cvVal, join[static_cast<std::size_t>(slot)]));
    }
    seams_cv_destroy(cv);
    seams_system_destroy(sys);
  }
}

TEST_CASE("dense crystal ring counts refuse frames above the atom cap", "[smooth_cv]") {
  const int n = kDenseCrystalMaxAtoms + 1;
  std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
  std::vector<int> col;
  std::vector<double> wcol;
  for (int i = 0; i < n; ++i) {
    col.push_back((i + n - 1) % n);
    col.push_back((i + 1) % n);
    wcol.push_back(1.0);
    wcol.push_back(1.0);
    off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
  }
  std::vector<double> dense(7, 0.0);
  REQUIRE_FALSE(denseCrystalRingCounts(n, off, col, wcol, 6, dense));
  std::vector<double> alg(7, 0.0);
  std::vector<double> join(7, 0.0);
  REQUIRE(algebraicRingCounts(n, off, col, wcol, 6, alg));
  REQUIRE(ringCountJoin(n, off, col, wcol, 6, join));
  for (int slot = 0; slot <= 6; ++slot) {
    REQUIRE(sameBits(alg[static_cast<std::size_t>(slot)], join[static_cast<std::size_t>(slot)]));
  }
}

namespace {

std::vector<std::vector<int>> rowsWithin(const Frame &frame, double cutoff) {
  const int n = static_cast<int>(frame.n);
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  const double cut2 = cutoff * cutoff;
  for (int i = 0; i < n; ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
  }
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        double x = frame.xyz[3 * static_cast<std::size_t>(j) + static_cast<std::size_t>(d)] -
                   frame.xyz[3 * static_cast<std::size_t>(i) + static_cast<std::size_t>(d)];
        const double length = lengthOf(frame, d);
        x -= std::round(x / length) * length;
        r2 += x * x;
      }
      if (r2 <= cut2) {
        rows[static_cast<std::size_t>(i)].push_back(j);
        rows[static_cast<std::size_t>(j)].push_back(i);
      }
    }
  }
  return rows;
}

int eitherWayPrisms(const std::vector<std::vector<int>> &rows, int size) {
  // Rings larger than 6 are absent when the search stops at 6.
  const int maxRing = std::max(6, size);
  const smooth::Topology topo = smooth::buildTopology(rows, maxRing);
  const std::vector<double> ones(topo.edges.size(), 1.0);
  const std::vector<double> weight = smooth::ringWeights(topo, ones);
  std::vector<std::vector<int>> rings;
  for (int r = 0; r < topo.ringCount(); ++r) {
    if (topo.ringSize(r) != size || weight[static_cast<std::size_t>(r)] != 1.0) {
      continue;
    }
    rings.emplace_back(topo.ringAtoms.begin() + topo.ringOff[static_cast<std::size_t>(r)],
                       topo.ringAtoms.begin() + topo.ringOff[static_cast<std::size_t>(r) + 1]);
  }
  int count = 0;
  for (std::size_t a = 0; a < rings.size(); ++a) {
    for (std::size_t b = a + 1; b < rings.size(); ++b) {
      bool share = false;
      for (const int atom : rings[a]) {
        share = share || std::find(rings[b].begin(), rings[b].end(), atom) != rings[b].end();
      }
      if (share) {
        continue;
      }
      auto left = rings[a];
      auto right = rings[b];
      count += static_cast<int>(ring::basalPrismConditions(rows, left, right) ||
                                ring::basalPrismConditions(rows, right, left));
    }
  }
  return count;
}

Frame regularPrism() {
  Frame frame;
  frame.n = 12;
  frame.box9[3] = 40.0;
  frame.box9[4] = 40.0;
  frame.box9[5] = 40.0;
  constexpr double kSide = 2.4;
  constexpr double kPi = 3.14159265358979323846;
  for (int layer = 0; layer < 2; ++layer) {
    for (int i = 0; i < 6; ++i) {
      const double ang = i * kPi / 3.0;
      frame.xyz.push_back(20.0 + kSide * std::cos(ang));
      frame.xyz.push_back(20.0 + kSide * std::sin(ang));
      frame.xyz.push_back(layer == 0 ? 10.0 : 12.4);
    }
  }
  return frame;
}

Frame doubleDiamond() {
  static constexpr double kXyz[14][3] = {
      {25.4799996, 25.4799996, 19.1100006}, {25.4799996, 25.4799996, 25.4799996},
      {25.4799996, 22.2950001, 22.2950001}, {25.4799996, 28.6650009, 22.2950001},
      {22.2950001, 22.2950001, 25.4799996}, {22.2950001, 25.4799996, 22.2950001},
      {28.6650009, 25.4799996, 22.2950001}, {23.8880006, 20.7029991, 23.8880006},
      {23.8880006, 27.073, 23.8880006},     {27.073, 27.073, 20.7029991},
      {20.7029991, 23.8880006, 23.8880006}, {27.073, 23.8880006, 23.8880006},
      {23.8880006, 23.8880006, 20.7029991}, {23.8880006, 23.8880006, 27.073}};
  Frame frame;
  frame.n = 14;
  frame.box9[3] = 53.9690018;
  frame.box9[4] = 54.5289994;
  frame.box9[5] = 51.257;
  for (const auto &point : kXyz) {
    frame.xyz.push_back(point[0]);
    frame.xyz.push_back(point[1]);
    frame.xyz.push_back(point[2]);
  }
  return frame;
}

void bondGap(const Frame &frame, double cutoff, double &maxBond, double &minNon) {
  maxBond = 0.0;
  minNon = std::numeric_limits<double>::infinity();
  const int n = static_cast<int>(frame.n);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double x = frame.xyz[3 * static_cast<std::size_t>(j) + static_cast<std::size_t>(d)] -
                         frame.xyz[3 * static_cast<std::size_t>(i) + static_cast<std::size_t>(d)];
        r2 += x * x;
      }
      const double r = std::sqrt(r2);
      if (r <= cutoff) {
        maxBond = std::max(maxBond, r);
      } else {
        minNon = std::min(minNon, r);
      }
    }
  }
}

molSys::PointCloud<molSys::Point<double>, double> cloudOf(const Frame &frame) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {lengthOf(frame, 0), lengthOf(frame, 1), lengthOf(frame, 2)};
  cloud.nop = static_cast<int>(frame.n);
  for (int i = 0; i < cloud.nop; ++i) {
    molSys::Point<double> point;
    point.type = 1;
    point.atomID = i;
    point.x = frame.xyz[3 * static_cast<std::size_t>(i)];
    point.y = frame.xyz[3 * static_cast<std::size_t>(i) + 1];
    point.z = frame.xyz[3 * static_cast<std::size_t>(i) + 2];
    cloud.pts.push_back(point);
    cloud.idIndexMap[i] = i;
  }
  return cloud;
}

int equatorialFlags(const Frame &frame, double cutoff) {
  const auto rows = rowsWithin(frame, cutoff);
  auto cloud = cloudOf(frame);
  auto kept = ring::contractibleRings(primitive::ringNetwork(rows, 6), cloud);
  std::vector<std::vector<int>> six;
  for (auto &ring : kept) {
    if (ring.size() == 6) {
      six.push_back(std::move(ring));
    }
  }
  const ring::StackingPlanes planes = ring::stackingPlanes(six, rows);
  int count = 0;
  for (const bool flag : planes.equatorial) {
    count += static_cast<int>(flag);
  }
  return count;
}

} // namespace

TEST_CASE("unit weights leave the last frame available to the pair count", "[smooth_cv]") {
  const Frame prism = regularPrism();
  Api api(prism, kR0, 2.1, kN, kM, 2.3, 2.5, 6);
  api.rebuild(0.5);
  const auto pairs = [&] {
    std::size_t count = 0;
    REQUIRE(seams_cv_topology(api.cv, nullptr, nullptr, &count) == SEAMS_OK);
    return count;
  };
  api.value(SEAMS_CV_HEX_BASAL_PAIRS, 0);
  const auto initial = pairs();
  REQUIRE(initial > 0);

  // Increasing the radius from 2.4 to 2.6 closes every lateral bond
  // at 2.5 without moving any atom beyond half the skin.
  auto expanded = prism.xyz;
  for (std::size_t i = 0; i < prism.n; ++i) {
    for (std::size_t k = 0; k < 2; ++k) {
      auto &x = expanded[3 * i + k];
      x += (x - 20.0) / 12.0;
    }
  }
  api.place(expanded);
  std::vector<double> grad;
  api.value(SEAMS_CV_GYRATION_RG2, -1, &grad);
  REQUIRE(pairs() == 0);
  REQUIRE(api.value(SEAMS_CV_HEX_BASAL_PAIRS, 0, &grad) == 0.0);
  REQUIRE(pairs() == 0);

  api.place(prism.xyz);
  REQUIRE(seams_cv_state_clause(api.cv, 0, SEAMS_CV_GYRATION_RG2, -1, 7.0, 1.0, 1) ==
          SEAMS_OK);
  REQUIRE(seams_cv_state_clause(api.cv, 1, SEAMS_CV_STATE, 0, 0.0, 0.0, 1) == SEAMS_OK);
  const auto chi = api.states(&grad);
  REQUIRE(chi.size() == 2);
  REQUIRE(chi[0] == chi[1]);
  for (std::size_t i = 0; i < prism.xyz.size(); ++i) {
    REQUIRE(grad[i] == grad[prism.xyz.size() + i]);
  }
  REQUIRE(pairs() == initial);
  api.value(SEAMS_CV_HEX_BASAL_PAIRS, 0);
  REQUIRE(pairs() == initial);
}

TEST_CASE("prism stacks match the either-direction basal test at 0/1", "[smooth_cv]") {
  const Frame frame = regularPrism();
  const auto rows = rowsWithin(frame, 3.2);
  const int oracle = eitherWayPrisms(rows, 6);
  REQUIRE(oracle == 1);
  auto cloud = cloudOf(frame);
  auto kept = ring::contractibleRings(primitive::ringNetwork(rows, 6), cloud);
  std::vector<std::vector<int>> six;
  for (auto &ring : kept) {
    if (ring.size() == 6) {
      six.push_back(std::move(ring));
    }
  }
  std::vector<ring::strucType> types(six.size(), ring::strucType::unclassified);
  int perfect = 0;
  int imperfect = 0;
  std::vector<double> rmsd;
  ring::findPrisms(six, types, perfect, imperfect, rows, cloud, rmsd, false);
  REQUIRE(perfect == 1);

  Api api(frame, kR0, 2.6, kN, kM, 3.0, 3.2, 6);
  api.rebuild(0.0);
  REQUIRE(api.value(SEAMS_CV_PRISM_STACKS, 6) == static_cast<double>(oracle));
  REQUIRE(api.value(SEAMS_CV_PRISM_STACKS, 0) == static_cast<double>(oracle));
  REQUIRE(api.value(SEAMS_CV_PRISM_STACKS, 5) == 0.0);
  seams_cage_set *cages = nullptr;
  REQUIRE(seams_cages_find(api.sys, 3.2, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages) == SEAMS_OK);
  int nHex = 0;
  int nCubic = 0;
  int nWater = 0;
  int nBoth = 0;
  REQUIRE(seams_cages_counts(cages, &nHex, &nCubic, &nWater, &nBoth) == SEAMS_OK);
  seams_cages_destroy(cages);
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_WATER) == static_cast<double>(nWater));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) == static_cast<double>(nHex));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_CUBIC) == static_cast<double>(nCubic));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) == static_cast<double>(nBoth));
}

TEST_CASE("cage labels and equatorial counts match affiliation at 0/1", "[smooth_cv]") {
  const Frame frame = doubleDiamond();
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGap(frame, 3.5, maxBond, minNon);
  REQUIRE(maxBond + 1.0e-3 < minNon);
  REQUIRE(maxBond < 3.5);
  REQUIRE(minNon > 3.5);
  const double d0 = maxBond;
  const double dMax = 3.5;
  const double dOn = 0.5 * (d0 + dMax);
  Api api(frame, kR0, d0, kN, kM, dOn, dMax, 6);
  api.rebuild(0.0);

  seams_cage_set *cages = nullptr;
  REQUIRE(seams_cages_find(api.sys, dMax, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages) == SEAMS_OK);
  int nHex = 0;
  int nCubic = 0;
  int nWater = 0;
  int nBoth = 0;
  REQUIRE(seams_cages_counts(cages, &nHex, &nCubic, &nWater, &nBoth) == SEAMS_OK);
  seams_cages_destroy(cages);
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_WATER) == static_cast<double>(nWater));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) == static_cast<double>(nHex));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_CUBIC) == static_cast<double>(nCubic));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) == static_cast<double>(nBoth));
  REQUIRE(nWater + nHex + nCubic + nBoth == static_cast<int>(frame.n));

  const int equators = equatorialFlags(frame, dMax);
  REQUIRE(equators > 0);
  REQUIRE(api.value(SEAMS_CV_EQUATOR_COUNT, 0) == static_cast<double>(equators));
}

TEST_CASE("prism, cage-label and equatorial-count gradients match central differences",
          "[smooth_cv]") {
  Frame prism = regularPrism();
  prism.xyz[6 * 3 + 2] = 12.85;
  Api softPrism(prism, kR0, 2.6, kN, kM, 3.0, 3.2, 6);
  softPrism.rebuild(0.05);
  REQUIRE(softPrism.value(SEAMS_CV_PRISM_STACKS, 6) > 0.0);
  checkGradient(softPrism, SEAMS_CV_PRISM_STACKS, 6, "prism stacks");

  const Frame cage = doubleDiamond();
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGap(cage, 3.5, maxBond, minNon);
  REQUIRE(maxBond + 0.05 < minNon);
  const double d0 = maxBond - 0.2;
  const double dMax = std::min(3.5, maxBond + 0.5 * (minNon - maxBond));
  const double dOn = 0.5 * (d0 + dMax);
  const double skin = std::min(0.05, 0.25 * (minNon - dMax));
  REQUIRE(d0 > 0.0);
  REQUIRE(d0 < dOn);
  REQUIRE(dOn < dMax);
  REQUIRE(dMax + skin < minNon);
  Api softCage(cage, kR0, d0, kN, kM, dOn, dMax, 6);
  softCage.rebuild(skin);
  REQUIRE(softCage.value(SEAMS_CV_EQUATOR_COUNT, 0) > 0.0);
  checkGradient(softCage, SEAMS_CV_EQUATOR_COUNT, 0, "equatorial count");
  checkGradient(softCage, SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_CUBIC, "double-diamond label");
  checkGradient(softCage, SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_WATER, "water label");
}

namespace {

Frame iceCell(const IceIhCell &cell) {
  Frame frame;
  frame.xyz = cell.xyz;
  std::copy(cell.box9, cell.box9 + 9, frame.box9);
  frame.n = static_cast<std::size_t>(cell.n);
  return frame;
}

Frame iceIcCell(int side) {
  const double bond = 2.75;
  const double a = 4.0 * bond / std::sqrt(3.0);
  const double basis[8][3] = {{0.0, 0.0, 0.0},         {0.5, 0.5, 0.0},
                              {0.5, 0.0, 0.5},         {0.0, 0.5, 0.5},
                              {0.25, 0.25, 0.25},      {0.75, 0.75, 0.25},
                              {0.75, 0.25, 0.75},      {0.25, 0.75, 0.75}};
  Frame frame;
  frame.n = static_cast<std::size_t>(8 * side * side * side);
  frame.box9[3] = frame.box9[4] = frame.box9[5] = a * static_cast<double>(side);
  frame.xyz.reserve(3 * frame.n);
  for (int ix = 0; ix < side; ++ix) {
    for (int iy = 0; iy < side; ++iy) {
      for (int iz = 0; iz < side; ++iz) {
        for (int b = 0; b < 8; ++b) {
          frame.xyz.push_back((ix + basis[b][0]) * a);
          frame.xyz.push_back((iy + basis[b][1]) * a);
          frame.xyz.push_back((iz + basis[b][2]) * a);
        }
      }
    }
  }
  return frame;
}

Frame prismOf(int k, double cx, double cy) {
  Frame frame;
  frame.n = static_cast<std::size_t>(2 * k);
  constexpr double kSide = 2.4;
  constexpr double kPi = 3.14159265358979323846;
  const double radius = kSide / (2.0 * std::sin(kPi / static_cast<double>(k)));
  for (int layer = 0; layer < 2; ++layer) {
    for (int i = 0; i < k; ++i) {
      const double ang = 2.0 * kPi * static_cast<double>(i) / static_cast<double>(k);
      frame.xyz.push_back(cx + radius * std::cos(ang));
      frame.xyz.push_back(cy + radius * std::sin(ang));
      frame.xyz.push_back(layer == 0 ? 10.0 : 12.4);
    }
  }
  return frame;
}

Frame joinFrames(const Frame &left, const Frame &right, double lx, double ly, double lz) {
  Frame frame;
  frame.n = left.n + right.n;
  frame.box9[3] = lx;
  frame.box9[4] = ly;
  frame.box9[5] = lz;
  frame.xyz = left.xyz;
  frame.xyz.insert(frame.xyz.end(), right.xyz.begin(), right.xyz.end());
  return frame;
}

void bondGapWrapped(const Frame &frame, double cutoff, double &maxBond, double &minNon) {
  maxBond = 0.0;
  minNon = std::numeric_limits<double>::infinity();
  const int n = static_cast<int>(frame.n);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        double x = frame.xyz[3 * static_cast<std::size_t>(j) + static_cast<std::size_t>(d)] -
                   frame.xyz[3 * static_cast<std::size_t>(i) + static_cast<std::size_t>(d)];
        const double length = lengthOf(frame, d);
        x -= std::round(x / length) * length;
        r2 += x * x;
      }
      const double r = std::sqrt(r2);
      if (r <= cutoff) {
        maxBond = std::max(maxBond, r);
      } else {
        minNon = std::min(minNon, r);
      }
    }
  }
}

Frame readXyz(const std::string &path) {
  std::ifstream in(path);
  REQUIRE(in.good());
  std::string line;
  REQUIRE(static_cast<bool>(std::getline(in, line)));
  Frame frame;
  frame.n = static_cast<std::size_t>(std::stoul(line));
  REQUIRE(static_cast<bool>(std::getline(in, line)));
  const auto key = line.find("Lattice=\"");
  REQUIRE(key != std::string::npos);
  std::istringstream lattice(line.substr(key + 9));
  double cell[9];
  for (double &entry : cell) {
    REQUIRE(static_cast<bool>(lattice >> entry));
  }
  frame.box9[3] = cell[0];
  frame.box9[4] = cell[4];
  frame.box9[5] = cell[8];
  frame.xyz.reserve(3 * frame.n);
  for (std::size_t i = 0; i < frame.n; ++i) {
    REQUIRE(static_cast<bool>(std::getline(in, line)));
    std::istringstream row(line);
    std::string species;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    REQUIRE(static_cast<bool>(row >> species >> x >> y >> z));
    frame.xyz.push_back(x);
    frame.xyz.push_back(y);
    frame.xyz.push_back(z);
  }
  return frame;
}

Frame readLammps(const std::string &path) {
  std::ifstream in(path);
  REQUIRE(in.good());
  std::string line;
  int n = 0;
  double lo[3]{};
  double hi[3]{};
  bool sawAtoms = false;
  while (std::getline(in, line)) {
    if (line.rfind("ITEM: NUMBER OF ATOMS", 0) == 0) {
      REQUIRE(static_cast<bool>(std::getline(in, line)));
      n = std::stoi(line);
    } else if (line.rfind("ITEM: BOX BOUNDS", 0) == 0) {
      for (int d = 0; d < 3; ++d) {
        REQUIRE(static_cast<bool>(std::getline(in, line)));
        std::istringstream row(line);
        REQUIRE(static_cast<bool>(row >> lo[d] >> hi[d]));
      }
    } else if (line.rfind("ITEM: ATOMS", 0) == 0) {
      sawAtoms = true;
      break;
    }
  }
  REQUIRE(sawAtoms);
  REQUIRE(n > 0);
  std::vector<std::pair<int, std::array<double, 3>>> rows;
  rows.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    REQUIRE(static_cast<bool>(std::getline(in, line)));
    std::istringstream row(line);
    int id = 0;
    int type = 0;
    std::array<double, 3> xyz{};
    REQUIRE(static_cast<bool>(row >> id >> type >> xyz[0] >> xyz[1] >> xyz[2]));
    rows.push_back({id, xyz});
  }
  std::sort(rows.begin(), rows.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  Frame frame;
  frame.n = static_cast<std::size_t>(n);
  for (int d = 0; d < 3; ++d) {
    frame.box9[d] = lo[d];
    frame.box9[3 + d] = hi[d] - lo[d];
  }
  frame.xyz.reserve(3 * frame.n);
  for (const auto &row : rows) {
    frame.xyz.push_back(row.second[0]);
    frame.xyz.push_back(row.second[1]);
    frame.xyz.push_back(row.second[2]);
  }
  return frame;
}

int packedDoubleDiamonds(const Frame &frame, double cutoff) {
  const auto rows = rowsWithin(frame, cutoff);
  auto cloud = cloudOf(frame);
  auto kept = ring::contractibleRings(primitive::ringNetwork(rows, 6), cloud);
  std::vector<std::vector<int>> six;
  for (auto &ring : kept) {
    if (ring.size() == 6) {
      six.push_back(std::move(ring));
    }
  }
  std::vector<ring::strucType> types(six.size(), ring::strucType::unclassified);
  std::vector<cage::Cage> cages;
  const auto hc = ring::findHC(six, types, rows, cages);
  ring::findDDC(six, types, hc, cages);
  int packed = 0;
  for (const auto &one : cages) {
    packed += static_cast<int>(one.type == cage::cageType::DoubleDiaC);
  }
  return packed;
}

std::vector<std::vector<int>> pageGraph(int pages) {
  const int n = 6 + 6 * pages * 3;
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  auto link = [&](int a, int b) {
    rows[static_cast<std::size_t>(a)].push_back(b);
    rows[static_cast<std::size_t>(b)].push_back(a);
  };
  for (int i = 0; i < n; ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
  }
  for (int i = 0; i < 6; ++i) {
    link(i, (i + 1) % 6);
  }
  int next = 6;
  for (int leg = 0; leg < 6; ++leg) {
    const int from = leg;
    const int to = (leg + 2) % 6;
    for (int page = 0; page < pages; ++page) {
      const int a = next++;
      const int b = next++;
      const int c = next++;
      link(from, a);
      link(a, b);
      link(b, c);
      link(c, to);
    }
  }
  REQUIRE(next == n);
  return rows;
}

// The hexagonal cage and the double-diamond cage share one atom. The
// diamond is turned by 80 degrees about that atom, which is the turn that
// keeps every other cross pair longer than the cage bonds.
Frame fusedCages() {
  const Frame hc = readXyz("../templates/hc.xyz");
  const Frame ddc = readXyz("../templates/ddc.xyz");
  const double origin[3] = {hc.xyz[0], hc.xyz[1], hc.xyz[2]};
  const double from[3] = {ddc.xyz[0], ddc.xyz[1], ddc.xyz[2]};
  constexpr double kPi = 3.14159265358979323846;
  const double ang = 4.0 * kPi / 9.0;
  const double c = std::cos(ang);
  const double s = std::sin(ang);
  Frame frame;
  frame.n = hc.n + ddc.n - 1;
  frame.box9[3] = 80.0;
  frame.box9[4] = 80.0;
  frame.box9[5] = 80.0;
  frame.xyz = hc.xyz;
  for (std::size_t i = 1; i < ddc.n; ++i) {
    const double x = ddc.xyz[3 * i] - from[0];
    const double y = ddc.xyz[3 * i + 1] - from[1];
    const double z = ddc.xyz[3 * i + 2] - from[2];
    frame.xyz.push_back(origin[0] + c * x - s * y);
    frame.xyz.push_back(origin[1] + s * x + c * y);
    frame.xyz.push_back(origin[2] + z);
  }
  return frame;
}

void requireSharpAgreement(const Frame &frame, const char *name, bool wantCage) {
  INFO(name);
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGapWrapped(frame, 3.5, maxBond, minNon);
  REQUIRE(maxBond > 0.0);
  REQUIRE(maxBond + 1.0e-3 < minNon);
  REQUIRE(minNon > 3.5);
  const double d0 = maxBond;
  const double dMax = 3.5;
  const double dOn = 0.5 * (d0 + dMax);
  Api api(frame, kR0, d0, kN, kM, dOn, dMax, 6);
  api.rebuild(0.0);
  seams_cage_set *cages = nullptr;
  REQUIRE(seams_cages_find(api.sys, dMax, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages) == SEAMS_OK);
  int nHex = 0;
  int nCubic = 0;
  int nWater = 0;
  int nBoth = 0;
  REQUIRE(seams_cages_counts(cages, &nHex, &nCubic, &nWater, &nBoth) == SEAMS_OK);
  seams_cages_destroy(cages);
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_WATER) == static_cast<double>(nWater));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) == static_cast<double>(nHex));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_CUBIC) == static_cast<double>(nCubic));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) == static_cast<double>(nBoth));
  REQUIRE(nWater + nHex + nCubic + nBoth == static_cast<int>(frame.n));
  if (wantCage) {
    REQUIRE((nHex > 0 || nCubic > 0));
  }
}

} // namespace

TEST_CASE("HC and BOTH labels match the cage census at 0/1", "[smooth_cv]") {
  requireSharpAgreement(readXyz("../templates/hc.xyz"), "hc.xyz", true);
  requireSharpAgreement(readXyz("../templates/ddc.xyz"), "ddc.xyz", true);
  requireSharpAgreement(iceCell(iceIhOrtho(2, 2, 2)), "ice Ih", true);
  requireSharpAgreement(iceIcCell(2), "ice Ic", true);
  requireSharpAgreement(readLammps("traj/genice_sI.lammpstrj"), "sI", false);

  const Frame hc = readXyz("../templates/hc.xyz");
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGapWrapped(hc, 3.5, maxBond, minNon);
  Api api(hc, kR0, maxBond, kN, kM, 0.5 * (maxBond + 3.5), 3.5, 6);
  api.rebuild(0.0);
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) > 0.0);
  seams_cage_set *cages = nullptr;
  REQUIRE(seams_cages_find(api.sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages) == SEAMS_OK);
  int nHex = 0;
  int nCubic = 0;
  int nWater = 0;
  int nBoth = 0;
  REQUIRE(seams_cages_counts(cages, &nHex, &nCubic, &nWater, &nBoth) == SEAMS_OK);
  seams_cages_destroy(cages);
  REQUIRE(nHex > 0);
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) == static_cast<double>(nHex));
  REQUIRE(api.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) == static_cast<double>(nBoth));

  const Frame fused = fusedCages();
  requireSharpAgreement(fused, "shared atom", true);
  double fusedBond = 0.0;
  double fusedNon = 0.0;
  bondGapWrapped(fused, 3.5, fusedBond, fusedNon);
  Api fusedApi(fused, kR0, fusedBond, kN, kM, 0.5 * (fusedBond + 3.5), 3.5, 6);
  fusedApi.rebuild(0.0);
  REQUIRE(fusedApi.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) > 0.0);
  REQUIRE(fusedApi.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) > 0.0);
}

TEST_CASE("HC and BOTH label gradients match central differences", "[smooth_cv]") {
  const Frame hc = readXyz("../templates/hc.xyz");
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGapWrapped(hc, 3.5, maxBond, minNon);
  REQUIRE(maxBond + 0.05 < minNon);
  const double d0 = maxBond - 0.2;
  const double dMax = std::min(3.5, maxBond + 0.5 * (minNon - maxBond));
  const double dOn = 0.5 * (d0 + dMax);
  const double skin = std::min(0.05, 0.25 * (minNon - dMax));
  REQUIRE(dMax + skin < minNon);
  Api softHc(hc, kR0, d0, kN, kM, dOn, dMax, 6);
  softHc.rebuild(skin);
  REQUIRE(softHc.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX) > 0.0);
  checkGradient(softHc, SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_HEX, "hexagonal label");

  const Frame fused = fusedCages();
  bondGapWrapped(fused, 3.2, maxBond, minNon);
  REQUIRE(maxBond > 2.6);
  REQUIRE(maxBond < 3.2);
  REQUIRE(minNon > 3.25);
  Api softBoth(fused, kR0, 2.6, kN, kM, 2.85, 3.2, 6);
  softBoth.rebuild(0.05);
  REQUIRE(softBoth.value(SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH) > 0.0);
  checkGradient(softBoth, SEAMS_CV_CAGE_LABEL, SEAMS_CAGE_BOTH, "both label");
}

TEST_CASE("pentagonal prisms and mixed sizes match the either-direction test", "[smooth_cv]") {
  Frame pentagon = prismOf(5, 20.0, 20.0);
  pentagon.box9[3] = 80.0;
  pentagon.box9[4] = 80.0;
  pentagon.box9[5] = 40.0;
  const auto pentRows = rowsWithin(pentagon, 3.2);
  REQUIRE(eitherWayPrisms(pentRows, 5) == 1);
  Api pentApi(pentagon, kR0, 2.6, kN, kM, 3.0, 3.2, 6);
  pentApi.rebuild(0.0);
  REQUIRE(pentApi.value(SEAMS_CV_PRISM_STACKS, 5) == 1.0);
  REQUIRE(pentApi.value(SEAMS_CV_PRISM_STACKS, 6) ==
          static_cast<double>(eitherWayPrisms(pentRows, 6)));
  double pentSum = 0.0;
  for (int size = 3; size <= 6; ++size) {
    pentSum += static_cast<double>(eitherWayPrisms(pentRows, size));
  }
  REQUIRE(pentApi.value(SEAMS_CV_PRISM_STACKS, 0) == pentSum);

  Frame hexagon = prismOf(6, 55.0, 20.0);
  Frame mixed = joinFrames(pentagon, hexagon, 80.0, 80.0, 40.0);
  const auto mixedRows = rowsWithin(mixed, 3.2);
  Api mixedApi(mixed, kR0, 2.6, kN, kM, 3.0, 3.2, 6);
  mixedApi.rebuild(0.0);
  REQUIRE(eitherWayPrisms(mixedRows, 5) == 1);
  REQUIRE(eitherWayPrisms(mixedRows, 6) == 1);
  REQUIRE(mixedApi.value(SEAMS_CV_PRISM_STACKS, 5) == 1.0);
  REQUIRE(mixedApi.value(SEAMS_CV_PRISM_STACKS, 6) == 1.0);
  double mixedSum = 0.0;
  for (int size = 3; size <= 6; ++size) {
    mixedSum += static_cast<double>(eitherWayPrisms(mixedRows, size));
  }
  REQUIRE(mixedApi.value(SEAMS_CV_PRISM_STACKS, 0) == mixedSum);
  REQUIRE(mixedSum > 2.0 - 1.0e-12);
}

TEST_CASE("prism stacks of ring sizes 7 through 10 match the either-direction test",
          "[smooth_cv]") {
  // prismOf uses side 2.4 and separates the layers by 2.4.
  // Every prism edge is inside the 3.2 cutoff.
  // max_ring follows the oracle.
  constexpr double kCut = 3.2;
  for (int k = 7; k <= 10; ++k) {
    Frame frame = prismOf(k, 40.0, 40.0);
    frame.box9[3] = 80.0;
    frame.box9[4] = 80.0;
    frame.box9[5] = 40.0;
    const auto rows = rowsWithin(frame, kCut);
    auto apart = [&](int a, int b) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double x = frame.xyz[3 * static_cast<std::size_t>(b) + static_cast<std::size_t>(d)] -
                         frame.xyz[3 * static_cast<std::size_t>(a) + static_cast<std::size_t>(d)];
        r2 += x * x;
      }
      return std::sqrt(r2);
    };
    auto linked = [&](int a, int b) {
      const auto &row = rows[static_cast<std::size_t>(a)];
      return std::find(row.begin(), row.end(), b) != row.end();
    };
    for (int i = 0; i < k; ++i) {
      const int next = (i + 1) % k;
      const int upper = k + i;
      const int upperNext = k + next;
      REQUIRE(apart(i, next) <= kCut);
      REQUIRE(apart(upper, upperNext) <= kCut);
      REQUIRE(apart(i, upper) <= kCut);
      REQUIRE(linked(i, next));
      REQUIRE(linked(upper, upperNext));
      REQUIRE(linked(i, upper));
    }
    const int oracle = eitherWayPrisms(rows, k);
    REQUIRE(oracle == 1);
    Api api(frame, kR0, 2.6, kN, kM, 3.0, kCut, std::max(6, k));
    api.rebuild(0.0);
    REQUIRE(api.value(SEAMS_CV_PRISM_STACKS, k) == static_cast<double>(oracle));
  }
}


TEST_CASE("prism stacks of ring sizes 7 through 10 cross the periodic boundary",
          "[smooth_cv]") {
  // A prism centred on the x = 0 face has edges across that face.
  // The stored coordinates are wrapped into the cell.
  // The raw separation of such an edge exceeds the cutoff.
  // The minimum image of that edge stays inside the cutoff.
  constexpr double kCut = 3.2;
  constexpr double kLen = 80.0;
  for (int k = 7; k <= 10; ++k) {
    Frame frame = prismOf(k, 0.0, 40.0);
    frame.box9[3] = kLen;
    frame.box9[4] = kLen;
    frame.box9[5] = 40.0;
    for (std::size_t c = 0; c < frame.xyz.size(); c += 3) {
      double &x = frame.xyz[c];
      x -= std::floor(x / kLen) * kLen;
    }
    const auto rows = rowsWithin(frame, kCut);
    auto raw = [&](int a, int b) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double x = frame.xyz[3 * static_cast<std::size_t>(b) + static_cast<std::size_t>(d)] -
                         frame.xyz[3 * static_cast<std::size_t>(a) + static_cast<std::size_t>(d)];
        r2 += x * x;
      }
      return std::sqrt(r2);
    };
    auto image = [&](int a, int b) {
      double r2 = 0.0;
      for (int d = 0; d < 3; ++d) {
        double x = frame.xyz[3 * static_cast<std::size_t>(b) + static_cast<std::size_t>(d)] -
                   frame.xyz[3 * static_cast<std::size_t>(a) + static_cast<std::size_t>(d)];
        const double length = lengthOf(frame, d);
        x -= std::round(x / length) * length;
        r2 += x * x;
      }
      return std::sqrt(r2);
    };
    auto linked = [&](int a, int b) {
      const auto &row = rows[static_cast<std::size_t>(a)];
      return std::find(row.begin(), row.end(), b) != row.end();
    };
    int crossing = 0;
    for (int i = 0; i < k; ++i) {
      const int next = (i + 1) % k;
      const int upper = k + i;
      const int upperNext = k + next;
      const int pairs[3][2] = {{i, next}, {upper, upperNext}, {i, upper}};
      for (const auto &pair : pairs) {
        const double near = image(pair[0], pair[1]);
        REQUIRE(near <= kCut);
        REQUIRE(linked(pair[0], pair[1]));
        if (raw(pair[0], pair[1]) > kCut) {
          ++crossing;
        }
      }
    }
    REQUIRE(crossing > 0);
    const int oracle = eitherWayPrisms(rows, k);
    REQUIRE(oracle == 1);
    Api api(frame, kR0, 2.6, kN, kM, 3.0, kCut, std::max(6, k));
    api.rebuild(0.0);
    REQUIRE(api.value(SEAMS_CV_PRISM_STACKS, k) == static_cast<double>(oracle));
  }
}

TEST_CASE("equatorial census and the packed double-diamond count differ", "[smooth_cv]") {
  const Frame frame = iceIcCell(2);
  double maxBond = 0.0;
  double minNon = 0.0;
  bondGapWrapped(frame, 3.5, maxBond, minNon);
  REQUIRE(maxBond + 1.0e-3 < minNon);
  const double d0 = maxBond;
  const double dMax = 3.5;
  const double dOn = 0.5 * (d0 + dMax);
  Api api(frame, kR0, d0, kN, kM, dOn, dMax, 6);
  api.rebuild(0.0);
  const int census = equatorialFlags(frame, dMax);
  const int packed = packedDoubleDiamonds(frame, dMax);
  INFO("census " << census << " packed " << packed);
  REQUIRE(census > 0);
  REQUIRE(packed > 1);
  REQUIRE(census != packed);
  REQUIRE(api.value(SEAMS_CV_EQUATOR_COUNT, 0) == static_cast<double>(census));
}

TEST_CASE("a wide equatorial page spans more than fourteen molecules", "[smooth_cv]") {
  // Each page adds three atoms none of the other pages use, so six pages
  // already cannot form a 14-atom chain, and a seventh page does not throw.
  smooth::Workspace six(smooth::makeSwitch(kR0, kD0, kN, kM, kOn, kMax), 6);
  REQUIRE_NOTHROW(six.indexNeighbourRows(pageGraph(6)));
  smooth::Workspace seven(smooth::makeSwitch(kR0, kD0, kN, kM, kOn, kMax), 6);
  REQUIRE_NOTHROW(seven.indexNeighbourRows(pageGraph(7)));
}

Frame cubicIceCell() {
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_read(sys, "traj/cubic-real-7.fixture.lammpstrj", 1, -1) == SEAMS_OK);
  std::size_t n = 0;
  REQUIRE(seams_system_natoms(sys, &n) == SEAMS_OK);
  Frame cell;
  cell.n = n;
  cell.xyz.resize(3 * n);
  REQUIRE(seams_system_positions(sys, cell.xyz.data(), cell.xyz.size()) == SEAMS_OK);
  REQUIRE(seams_system_box(sys, cell.box9, 9) == SEAMS_OK);
  seams_system_destroy(sys);
  return cell;
}

Frame tileFrame(const Frame &cell, int nrep) {
  const double ox = cell.box9[0];
  const double oy = cell.box9[1];
  const double oz = cell.box9[2];
  const double lx = cell.box9[3];
  const double ly = cell.box9[4];
  const double lz = cell.box9[5];
  Frame tiled;
  tiled.n = cell.n * static_cast<std::size_t>(nrep) * static_cast<std::size_t>(nrep) *
            static_cast<std::size_t>(nrep);
  tiled.xyz.resize(3 * tiled.n);
  std::size_t w = 0;
  for (int ix = 0; ix < nrep; ++ix) {
    for (int iy = 0; iy < nrep; ++iy) {
      for (int iz = 0; iz < nrep; ++iz) {
        for (std::size_t a = 0; a < cell.n; ++a) {
          tiled.xyz[w++] = cell.xyz[3 * a] - ox + static_cast<double>(ix) * lx;
          tiled.xyz[w++] = cell.xyz[3 * a + 1] - oy + static_cast<double>(iy) * ly;
          tiled.xyz[w++] = cell.xyz[3 * a + 2] - oz + static_cast<double>(iz) * lz;
        }
      }
    }
  }
  tiled.box9[3] = static_cast<double>(nrep) * lx;
  tiled.box9[4] = static_cast<double>(nrep) * ly;
  tiled.box9[5] = static_cast<double>(nrep) * lz;
  return tiled;
}

TEST_CASE("a cubic ice tile past the frame step budget keeps the cell value",
          "[smooth_cv][large_frame]") {
  const Frame cell = cubicIceCell();
  REQUIRE(cell.n == 4096);
  const Frame tiled = tileFrame(cell, 3);
  REQUIRE(tiled.n == 110592);
  Api small(cell, 0.3, 2.6, 6, 12, 3.0, 3.5, 6);
  Api large(tiled, 0.3, 2.6, 6, 12, 3.0, 3.5, 6);
  small.rebuild(0.0);
  large.rebuild(0.0);
  std::size_t cellEdges = 0;
  std::size_t cellRings = 0;
  std::size_t cellPairs = 0;
  std::size_t tileEdges = 0;
  std::size_t tileRings = 0;
  std::size_t tilePairs = 0;
  REQUIRE(seams_cv_topology(small.cv, &cellEdges, &cellRings, &cellPairs) == SEAMS_OK);
  REQUIRE(seams_cv_topology(large.cv, &tileEdges, &tileRings, &tilePairs) == SEAMS_OK);
  REQUIRE(cellRings > 0);
  REQUIRE(tileRings == 27 * cellRings);
  REQUIRE(tileEdges == 27 * cellEdges);
  const int kinds[] = {SEAMS_CV_HEX_BASAL_PAIRS, SEAMS_CV_PRISM_STACKS, SEAMS_CV_CAGE_LABEL,
                       SEAMS_CV_CAGE_LABEL, SEAMS_CV_EQUATOR_COUNT};
  const int args[] = {0, 0, 1, 2, 0};
  for (int i = 0; i < 5; ++i) {
    const double one = small.value(kinds[i], args[i]);
    const double many = large.value(kinds[i], args[i]);
    INFO("kind " << kinds[i] << " arg " << args[i] << " cell " << one << " tile " << many);
    if (kinds[i] == SEAMS_CV_EQUATOR_COUNT || args[i] == 2) {
      REQUIRE(one > 0.0);
    }
    if (one == 0.0) {
      REQUIRE(many == 0.0);
    } else {
      // Summation order moves the ratio by about 1e-11 on this equator.
      REQUIRE(std::abs(many / one - 27.0) <= 1e-10);
    }
  }
}

TEST_CASE("a body-centred crystal stays inside the per-root degree budget", "[smooth_cv]") {
  const double a = 2.8665;
  const double L = 3.0 * a;
  Frame frame;
  frame.n = 54;
  frame.xyz.reserve(3 * frame.n);
  for (int ix = 0; ix < 3; ++ix) {
    for (int iy = 0; iy < 3; ++iy) {
      for (int iz = 0; iz < 3; ++iz) {
        frame.xyz.insert(frame.xyz.end(), {ix * a, iy * a, iz * a});
        frame.xyz.insert(frame.xyz.end(), {(ix + 0.5) * a, (iy + 0.5) * a, (iz + 0.5) * a});
      }
    }
  }
  frame.box9[3] = frame.box9[4] = frame.box9[5] = L;
  Api api(frame, 0.5, 2.5, 6, 0, 3.3, 3.5, 6);
  api.rebuild(0.1);
  const double rings = api.value(SEAMS_CV_RING_COUNT, 0);
  REQUIRE(std::isfinite(rings));
  REQUIRE(rings > 0.0);
  seams_neighbours *nb = nullptr;
  REQUIRE(seams_neighbours_build(api.sys, 3.6, 0, SEAMS_GRAPH_CUTOFF, &nb) == SEAMS_OK);
  std::size_t nOff = 0;
  std::size_t nnz = 0;
  REQUIRE(seams_neighbours_copy(nb, nullptr, 0, &nOff, nullptr, 0, &nnz) == SEAMS_OK);
  std::vector<int> off(nOff);
  std::vector<int> cols(nnz);
  REQUIRE(seams_neighbours_copy(nb, off.data(), nOff, &nOff, cols.data(), nnz, &nnz) == SEAMS_OK);
  seams_neighbours_destroy(nb);
  const int n = static_cast<int>(nOff) - 1;
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  int degree = 0;
  for (int i = 0; i < n; ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
    const int span = off[static_cast<std::size_t>(i) + 1] - off[static_cast<std::size_t>(i)];
    degree = std::max(degree, span);
    for (int k = off[static_cast<std::size_t>(i)]; k < off[static_cast<std::size_t>(i) + 1]; ++k) {
      rows[static_cast<std::size_t>(i)].push_back(cols[static_cast<std::size_t>(k)]);
    }
  }
  const smooth::Topology topo = smooth::buildTopology(rows, 6);
  std::int64_t term = 1;
  std::int64_t bound = 0;
  for (int k = 0; k < 3; ++k) {
    term *= degree;
    bound += term;
  }
  REQUIRE(topo.stepBudget == bound);
  REQUIRE(topo.maxRootSteps <= topo.stepBudget);
  REQUIRE(static_cast<std::int64_t>(topo.maxRootRings) <= topo.ringBudget);
}

TEST_CASE("the ice interface returns rings at neighbour skins 0, 0.5 and 1", "[smooth_cv]") {
  const Frame frame = readLammps("traj/interface_f0.lammpstrj");
  REQUIRE(frame.n == 864);
  for (const double skin : {0.0, 0.5, 1.0}) {
    Api api(frame, 0.3, 2.6, 6, 12, 3.0, 3.5, 6);
    api.rebuild(skin);
    const double counted = api.value(SEAMS_CV_RING_COUNT, 6);
    REQUIRE(std::isfinite(counted));
    REQUIRE(counted > 0.0);
    if (skin == 0.0) {
      const double basal = api.value(SEAMS_CV_HEX_BASAL_PAIRS, 0);
      REQUIRE(std::isfinite(basal));
    }
    const double cutoff = 3.5 + skin;
    seams_neighbours *nb = nullptr;
    REQUIRE(seams_neighbours_build(api.sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, &nb) == SEAMS_OK);
    std::size_t nOff = 0;
    std::size_t nnz = 0;
    REQUIRE(seams_neighbours_copy(nb, nullptr, 0, &nOff, nullptr, 0, &nnz) == SEAMS_OK);
    std::vector<int> off(nOff);
    std::vector<int> cols(nnz);
    REQUIRE(seams_neighbours_copy(nb, off.data(), nOff, &nOff, cols.data(), nnz, &nnz) ==
            SEAMS_OK);
    seams_neighbours_destroy(nb);
    const int n = static_cast<int>(nOff) - 1;
    std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      rows[static_cast<std::size_t>(i)].push_back(i);
      for (int k = off[static_cast<std::size_t>(i)]; k < off[static_cast<std::size_t>(i) + 1];
           ++k) {
        rows[static_cast<std::size_t>(i)].push_back(cols[static_cast<std::size_t>(k)]);
      }
    }
    const smooth::Topology topo = smooth::buildTopology(rows, 6);
    REQUIRE(topo.maxRootSteps <= topo.stepBudget);
    REQUIRE(static_cast<std::int64_t>(topo.maxRootRings) <= topo.ringBudget);
    // Bond weights of 1 make a shortcut a factor of zero, so weight one is
    // exactly the cycles with no shorter path. That is the primitive set.
    std::vector<double> ones(topo.edges.size(), 1.0);
    const std::vector<double> weights = smooth::ringWeights(topo, ones);
    std::set<std::vector<int>> soft;
    for (int r = 0; r < topo.ringCount(); ++r) {
      if (weights[static_cast<std::size_t>(r)] != 1.0) {
        continue;
      }
      std::vector<int> ring(topo.ringAtoms.begin() + topo.ringOff[static_cast<std::size_t>(r)],
                            topo.ringAtoms.begin() +
                                topo.ringOff[static_cast<std::size_t>(r) + 1]);
      std::sort(ring.begin(), ring.end());
      soft.insert(std::move(ring));
    }
    seams_rings *found = nullptr;
    REQUIRE(seams_rings_find(api.sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, 6, &found) == SEAMS_OK);
    std::set<std::vector<int>> hard;
    std::vector<int> atoms(16);
    for (int k = 0; k < seams_rings_count(found); ++k) {
      std::size_t len = 0;
      REQUIRE(seams_rings_vertices(found, k, atoms.data(), atoms.size(), &len) == SEAMS_OK);
      std::vector<int> ring(atoms.begin(), atoms.begin() + static_cast<std::ptrdiff_t>(len));
      std::sort(ring.begin(), ring.end());
      hard.insert(std::move(ring));
    }
    seams_rings_destroy(found);
    REQUIRE(soft.size() == hard.size());
    REQUIRE(soft == hard);
  }
}

TEST_CASE("a Voronoi query leaves the next collective-variable rebuild unchanged",
          "[smooth_cv]") {
  auto load = []() {
    seams_system *sys = seams_system_create();
    REQUIRE(sys != nullptr);
    REQUIRE(seams_system_read(sys, "traj/ice1h.lammpstrj", 1, -1) == SEAMS_OK);
    return sys;
  };
  auto measure = [](seams_system *sys, std::size_t &edges, double &basal) {
    seams_cv *cv = nullptr;
    REQUIRE(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, &cv) == SEAMS_OK);
    REQUIRE(seams_cv_rebuild(cv, sys, 0, nullptr, 0, 0.0) == SEAMS_OK);
    std::size_t rings = 0;
    std::size_t pairs = 0;
    REQUIRE(seams_cv_topology(cv, &edges, &rings, &pairs) == SEAMS_OK);
    REQUIRE(seams_cv_value(cv, sys, SEAMS_CV_HEX_BASAL_PAIRS, 0, &basal, nullptr, 0) ==
            SEAMS_OK);
    seams_cv_destroy(cv);
    REQUIRE(edges > 0);
    REQUIRE(rings > 0);
  };

  seams_system *sys = load();
  seams_voronoi *cells = nullptr;
  REQUIRE(seams_voronoi_find(sys, 0.0, &cells) == SEAMS_OK);
  REQUIRE(cells != nullptr);
  seams_voronoi_destroy(cells);
  std::size_t edges = 0;
  double basal = 0.0;
  measure(sys, edges, basal);
  seams_system_destroy(sys);

  seams_system *fresh = load();
  std::size_t freshEdges = 0;
  double freshBasal = 0.0;
  measure(fresh, freshEdges, freshBasal);
  seams_system_destroy(fresh);
  REQUIRE(edges == freshEdges);
  REQUIRE(basal == freshBasal);
}

TEST_CASE("a thin cluster above the flatness limit keeps its volume and gradient",
          "[smooth_cv][limits]") {
  // Eight atoms along an oblique axis, h apart, each moved sideways by w. The
  // signs make the gyration tensor diagonal in these axes, with eigenvalues
  // 5.25 h^2, w^2 and w^2, so the volume and its gradient have closed forms.
  // The tensor is stored to one rounding of its largest entry, and that
  // rounding over the smallest eigenvalue sets the tolerance.
  const double h = 1.1;
  const double r5 = std::sqrt(5.0);
  const double r14 = std::sqrt(14.0);
  const double r70 = std::sqrt(70.0);
  const std::array<std::array<double, 3>, 3> axes{{{1.0 / r14, 2.0 / r14, 3.0 / r14},
                                                   {2.0 / r5, -1.0 / r5, 0.0},
                                                   {3.0 / r70, 6.0 / r70, -5.0 / r70}}};
  constexpr std::array<double, 8> kSide{1.0, -1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
  constexpr std::array<double, 8> kUp{1.0, -1.0, 1.0, -1.0, -1.0, 1.0, -1.0, 1.0};
  for (const double ratio : {1e-7, 1e-9, 2e-10, 5e-11}) {
    const double w = h * std::sqrt(5.25 * ratio);
    Frame f;
    f.n = kSide.size();
    for (std::size_t k = 0; k < f.n; ++k) {
      const double t = (static_cast<double>(k) - 3.5) * h;
      for (std::size_t d = 0; d < 3; ++d) {
        f.xyz.push_back(25.0 + t * axes[0][d] + w * (kSide[k] * axes[1][d] + kUp[k] * axes[2][d]));
      }
    }
    f.box9[3] = f.box9[4] = f.box9[5] = 50.0;
    Api api(f, kR0, kD0, kN, kM, kOn, kMax, 6);
    api.rebuild(0.3);
    std::vector<double> grad;
    const double v = api.value(SEAMS_CV_GYRATION_VOLUME, -1, &grad);
    INFO("eigenvalue ratio " << ratio << ", V " << v);
    if (ratio <= 1e-10) {
      REQUIRE(v == 0.0);
      REQUIRE(std::all_of(grad.begin(), grad.end(), [](double g) { return g == 0.0; }));
      continue;
    }
    const double tolerance = 1e-14 / ratio;
    const double volume =
        4.0 * std::acos(-1.0) / 3.0 * std::pow(5.0, 1.5) * std::sqrt(5.25) * h * w * w;
    REQUIRE(std::abs(v - volume) < tolerance * volume);
    for (std::size_t k = 0; k < f.n; ++k) {
      // dV/du = V G^-1 (u - c) / 8, one component along each axis.
      const std::array<double, 3> inverse{(static_cast<double>(k) - 3.5) / (5.25 * h),
                                          kSide[k] / w, kUp[k] / w};
      for (std::size_t a = 0; a < 3; ++a) {
        const double want = volume * inverse[a] / 8.0;
        const double got = grad[3 * k] * axes[a][0] + grad[3 * k + 1] * axes[a][1] +
                           grad[3 * k + 2] * axes[a][2];
        INFO("atom " << k << ", axis " << a << ", gradient " << got << ", exact " << want);
        REQUIRE(std::abs(got - want) < tolerance * std::abs(want));
      }
    }
  }
}
