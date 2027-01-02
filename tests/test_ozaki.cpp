#include <centred.hpp>
#include <ozaki.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

// gmp.h, which mpfr.h includes, mixes int and size_t in a conditional
// expression. That is the library's header, not this file.
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-conversion"
#endif
#include <mpfr.h>
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

double mpfrAbsErr(const double *x, const double *y, int n, double value) {
  mpfr_t acc, a, b, p, got, err;
  mpfr_init2(acc, 4096);
  mpfr_init2(a, 4096);
  mpfr_init2(b, 4096);
  mpfr_init2(p, 4096);
  mpfr_init2(got, 4096);
  mpfr_init2(err, 4096);
  mpfr_set_zero(acc, 1);
  for (int i = 0; i < n; i++) {
    mpfr_set_d(a, x[i], MPFR_RNDN);
    mpfr_set_d(b, y[i], MPFR_RNDN);
    mpfr_mul(p, a, b, MPFR_RNDN);
    mpfr_add(acc, acc, p, MPFR_RNDN);
  }
  mpfr_set_d(got, value, MPFR_RNDN);
  mpfr_sub(err, got, acc, MPFR_RNDN);
  mpfr_abs(err, err, MPFR_RNDN);
  const double out = mpfr_get_d(err, MPFR_RNDU);
  mpfr_clears(acc, a, b, p, got, err, static_cast<mpfr_ptr>(nullptr));
  return out;
}

void fill(std::vector<double> &x, unsigned seed, double scale) {
  std::srand(seed);
  for (double &v : x) {
    v = scale * ((std::rand() % 20001) / 10000.0 - 1.0);
  }
}

void requireErr(double got, mpfr_t exact, double bound) {
  mpfr_t g, err;
  mpfr_init2(g, 256);
  mpfr_init2(err, 256);
  mpfr_set_d(g, got, MPFR_RNDN);
  mpfr_sub(err, g, exact, MPFR_RNDN);
  mpfr_abs(err, err, MPFR_RNDN);
  const double e = mpfr_get_d(err, MPFR_RNDU);
  mpfr_clears(g, err, static_cast<mpfr_ptr>(nullptr));
  REQUIRE(e <= bound);
}

void checkComplex(const std::vector<std::complex<double>> &a,
                  const std::vector<std::complex<double>> &b, seams::product::Mode mode) {
  const int n = static_cast<int>(a.size());
  const auto d = seams::product::complexDot(a.data(), b.data(), n, mode);
  REQUIRE(d.certified);
  mpfr_t re, im, nA, nB, t, u, p, cij;
  mpfr_init2(re, 4096);
  mpfr_init2(im, 4096);
  mpfr_init2(nA, 4096);
  mpfr_init2(nB, 4096);
  mpfr_init2(t, 4096);
  mpfr_init2(u, 4096);
  mpfr_init2(p, 4096);
  mpfr_init2(cij, 4096);
  mpfr_set_zero(re, 1);
  mpfr_set_zero(im, 1);
  mpfr_set_zero(nA, 1);
  mpfr_set_zero(nB, 1);
  for (int i = 0; i < n; i++) {
    const double ar = a[static_cast<std::size_t>(i)].real();
    const double ai = a[static_cast<std::size_t>(i)].imag();
    const double br = b[static_cast<std::size_t>(i)].real();
    const double bi = b[static_cast<std::size_t>(i)].imag();
    mpfr_set_d(t, ar, MPFR_RNDN);
    mpfr_set_d(u, br, MPFR_RNDN);
    mpfr_mul(p, t, u, MPFR_RNDN);
    mpfr_add(re, re, p, MPFR_RNDN);
    mpfr_set_d(t, ai, MPFR_RNDN);
    mpfr_set_d(u, bi, MPFR_RNDN);
    mpfr_mul(p, t, u, MPFR_RNDN);
    mpfr_add(re, re, p, MPFR_RNDN);
    mpfr_set_d(t, ai, MPFR_RNDN);
    mpfr_set_d(u, br, MPFR_RNDN);
    mpfr_mul(p, t, u, MPFR_RNDN);
    mpfr_add(im, im, p, MPFR_RNDN);
    mpfr_set_d(t, ar, MPFR_RNDN);
    mpfr_set_d(u, bi, MPFR_RNDN);
    mpfr_mul(p, t, u, MPFR_RNDN);
    mpfr_sub(im, im, p, MPFR_RNDN);
    mpfr_set_d(t, ar, MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nA, nA, p, MPFR_RNDN);
    mpfr_set_d(t, ai, MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nA, nA, p, MPFR_RNDN);
    mpfr_set_d(t, br, MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nB, nB, p, MPFR_RNDN);
    mpfr_set_d(t, bi, MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nB, nB, p, MPFR_RNDN);
  }
  requireErr(d.re, re, d.boundRe);
  requireErr(d.im, im, d.boundIm);
  requireErr(d.normA, nA, d.boundNormA);
  requireErr(d.normB, nB, d.boundNormB);
  const auto got = seams::product::bondCorrelation(a.data(), b.data(), n, mode);
  REQUIRE(got.certified);
  mpfr_mul(p, nA, nB, MPFR_RNDN);
  mpfr_sqrt(p, p, MPFR_RNDN);
  mpfr_div(cij, re, p, MPFR_RNDN);
  requireErr(got.value, cij, got.bound);
  mpfr_clears(re, im, nA, nB, t, u, p, cij, static_cast<mpfr_ptr>(nullptr));
}

} // namespace

TEST_CASE("Real Hermitian products retain the component of the certified calculation",
          "[ozaki][soap]") {
  using namespace seams::product;
  std::vector<std::complex<double>> a(65), b(65);
  for (std::size_t j = 0; j < a.size(); ++j) {
    const double x = static_cast<double>(j) + 0.25;
    a[j] = {std::sin(x), std::cos(x)};
    b[j] = {std::cos(2.0 * x), std::sin(3.0 * x)};
  }
  for (const auto m : {Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII}) {
    for (const int n : {0, 1, 7, 13, 32, 33, 65}) {
      CAPTURE(modeName(m), n);
      for (const auto *rhs : {a.data(), b.data()}) {
        const auto full = complexDot(a.data(), rhs, n, m);
        REQUIRE(hermitianRealValue(a.data(), rhs, n, m) == full.re);
      }
    }
  }
  for (const int n : {1, 7, 33, 65}) {
    const auto full = complexDot(a.data(), b.data(), n, Mode::Repro);
    REQUIRE(hermitianRealValue(a.data(), b.data(), n, Mode::Repro) == full.re);
  }
}

TEST_CASE("TwoProd matches the exact product at 4096 bits", "[ozaki]") {
  const double samples[][2] = {{1.25, -0.5}, {3.141592653589793, 2.718281828459045},
                               {1e-8, 1e-6}, {-1024.5, 7.0}};
  for (const auto &s : samples) {
    double hi = 0.0;
    double lo = 0.0;
    seams::product::twoProd(s[0], s[1], hi, lo);
    mpfr_t a, b, p, h, l, sum;
    mpfr_init2(a, 256);
    mpfr_init2(b, 256);
    mpfr_init2(p, 256);
    mpfr_init2(h, 256);
    mpfr_init2(l, 256);
    mpfr_init2(sum, 256);
    mpfr_set_d(a, s[0], MPFR_RNDN);
    mpfr_set_d(b, s[1], MPFR_RNDN);
    mpfr_mul(p, a, b, MPFR_RNDN);
    mpfr_set_d(h, hi, MPFR_RNDN);
    mpfr_set_d(l, lo, MPFR_RNDN);
    mpfr_add(sum, h, l, MPFR_RNDN);
    REQUIRE(mpfr_equal_p(sum, p));
    mpfr_clears(a, b, p, h, l, sum, static_cast<mpfr_ptr>(nullptr));
  }
}

TEST_CASE("certified dots stay inside their MPFR bounds", "[ozaki]") {
  std::vector<double> x(14);
  std::vector<double> y(14);
  fill(x, 11, 1.0);
  fill(y, 29, 1.0);
  for (auto mode : {seams::product::Mode::Dot2, seams::product::Mode::OzakiI,
                    seams::product::Mode::OzakiII}) {
    const auto d = seams::product::realDot(x.data(), y.data(), 14, mode);
    REQUIRE(d.certified);
    const double err = mpfrAbsErr(x.data(), y.data(), 14, d.value);
    REQUIRE(err <= d.bound);
  }
  std::vector<double> wide(8);
  std::vector<double> wideY(8);
  fill(wide, 3, 1.0);
  fill(wideY, 4, 1e-6);
  const auto wideDot =
      seams::product::realDot(wide.data(), wideY.data(), 8, seams::product::Mode::OzakiI);
  REQUIRE(wideDot.certified);
  REQUIRE(mpfrAbsErr(wide.data(), wideY.data(), 8, wideDot.value) <= wideDot.bound);
}

TEST_CASE("short Ozaki-I norms and cross products meet their MPFR bounds", "[ozaki]") {
  using namespace seams::product;
  for (int n : {1, 7, 14, 26, 50, 64, 65}) {
    CAPTURE(n);
    const auto size = static_cast<std::size_t>(n);
    std::vector<double> x(size), y(size), zero(size);
    fill(x, 77, 1.0);
    fill(y, 88, 1.0);
    for (std::size_t i = 0; i < size; ++i) {
      y[i] = std::ldexp(y[i], -15 * static_cast<int>(i % 4));
    }
    for (auto *rhs : {x.data(), y.data(), zero.data()}) {
      const auto result = realDot(x.data(), rhs, n, Mode::OzakiI);
      REQUIRE(result.certified);
      REQUIRE(mpfrAbsErr(x.data(), rhs, n, result.value) <= result.bound);
      REQUIRE(realDotValue(x.data(), rhs, n, Mode::OzakiI) == result.value);
    }
    const auto copy = x;
    const auto shared = realDot(x.data(), x.data(), n, Mode::OzakiI);
    const auto distinct = realDot(x.data(), copy.data(), n, Mode::OzakiI);
    REQUIRE(shared.value == distinct.value);
    REQUIRE(shared.work == distinct.work);
    REQUIRE(shared.bound == distinct.bound);
  }
}

TEST_CASE("pairwise sum does not depend on a left fold and is repeatable", "[ozaki]") {
  const double x[] = {1.0, 1.0, 1e20, -1e20};
  const double left = seams::product::leftSum(x, 4);
  const double pair = seams::product::pairwiseSum(x, 4);
  REQUIRE(pair == seams::product::pairwiseSum(x, 4));
  REQUIRE(pair != left);
  mpfr_t acc;
  mpfr_init2(acc, 256);
  mpfr_set_zero(acc, 1);
  for (double v : x) {
    mpfr_add_d(acc, acc, v, MPFR_RNDN);
  }
  const double exact = mpfr_get_d(acc, MPFR_RNDN);
  mpfr_clear(acc);
  REQUIRE(pair == Catch::Approx(exact));
  REQUIRE(std::fabs(pair - exact) <= seams::product::pairwiseBound(4, 2e20L + 2.0L));
}

TEST_CASE("bond correlation certificate holds for an l=3 pair", "[ozaki]") {
  std::vector<std::complex<double>> a(7);
  std::vector<std::complex<double>> b(7);
  std::srand(5);
  for (int i = 0; i < 7; i++) {
    a[static_cast<std::size_t>(i)] = {std::rand() / 1e5, std::rand() / 1e5};
    b[static_cast<std::size_t>(i)] = {std::rand() / 1e5, -std::rand() / 1e5};
  }
  const auto cij =
      seams::product::bondCorrelation(a.data(), b.data(), 7, seams::product::Mode::OzakiI);
  REQUIRE(cij.certified);
  std::vector<double> ar(7), ai(7), br(7), bi(7);
  for (int i = 0; i < 7; i++) {
    ar[static_cast<std::size_t>(i)] = a[static_cast<std::size_t>(i)].real();
    ai[static_cast<std::size_t>(i)] = a[static_cast<std::size_t>(i)].imag();
    br[static_cast<std::size_t>(i)] = b[static_cast<std::size_t>(i)].real();
    bi[static_cast<std::size_t>(i)] = b[static_cast<std::size_t>(i)].imag();
  }
  mpfr_t acc, t, u, p;
  mpfr_init2(acc, 4096);
  mpfr_init2(t, 4096);
  mpfr_init2(u, 4096);
  mpfr_init2(p, 4096);
  mpfr_set_zero(acc, 1);
  auto addDot = [&](const std::vector<double> &x, const std::vector<double> &y, int sign) {
    for (int i = 0; i < 7; i++) {
      mpfr_set_d(t, x[static_cast<std::size_t>(i)], MPFR_RNDN);
      mpfr_set_d(u, y[static_cast<std::size_t>(i)], MPFR_RNDN);
      mpfr_mul(p, t, u, MPFR_RNDN);
      if (sign < 0) {
        mpfr_neg(p, p, MPFR_RNDN);
      }
      mpfr_add(acc, acc, p, MPFR_RNDN);
    }
  };
  addDot(ar, br, 1);
  addDot(ai, bi, 1);
  mpfr_t nA, nB;
  mpfr_init2(nA, 4096);
  mpfr_init2(nB, 4096);
  mpfr_set_zero(nA, 1);
  mpfr_set_zero(nB, 1);
  for (int i = 0; i < 7; i++) {
    mpfr_set_d(t, ar[static_cast<std::size_t>(i)], MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nA, nA, p, MPFR_RNDN);
    mpfr_set_d(t, ai[static_cast<std::size_t>(i)], MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nA, nA, p, MPFR_RNDN);
    mpfr_set_d(t, br[static_cast<std::size_t>(i)], MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nB, nB, p, MPFR_RNDN);
    mpfr_set_d(t, bi[static_cast<std::size_t>(i)], MPFR_RNDN);
    mpfr_sqr(p, t, MPFR_RNDN);
    mpfr_add(nB, nB, p, MPFR_RNDN);
  }
  mpfr_mul(p, nA, nB, MPFR_RNDN);
  mpfr_sqrt(p, p, MPFR_RNDN);
  mpfr_div(acc, acc, p, MPFR_RNDN);
  mpfr_t got, err;
  mpfr_init2(got, 4096);
  mpfr_init2(err, 4096);
  mpfr_set_d(got, cij.value, MPFR_RNDN);
  mpfr_sub(err, got, acc, MPFR_RNDN);
  mpfr_abs(err, err, MPFR_RNDN);
  const double e = mpfr_get_d(err, MPFR_RNDU);
  REQUIRE(e <= cij.bound);
  mpfr_clears(acc, t, u, p, nA, nB, got, err, static_cast<mpfr_ptr>(nullptr));
}

TEST_CASE("rgsafemath is always available and contraction stays off", "[ozaki]") {
  REQUIRE(seams::product::rgsafemathAvailable());
  REQUIRE(seams::product::reproDotAvailable());
  REQUIRE(seams::product::verifyNoFpContraction());
  REQUIRE(std::string(seams::product::reductionName(seams::product::Reduction::Repro)) == "repro");
}

TEST_CASE("repro sum is bit-identical across permutations", "[ozaki]") {
  const double base[] = {1e16, 1.0, -1e16, 1e-8, -1.0, 0.5, 1e-16, 3.0, -2.5, 4.0};
  const int perms[10][10] = {
      {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, {9, 8, 7, 6, 5, 4, 3, 2, 1, 0},
      {2, 0, 3, 1, 5, 4, 8, 7, 9, 6}, {3, 2, 1, 0, 7, 6, 5, 4, 9, 8},
      {1, 3, 5, 7, 9, 0, 2, 4, 6, 8}, {8, 6, 4, 2, 0, 9, 7, 5, 3, 1},
      {4, 5, 6, 7, 0, 1, 2, 3, 8, 9}, {9, 0, 8, 1, 7, 2, 6, 3, 5, 4},
      {5, 4, 3, 2, 1, 0, 9, 8, 7, 6}, {2, 3, 0, 1, 6, 7, 4, 5, 9, 8},
  };
  const double ref = seams::product::reproSum(base, 10);
  REQUIRE(seams::product::reduce(base, 10, seams::product::Reduction::Repro) == ref);
  for (const auto &perm : perms) {
    double shuffled[10];
    for (int i = 0; i < 10; i++) {
      shuffled[i] = base[perm[i]];
    }
    REQUIRE(seams::product::reproSum(shuffled, 10) == ref);
  }
}

TEST_CASE("complex dots and bond correlations stay inside MPFR bounds", "[ozaki]") {
  const double scales[] = {1.0, 1e-8, 1e8};
  const seams::product::Mode modes[] = {seams::product::Mode::Dot2, seams::product::Mode::OzakiII};
  for (double scale : scales) {
    std::vector<std::complex<double>> a(7);
    std::vector<std::complex<double>> b(7);
    for (int i = 0; i < 7; i++) {
      a[static_cast<std::size_t>(i)] = {scale * 0.2 * (i - 3), scale * -0.1 * (i + 1)};
      b[static_cast<std::size_t>(i)] = {scale * 0.05 * (i + 1), scale * 0.03 * (3 - i)};
    }
    for (auto mode : modes) {
      checkComplex(a, b, mode);
    }
  }
}

TEST_CASE("Ozaki-II resolves the sign after large terms cancel", "[ozaki]") {
  using namespace seams::product;
  constexpr auto selected = Mode::OzakiII;
  for (const int exponent : {40, 60, 100, 300, 600, 1000}) {
    for (const double sign : {-1.0, 1.0}) {
      CAPTURE(exponent, sign);
      const double w = std::ldexp(1.0, exponent);
      const double x[] = {w, -w, sign, 2 * sign};
      const double y[] = {1, 1, 1, 1};
      const auto d = realDot(x, y, 4, selected);
      REQUIRE(d.certified);
      REQUIRE(d.value == 3 * sign);
      REQUIRE(d.bound < std::abs(d.value));
      REQUIRE(mpfrAbsErr(x, y, 4, d.value) <= d.bound);
      REQUIRE(realDotValue(x, y, 4, selected) == d.value);
      const std::complex<double> a[] = {{w, -w}, {sign, 2 * sign}};
      const std::complex<double> b[] = {{1, 1}, {1, 1}};
      const auto full = complexDot(a, b, 2, selected);
      REQUIRE(full.re == d.value);
      REQUIRE(hermitianRealValue(a, b, 2, selected) == full.re);
      REQUIRE(complexDot(a, b, 2, Mode::Repro).re == d.value);
    }
  }
}

TEST_CASE("the bond correlation and its error bound survive independent rescaling",
          "[ozaki]") {
  using namespace seams::product;
  mpfr_t reference;
  mpfr_init2(reference, 4096);
  mpfr_set_d(reference, 0.5, MPFR_RNDN);
  mpfr_sqrt(reference, reference, MPFR_RNDN);
  for (auto mode : {Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII, Mode::Repro}) {
    for (int exponent : {-1074, -850, -430, -300, 0, 300, 430, 850, 1023}) {
      for (int other : {exponent, 0, -exponent / 2}) {
        CAPTURE(modeName(mode), exponent, other);
        const double x = std::ldexp(1.0, exponent), y = std::ldexp(1.0, other);
        const std::complex<double> a[] = {{x, 0}}, b[] = {{y, y}};
        const auto result = bondCorrelation(a, b, 1, mode);
        requireErr(result.value, reference, std::numeric_limits<double>::epsilon());
        if (mode != Mode::Fp64) {
          REQUIRE(result.certified);
          requireErr(result.value, reference, result.bound);
        }
      }
    }
  }
  mpfr_clear(reference);
}

TEST_CASE("finite means preserve the selected reduction and ignore missing values", "[ozaki]") {
  using namespace seams::product;
  const double missing[] = {std::numeric_limits<double>::quiet_NaN(),
                            std::numeric_limits<double>::infinity(), 1.0, 4.0, 7.0};
  for (auto r : {Reduction::Left, Reduction::Pairwise, Reduction::Neumaier, Reduction::Repro}) {
    REQUIRE(meanOfFinite(missing, 5, r) == 4.0);
    REQUIRE(meanOfFinite(missing + 2, 3, r) == 4.0);
    REQUIRE(std::isnan(meanOfFinite(missing, 2, r)));
    REQUIRE(std::isnan(meanOfFinite(nullptr, 0, r)));
  }
}

TEST_CASE("a compensated mean keeps the low term through the division", "[ozaki]") {
  using namespace seams::product;
  const double row[] = {std::numeric_limits<double>::quiet_NaN(), 1.0, 0x1p-53, 0.0};
  constexpr double exact = 0x1.5555555555556p-2;
  REQUIRE(meanOfFinite(row + 1, 3, Reduction::Neumaier) == exact);
  REQUIRE(meanOfFinite(row, 4, Reduction::Neumaier) == exact);
  for (auto r : {Reduction::Left, Reduction::Pairwise, Reduction::Repro}) {
    REQUIRE(meanOfFinite(row, 4, r) == 1.0 / 3.0);
  }
}

TEST_CASE("a running group keeps its population and the low term of its mean", "[ozaki]") {
  seams::rows::RunningMean group;
  REQUIRE(group.size() == 0);
  REQUIRE(group.value() == 0.0);
  group.add(1.0);
  group.add(0x1p-53);
  group.add(0.0);
  REQUIRE(group.size() == 3);
  REQUIRE(group.value() == 0x1.5555555555556p-2);
  group.add(-1.0);
  REQUIRE(group.size() == 4);
  REQUIRE(group.value() == 0x1p-55);
}

TEST_CASE("a finite compensated mean can have an overflowing sum", "[ozaki]") {
  using namespace seams::product;
  const double edge = std::numeric_limits<double>::max();
  const double row[] = {edge, edge, -edge, -edge, 1.0};
  REQUIRE(meanOfFinite(row, 2, Reduction::Neumaier) == edge);
  REQUIRE(meanOfFinite(row, 5, Reduction::Neumaier) == 0.2);
}

TEST_CASE("compensated products recover finite results across the exponent range", "[ozaki]") {
  using namespace seams::product;
  constexpr auto mode = Mode::Dot2;
  constexpr double largest = std::numeric_limits<double>::max();
  constexpr double least = std::numeric_limits<double>::denorm_min();
  for (int n : {3, 14, 32, 33, 97}) {
    CAPTURE(n);
    std::vector<double> a(static_cast<std::size_t>(n)), b(a.size());
    a[0] = a[1] = largest;
    a[2] = 1.0;
    b[0] = 2.0;
    b[1] = -2.0;
    b[2] = 1.0;
    const auto cancelled = realDot(a.data(), b.data(), n, mode);
    REQUIRE(cancelled.certified);
    REQUIRE(cancelled.value == 1.0);
    REQUIRE(realDotValue(a.data(), b.data(), n, mode) == cancelled.value);
    a[0] = a[1] = 0x1p-1022;
    b[0] = b[1] = 0x1p-53;
    b[2] = 0.0;
    const auto small = realDot(a.data(), b.data(), n, mode);
    REQUIRE(small.certified);
    REQUIRE(small.value == least);
    REQUIRE(realDotValue(a.data(), b.data(), n, mode) == least);
  }
  using Z = std::complex<double>;
  const Z x[] = {{largest, largest}, {1, 0}}, y[] = {{2, -2}, {1, 0}};
  REQUIRE(complexDot(x, y, 2, mode).re == 1.0);
  REQUIRE(hermitianRealValue(x, y, 2, mode) == 1.0);
  const Z u[] = {{0x1p-1022, 0x1p-1022}}, v[] = {{0x1p-53, 0x1p-53}};
  const auto small = complexDot(u, v, 1, mode);
  REQUIRE(small.certified);
  REQUIRE(small.re == least);
  REQUIRE(hermitianRealValue(u, v, 1, mode) == small.re);
}

TEST_CASE("repro dots round the full product exponent range once", "[ozaki]") {
  using namespace seams::product;
  constexpr auto selected = Mode::Repro;
  REQUIRE(std::string(modeName(selected)) == "repro");
  const double largest = std::numeric_limits<double>::max();
  const double x[] = {largest, largest, 1.0};
  const double y[] = {2.0, -2.0, 3.0};
  const auto d = realDot(x, y, 3, selected);
  REQUIRE(d.certified);
  REQUIRE(std::string(d.backend) == "rgsafemath-repro");
  REQUIRE(d.value == 3.0);
  REQUIRE(mpfrAbsErr(x, y, 3, d.value) <= d.bound);
  const double tiny[] = {0x1p-1022, 0x1p-1022};
  const double half[] = {0x1p-53, 0x1p-53};
  REQUIRE(realDotValue(tiny, half, 2, selected) == std::numeric_limits<double>::denorm_min());
  const auto rounded = realDot(tiny, half, 1, selected);
  REQUIRE(rounded.value == 0.0);
  REQUIRE(rounded.bound == std::numeric_limits<double>::denorm_min());
  const std::vector<std::complex<double>> a = {{1e20, -1e20}, {1.0, 2.0}};
  const std::vector<std::complex<double>> b = {{1.0, 1.0}, {1.0, 1.0}};
  REQUIRE(complexDot(a.data(), b.data(), 2, selected).re == 3.0);
  checkComplex(a, b, selected);
}
