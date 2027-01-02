#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <centred.hpp>
#include <citations_registry.hpp>
#include <cpu_features.hpp>
#include <ozaki.hpp>
#include <region_errors.hpp>
#include <rgsafemath.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

#if defined(__x86_64__)
#include <immintrin.h>
#endif
#if defined(__x86_64__) && defined(__linux__)
#include <sys/syscall.h>
#include <unistd.h>
#endif

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

double seams::rows::RunningMean::value() const {
  return mean(sum_, static_cast<std::size_t>(count_));
}

namespace seams::product {
namespace {

// __int128 is a GCC/Clang extension; the typedef keeps -pedantic quiet.
__extension__ typedef __int128 i128;

// clang-cl lowers a 128-bit / or % to __udivti3 and __umodti3. Those live
// in compiler-rt, which lld-link does not pull into a DLL. Shifts and
// subtracts stay in the instruction stream, so the Windows wheel links.
struct DivMod128 {
  __uint128_t quot;
  __uint128_t rem;
};

int topBit128(__uint128_t value) {
  if (value == 0) {
    return -1;
  }
  const uint64_t hi = static_cast<uint64_t>(value >> 64);
  if (hi != 0) {
    return 127 - __builtin_clzll(hi);
  }
  return 63 - __builtin_clzll(static_cast<uint64_t>(value));
}

DivMod128 divmod128(__uint128_t n, __uint128_t d) {
  if (d == 0) {
    return {~__uint128_t{0}, n};
  }
  if (n < d) {
    return {0, n};
  }
  const int shift = topBit128(n) - topBit128(d);
  __uint128_t quot = 0;
  __uint128_t rem = n;
  __uint128_t probe = d << shift;
  for (int i = shift; i >= 0; --i) {
    if (rem >= probe) {
      rem -= probe;
      quot |= __uint128_t{1} << i;
    }
    probe >>= 1;
  }
  return {quot, rem};
}

__uint128_t udiv128(__uint128_t n, __uint128_t d) { return divmod128(n, d).quot; }

__uint128_t umod128(__uint128_t n, __uint128_t d) { return divmod128(n, d).rem; }

std::atomic<int> gMode{-1};
std::atomic<int> gReduction{-1};

int fromEnvMode() {
  const char *env = std::getenv("SEAMS_PRODUCT");
  if (env == nullptr) {
    return static_cast<int>(Mode::Fp64);
  }
  if (std::strcmp(env, "dot2") == 0) {
    return static_cast<int>(Mode::Dot2);
  }
  if (std::strcmp(env, "repro") == 0) {
    if (!reproDotAvailable()) {
      throw std::invalid_argument("SEAMS_PRODUCT=repro requires rgsafemath >= 0.7.0");
    }
    return static_cast<int>(Mode::Repro);
  }
  if (std::strcmp(env, "ozaki1") == 0 || std::strcmp(env, "ozaki-i") == 0) {
    return static_cast<int>(Mode::OzakiI);
  }
  if (std::strcmp(env, "ozaki2") == 0 || std::strcmp(env, "ozaki-ii") == 0) {
    return static_cast<int>(Mode::OzakiII);
  }
  return static_cast<int>(Mode::Fp64);
}

int fromEnvReduction() {
  const char *env = std::getenv("SEAMS_SUM");
  if (env == nullptr) {
    return static_cast<int>(Reduction::Left);
  }
  if (std::strcmp(env, "pairwise") == 0) {
    return static_cast<int>(Reduction::Pairwise);
  }
  if (std::strcmp(env, "neumaier") == 0) {
    return static_cast<int>(Reduction::Neumaier);
  }
  if (std::strcmp(env, "repro") == 0) {
    return static_cast<int>(Reduction::Repro);
  }
  return static_cast<int>(Reduction::Left);
}

double upward(long double x) {
  if (!(x > 0)) {
    return 0.0;
  }
  if (x > static_cast<long double>(std::numeric_limits<double>::max())) {
    return std::numeric_limits<double>::infinity();
  }
  const double d = static_cast<double>(x);
  return std::nextafter(d, std::numeric_limits<double>::infinity());
}

void citeRgsafemath(seams::cite::CiteKey methodKey) noexcept {
  static std::atomic<uint32_t> seen{0};
  const uint32_t bit = 1u << static_cast<uint32_t>(methodKey);
  if ((seen.load(std::memory_order_relaxed) & bit) == 0u) {
    seen.fetch_or(bit, std::memory_order_relaxed);
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
    seams::cite::please_cite(methodKey);
  }
}

// Certified outward-rounded Ogita-Rump-Oishi (2005) Prop. 5.5 error bound
// for Dot2 of length n:
//   |fl(x.y) - x.y| <= (u * |val| + gamma_{2n}^2 * sum |x_i y_i|) / (1 - u)
// plus subnormal underflow slack when |x_i y_i| < 2^-969.
struct Dot2Bound {
  static constexpr long double u = 0x1p-53L;
  long double gammaSq;
  long double inflation;

  explicit Dot2Bound(int n) {
    // The number of terms is a positive int, so 2 n u < 2^-20.
    const long double twice = 2.0L * static_cast<long double>(n) * u;
    const long double gamma = twice / (1.0L - twice);
    gammaSq = gamma * gamma;
    inflation = 1.0L + 2.0L * twice;
  }

  double operator()(double value, double absSum, int underflows) const {
    if (!(absSum > 0.0) && underflows == 0) {
      return 0.0;
    }
    const long double absUpper = static_cast<long double>(absSum) * inflation;
    const long double error =
        (u * std::fabs(static_cast<long double>(value)) + gammaSq * absUpper) / (1.0L - u) +
        static_cast<long double>(underflows) * 0x1p-1074L;
    return upward(error * (1.0L + 16.0L * std::numeric_limits<long double>::epsilon()));
  }
};

int ceilLog2(int n) {
  if (n <= 1) {
    return 0;
  }
  int l = 0;
  int v = 1;
  while (v < n && l < 30) {
    v <<= 1;
    ++l;
  }
  return l;
}

bool finitePair(double a, double b) {
  return std::isfinite(a) && std::isfinite(b);
}

#if defined(__x86_64__) && defined(__linux__)
#ifndef ARCH_REQ_XCOMP_PERM
#define ARCH_REQ_XCOMP_PERM 0x1023
#endif
#ifndef XFEATURE_XTILEDATA
#define XFEATURE_XTILEDATA 18
#endif

bool requestAmx() {
  const long rc = syscall(SYS_arch_prctl, ARCH_REQ_XCOMP_PERM, XFEATURE_XTILEDATA);
  return rc == 0;
}
#endif

struct CrtTable {
  int s = 0;
  uint32_t m[16] = {};
  __uint128_t modulus = 0;
  __uint128_t weight[16] = {};
  int sumBits = 0;
};

CrtTable makeCrt() {
  // Largest pairwise-coprime moduli in 2..256, the INT8 set of Ozaki,
  // Uchino and Imamura, Int. J. High Perform. Comput. Appl., 2026,
  // doi:10.1177/10943420261467787, equation (19). The product is
  // kept inside a signed 128-bit CRT accumulator.
  static const uint32_t cand[] = {256, 255, 253, 251, 247, 239, 233, 229,
                                  227, 223, 217, 211, 199, 197, 193, 191};
  CrtTable t;
  t.modulus = 1;
  for (uint32_t m : cand) {
    if (t.modulus > udiv128(~__uint128_t{0}, m)) {
      break;
    }
    const __uint128_t next = t.modulus * m;
    // c * weight must fit in signed int128, |c| <= m/2, weight < modulus.
    if (next > (__uint128_t{1} << 110)) {
      break;
    }
    t.m[t.s] = m;
    t.modulus = next;
    ++t.s;
  }
  auto inv = [](int64_t a, int64_t mod) {
    int64_t t0 = 0;
    int64_t t1 = 1;
    int64_t r0 = mod;
    int64_t r1 = a % mod;
    while (r1 != 0) {
      const int64_t q = r0 / r1;
      const int64_t r = r0 - q * r1;
      const int64_t nt = t0 - q * t1;
      r0 = r1;
      r1 = r;
      t0 = t1;
      t1 = nt;
    }
    if (t0 < 0) {
      t0 += mod;
    }
    return t0;
  };
  for (int i = 0; i < t.s; i++) {
    const __uint128_t Mi = udiv128(t.modulus, t.m[i]);
    const int64_t yi = inv(static_cast<int64_t>(umod128(Mi, t.m[i])), t.m[i]);
    t.weight[i] = Mi * static_cast<__uint128_t>(yi);
  }
  __uint128_t lim = (t.modulus >> 1) - 1;
  int bits = 0;
  while (bits < 120 && (__uint128_t{1} << bits) <= lim) {
    ++bits;
  }
  t.sumBits = bits - 1;
  return t;
}

const CrtTable &crt() {
  static const CrtTable table = makeCrt();
  return table;
}

int symMod(int32_t a, int32_t m) {
  int32_t r = a % m;
  if (r < 0) {
    r += m;
  }
  if (r >= (m + 1) / 2) {
    r -= m;
  }
  return r;
}

i128 remCentered(i128 s, __uint128_t M) {
  const __uint128_t half = M >> 1;
  __uint128_t u;
  if (s >= 0) {
    u = umod128(static_cast<__uint128_t>(s), M);
  } else {
    const __uint128_t neg = umod128(static_cast<__uint128_t>(-s), M);
    u = neg == 0 ? 0 : M - neg;
  }
  if (u > half) {
    return static_cast<i128>(u - M);
  }
  return static_cast<i128>(u);
}

double roundI128(i128 v, int extraExp) {
  if (v == 0) {
    return 0.0;
  }
  const bool neg = v < 0;
  __uint128_t u = neg ? static_cast<__uint128_t>(-v) : static_cast<__uint128_t>(v);
  int bits = 0;
  __uint128_t probe = u;
  while (probe > 0) {
    probe >>= 1;
    ++bits;
  }
  int shift = bits - 53;
  __uint128_t mant;
  if (shift <= 0) {
    mant = u;
  } else {
    const __uint128_t half = __uint128_t{1} << (shift - 1);
    const __uint128_t rem = u & ((__uint128_t{1} << shift) - 1);
    mant = u >> shift;
    if (rem > half || (rem == half && (mant & 1))) {
      ++mant;
    }
    if (mant == (__uint128_t{1} << 53)) {
      mant >>= 1;
      ++shift;
    }
    extraExp += shift;
  }
  const double d =
      rgsafemath::ldexp_inline(static_cast<double>(static_cast<uint64_t>(mant)), extraExp);
  return neg ? -d : d;
}

int ufpExpOfRecip(double a) {
  const int ea = rgsafemath::frexp_exponent_inline(a) - 1;
  const double p2 = rgsafemath::ldexp_inline(1.0, ea);
  if (std::fabs(a) == p2) {
    return -ea;
  }
  return -ea - 1;
}

int sliceWidthFor(int n) {
  const int lg = ceilLog2(std::max(n, 1));
  int w = (53 - lg) / 2;
  if (w > 26) {
    w = 26;
  }
  if (w < 8) {
    w = 8;
  }
  return w;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
double exactIntegerDot(
    const double *cx, const double *cy, int n) {
  double acc = 0.0;
  for (int i = 0; i < n; i++) {
    const double p = cx[i] * cy[i];
    acc = acc + p;
  }
  return acc;
}

struct Slice {
  std::vector<double> coeff;
  int unitExp = 0;
};

bool takeSlice(const std::vector<double> &x, int w, Slice &s, std::vector<double> &rem) {
  double amax = 0.0;
  for (double v : x) {
    amax = std::max(amax, std::fabs(v));
  }
  const int n = static_cast<int>(x.size());
  s.coeff.assign(static_cast<std::size_t>(n), 0.0);
  rem.assign(static_cast<std::size_t>(n), 0.0);
  if (!(amax > 0.0) || !std::isfinite(amax)) {
    return false;
  }
  const int e = rgsafemath::frexp_exponent_inline(amax) - 1;
  s.unitExp = e - (w - 1);
  bool any = false;
  for (int i = 0; i < n; i++) {
    const double v = x[static_cast<std::size_t>(i)];
    if (v == 0.0 || !std::isfinite(v)) {
      rem[static_cast<std::size_t>(i)] = v;
      continue;
    }
    if (rgsafemath::frexp_exponent_inline(std::fabs(v)) - 1 < s.unitExp) {
      rem[static_cast<std::size_t>(i)] = v;
      continue;
    }
    const double q = rgsafemath::ldexp_inline(v, -s.unitExp);
    const double qi = rgsafemath::trunc_inline(q);
    s.coeff[static_cast<std::size_t>(i)] = qi;
    const double sliced = rgsafemath::ldexp_inline(qi, s.unitExp);
    rem[static_cast<std::size_t>(i)] = v - sliced;
    if (qi != 0.0) {
      any = true;
    }
  }
  return any;
}

RealDot dotFp64(const double *x, const double *y, int n) {
  double acc = 0.0;
  long double absSum = 0.0;
  for (int i = 0; i < n; i++) {
    const double p = x[i] * y[i];
    acc += p;
    absSum += std::fabs(static_cast<long double>(p));
  }
  RealDot out;
  out.value = acc;
  out.bound = pairwiseBound(std::max(n, 1), absSum);
  out.certified = false;
  out.work = n;
  out.backend = "fp64";
  return out;
}

void prepareRepro() {
  if (!reproDotAvailable()) {
    throw std::invalid_argument("SEAMS_PRODUCT=repro requires rgsafemath >= 0.7.0");
  }
  citeRgsafemath(seams::cite::CiteKey::DemmelNguyen2015);
}

// One nearest-even rounding of the exact sum of products. A whole
// subnormal spacing also covers a nonzero result rounded to zero.
double reproBound(double value) {
  if (!std::isfinite(value)) {
    return std::numeric_limits<double>::infinity();
  }
  return std::max(std::numeric_limits<double>::denorm_min(), std::fabs(value) * 0x1p-53);
}

RealDot reproComponent(const double *x, const double *y, int n) {
  const double value = rgsafemath_repro_dot(x, y, static_cast<std::size_t>(n));
  return {value, reproBound(value), std::isfinite(value), n, "rgsafemath-repro"};
}

RealDot dotRepro(const double *x, const double *y, int n) {
  prepareRepro();
  return reproComponent(x, y, n);
}

// Below this magnitude the error of an individual product can be
// smaller than the subnormal spacing.
constexpr double kTinyProduct = 0x1p-969;

struct Dot2Magnitude {
  double total = 0.0;
  int tiny = 0;

  void observe(double x, double y, double product) {
    const double magnitude = std::fabs(product);
    total += magnitude;
    if (magnitude < kTinyProduct && x != 0.0 && y != 0.0) {
      ++tiny;
    }
  }

  void add(rgsafemath::Sum2 &sum, double x, double y) {
    const auto product = rgsafemath::two_prod_fma_inline(x, y);
    sum.merge(rgsafemath::Sum2(product.hi, product.lo));
    observe(x, y, product.hi);
  }

  bool needsExact(double value) const {
    return !std::isfinite(total) || !std::isfinite(value) ||
           (tiny && std::fabs(value) < kTinyProduct);
  }
};

// A value-only call has no absolute sum. Inspect the factors only for
// tiny answers, where a product rounded to zero can change the result.
double checkedDot2(double value, const double *x, const double *y, int n) {
  if (!std::isfinite(value)) {
    return dotRepro(x, y, n).value;
  }
  if (std::fabs(value) < kTinyProduct) {
    for (int i = 0; i < n; ++i) {
      if (x[i] != 0.0 && y[i] != 0.0 && std::fabs(x[i] * y[i]) < kTinyProduct) {
        return dotRepro(x, y, n).value;
      }
    }
  }
  return value;
}

RealDot dotPairwiseProducts(const double *x, const double *y, int n) {
  citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
  Dot2Magnitude magnitude;
  double value;
  if (n <= 32) {
    rgsafemath::Sum2 sum;
    for (int i = 0; i < n; ++i) {
      magnitude.add(sum, x[i], y[i]);
    }
    value = sum.value();
  } else {
    value = rgsafemath_dot2(x, y, static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      magnitude.observe(x[i], y[i], x[i] * y[i]);
    }
  }
  if (magnitude.needsExact(value)) {
    return dotRepro(x, y, n);
  }
  const double bound = Dot2Bound(n)(value, magnitude.total, magnitude.tiny);
  return {value, bound, true, 2 * n, "rgsafemath-dot2"};
}

// Short harmonic rows usually need three or four slices. Keep the integer
// coefficients on the stack and share the two operands of a squared norm.
// Wider exponent ranges use the general splitter below.
constexpr int kShortComponents = 256;

struct ShortSlices {
  static constexpr int capacity = 6;
  double coeff[capacity][kShortComponents];
  int exponent[capacity];
  int count = 0;

  bool split(const double *x, int n, int width) {
    double residual[kShortComponents];
    double peak = 0.0;
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(x[i])) return false;
      peak = std::max(peak, std::fabs(x[i]));
    }
    while (peak > 0.0) {
      if (count == capacity) return false;
      const int e = rgsafemath::frexp_exponent_inline(peak) - 1 - (width - 1);
      // The scale, inverse scale and every integer dot rescaled by two
      // such powers of two must stay in the normal binary64 range.
      if (e < -480 || e > 480) return false;
      const double unit = rgsafemath::ldexp_inline(1.0, e);
      const double scale = rgsafemath::ldexp_inline(1.0, -e);
      exponent[count] = e;
      double *dst = coeff[count++];
      peak = 0.0;
      for (int i = 0; i < n; ++i) {
        const double v = x[i];
        // width <= 26 keeps the truncating conversion within int32_t.
        const double q = std::fabs(v) < unit ? 0.0 : static_cast<std::int32_t>(v * scale);
        dst[i] = q;
        residual[i] = v - q * unit;
        peak = std::max(peak, std::fabs(residual[i]));
      }
      x = residual;
    }
    return true;
  }
};

bool shortOzakiI(const double *x, const double *y, int n, int width, RealDot &out) {
  ShortSlices a, other;
  if (!a.split(x, n, width) || (x != y && !other.split(y, n, width))) return false;
  const auto &b = x == y ? a : other;
  double terms[ShortSlices::capacity * ShortSlices::capacity];
  int size = 0;
  long double absSum = 0.0;
  for (int i = 0; i < a.count; ++i) {
    for (int j = 0; j < b.count; ++j) {
      // Preserve the full row-major reduction tree, including both copies
      // of each cross term in a squared norm.
      const double piece =
          x == y && j < i ? terms[j * b.count + i]
                          : rgsafemath::ldexp_inline(exactIntegerDot(a.coeff[i], b.coeff[j], n),
                                                     a.exponent[i] + b.exponent[j]);
      terms[size++] = piece;
      absSum += std::fabs(static_cast<long double>(piece));
    }
  }
  out = {pairwiseSum(terms, size), pairwiseBound(size, absSum), true, size, "ozaki-i"};
  return std::isfinite(out.value);
}

RealDot dotOzakiI(const double *x, const double *y, int n) {
  if (n <= 0) {
    return RealDot{0.0, 0.0, true, 0, "ozaki-i"};
  }
  const int w = sliceWidthFor(n);
  const int lg = ceilLog2(n);
  const bool widthOk = (2 * w + lg) <= 53;
  RealDot shortResult;
  if (n <= kShortComponents && widthOk && shortOzakiI(x, y, n, w, shortResult)) {
    return shortResult;
  }
  std::vector<double> rx(x, x + n);
  std::vector<double> ry(y, y + n);
  std::vector<Slice> sx;
  std::vector<Slice> sy;
  for (int guard = 0; guard < 128; ++guard) {
    Slice s;
    std::vector<double> rem;
    if (!takeSlice(rx, w, s, rem)) {
      break;
    }
    sx.push_back(std::move(s));
    rx.swap(rem);
  }
  for (int guard = 0; guard < 128; ++guard) {
    Slice s;
    std::vector<double> rem;
    if (!takeSlice(ry, w, s, rem)) {
      break;
    }
    sy.push_back(std::move(s));
    ry.swap(rem);
  }
  bool exactSplit = widthOk;
  for (double v : rx) {
    if (v != 0.0) {
      exactSplit = false;
    }
  }
  for (double v : ry) {
    if (v != 0.0) {
      exactSplit = false;
    }
  }
  std::vector<double> terms;
  terms.reserve(sx.size() * sy.size());
  long double absSum = 0.0;
  for (const Slice &a : sx) {
    for (const Slice &b : sy) {
      const double idot = exactIntegerDot(a.coeff.data(), b.coeff.data(), n);
      const double piece = rgsafemath::ldexp_inline(idot, a.unitExp + b.unitExp);
      terms.push_back(piece);
      absSum += std::fabs(static_cast<long double>(piece));
      if (!std::isfinite(piece)) {
        exactSplit = false;
      }
    }
  }
  RealDot out;
  out.value = pairwiseSum(terms.data(), static_cast<int>(terms.size()));
  out.bound = pairwiseBound(static_cast<int>(terms.size()), absSum);
  out.certified = exactSplit && std::isfinite(out.value);
  out.work = static_cast<int>(terms.size());
  out.backend = "ozaki-i";
  if (!out.certified) {
    const RealDot fallback = dotPairwiseProducts(x, y, n);
    out = fallback;
    out.backend = "ozaki-i-dot2";
  }
  return out;
}

bool truncScaled(const double *x, int n, int kBits, std::vector<int64_t> &out,
                 int &exp) {
  out.assign(static_cast<std::size_t>(n), 0);
  double amax = 0.0;
  for (int i = 0; i < n; i++) {
    if (!std::isfinite(x[i])) {
      return false;
    }
    amax = std::max(amax, std::fabs(x[i]));
  }
  if (amax == 0.0) {
    exp = 0;
    return true;
  }
  const int ue = ufpExpOfRecip(amax);
  exp = (kBits - 1) + ue;
  const double limit = rgsafemath::ldexp_inline(1.0, kBits);
  for (int i = 0; i < n; i++) {
    const double scaled = rgsafemath::ldexp_inline(x[i], exp);
    if (!std::isfinite(scaled) || std::fabs(scaled) >= limit) {
      return false;
    }
    out[static_cast<std::size_t>(i)] = static_cast<int64_t>(rgsafemath::trunc_inline(scaled));
  }
  return true;
}

RealDot dotOzakiII(const double *x, const double *y, int n) {
  citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
  double value = 0.0, bound = 0.0;
  const int32_t rc =
      rgsafemath_ozaki2_dot(x, y, static_cast<std::size_t>(n), &value, &bound);
  // When the interval reaches zero, the scaled integers may have lost
  // the sign. Accumulate the original products with one final rounding.
  if (rc != RGSAFEMATH_OK || !std::isfinite(bound) ||
      (bound > 0.0 && bound >= std::abs(value))) {
    return dotRepro(x, y, n);
  }
  return {value, bound, std::isfinite(value), 6, "rgsafemath-ozaki-ii"};
}

#if defined(__x86_64__)
// The vector locals live in a separate function. Clang's OpenMP outline does
// not inherit a target attribute, so those locals cannot sit in the parallel
// loop itself. noinline stops the body being copied back into that outline.
__attribute__((noinline, target("avx512f,avx512vnni"))) void int8VnniRow(
    int n, int kp, int np, const uint8_t *auRow, const int8_t *bp,
    const int32_t *colSum, int *cRow) {
  std::vector<int32_t> row(static_cast<std::size_t>(np), 0);
  for (int j0 = 0; j0 < n; j0 += 16) {
    __m512i acc = _mm512_setzero_si512();
    for (int t = 0; t < kp; t += 4) {
      uint32_t a4 = 0;
      std::memcpy(&a4, auRow + t, 4);
      const __m512i va = _mm512_set1_epi32(static_cast<int>(a4));
      alignas(64) int8_t packed[64];
      for (int lane = 0; lane < 4; lane++) {
        for (int c = 0; c < 16; c++) {
          const int j = j0 + c;
          int8_t b = 0;
          if (j < np && t + lane < kp) {
            b = bp[static_cast<std::size_t>(t + lane) * static_cast<std::size_t>(np) +
                   static_cast<std::size_t>(j)];
          }
          packed[c * 4 + lane] = b;
        }
      }
      const __m512i vb = _mm512_load_si512(packed);
      acc = _mm512_dpbusd_epi32(acc, va, vb);
    }
    alignas(64) int32_t tmp[16];
    _mm512_store_si512(tmp, acc);
    for (int c = 0; c < 16 && j0 + c < n; c++) {
      const int j = j0 + c;
      const int32_t corrected = tmp[c] - 128 * colSum[static_cast<std::size_t>(j)];
      row[static_cast<std::size_t>(j)] = corrected;
    }
  }
  for (int j = 0; j < n; j++) {
    cRow[j] += row[static_cast<std::size_t>(j)];
  }
}

bool int8GemmVnni(int m, int n, int k, const signed char *A, int lda,
                  const signed char *B, int ldb, int *C, int ldc) {
  if (!vnniAvailable()) {
    return false;
  }
  const int kp = (k + 3) & ~3;
  const int np = (n + 15) & ~15;
  std::vector<uint8_t> Au(static_cast<std::size_t>(m) * static_cast<std::size_t>(kp));
  std::vector<int8_t> Bp(static_cast<std::size_t>(kp) * static_cast<std::size_t>(np));
  for (int i = 0; i < m; i++) {
    for (int t = 0; t < k; t++) {
      const int s = static_cast<int>(A[i * lda + t]);
      Au[static_cast<std::size_t>(i) * static_cast<std::size_t>(kp) + static_cast<std::size_t>(t)] = static_cast<uint8_t>(s + 128);
    }
  }
  for (int t = 0; t < k; t++) {
    for (int j = 0; j < n; j++) {
      Bp[static_cast<std::size_t>(t) * static_cast<std::size_t>(np) + static_cast<std::size_t>(j)] = B[t * ldb + j];
    }
  }
  std::vector<int32_t> colSum(static_cast<std::size_t>(n), 0);
  for (int t = 0; t < k; t++) {
    for (int j = 0; j < n; j++) {
      colSum[static_cast<std::size_t>(j)] += Bp[static_cast<std::size_t>(t) * static_cast<std::size_t>(np) + static_cast<std::size_t>(j)];
    }
  }
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (m >= 32)
#endif
  for (int i = 0; i < m; i++) {
    errors.run([&] {
      int8VnniRow(n, kp, np,
                  Au.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(kp),
                  Bp.data(), colSum.data(), C + static_cast<std::ptrdiff_t>(i) * ldc);
    });
  }
  errors.rethrow();
  return true;
}

#if defined(__linux__)
__attribute__((target("amx-tile,amx-int8"))) bool int8GemmAmxTiles(
    int m, int n, int k, const signed char *A, int lda, const signed char *B,
    int ldb, int *C, int ldc) {
  const int mp = (m + 15) & ~15;
  const int np = (n + 15) & ~15;
  const int kp = (k + 63) & ~63;
  std::vector<int8_t> Ap(static_cast<std::size_t>(mp) * static_cast<std::size_t>(kp), 0);
  std::vector<int8_t> Bp(static_cast<std::size_t>(kp) * static_cast<std::size_t>(np), 0);
  for (int i = 0; i < m; i++) {
    for (int t = 0; t < k; t++) {
      Ap[static_cast<std::size_t>(i) * static_cast<std::size_t>(kp) + static_cast<std::size_t>(t)] = A[i * lda + t];
    }
  }
  for (int t = 0; t < k; t++) {
    for (int j = 0; j < n; j++) {
      Bp[static_cast<std::size_t>(t) * static_cast<std::size_t>(np) + static_cast<std::size_t>(j)] = B[t * ldb + j];
    }
  }
  struct TileCfg {
    uint8_t palette_id;
    uint8_t start_row;
    uint8_t reserved[14];
    uint16_t colsb[16];
    uint8_t rows[16];
  };
  // One thread. On this KVM guest, several threads issuing AMX tiles
  // at once occasionally returned a wrong 16x16 tile (3 of 20 runs at
  // 8 threads, n = 512). A single tile stream matched the scalar product.
  void *raw = nullptr;
  if (posix_memalign(&raw, 64, 16 * 64 + 16 * 64 + 16 * 16 * sizeof(int32_t)) != 0) {
    return false;
  }
  if (!requestAmx()) {
    std::free(raw);
    return false;
  }
  TileCfg cfg;
  std::memset(&cfg, 0, sizeof cfg);
  cfg.palette_id = 1;
  cfg.rows[0] = 16;
  cfg.colsb[0] = 64;
  cfg.rows[1] = 16;
  cfg.colsb[1] = 64;
  cfg.rows[2] = 16;
  cfg.colsb[2] = 64;
  _tile_loadconfig(&cfg);
  auto *base = static_cast<unsigned char *>(raw);
  int8_t *at = reinterpret_cast<int8_t *>(base);
  int8_t *bt = at + 16 * 64;
  int32_t *ct = reinterpret_cast<int32_t *>(bt + 16 * 64);
  for (int i0 = 0; i0 < mp; i0 += 16) {
        for (int j0 = 0; j0 < np; j0 += 16) {
          _tile_zero(2);
          for (int t0 = 0; t0 < kp; t0 += 64) {
            for (int r = 0; r < 16; r++) {
              std::memcpy(at + r * 64,
                          Ap.data() + static_cast<std::size_t>(i0 + r) * static_cast<std::size_t>(kp) + t0, 64);
            }
            for (int g = 0; g < 16; g++) {
              for (int c = 0; c < 16; c++) {
                for (int lane = 0; lane < 4; lane++) {
                  const int kk = t0 + g * 4 + lane;
                  bt[(g * 16 + c) * 4 + lane] =
                      Bp[static_cast<std::size_t>(kk) * static_cast<std::size_t>(np) + (static_cast<std::size_t>(j0 + c))];
                }
              }
            }
            _tile_loadd(0, at, 64);
            _tile_loadd(1, bt, 64);
            _tile_dpbssd(2, 0, 1);
          }
          _tile_stored(2, ct, 64);
          for (int r = 0; r < 16; r++) {
            const int i = i0 + r;
            if (i >= m) {
              break;
            }
            for (int c = 0; c < 16; c++) {
              const int j = j0 + c;
              if (j >= n) {
                break;
              }
              C[i * ldc + j] += ct[r * 16 + c];
            }
          }
        }
      }
  _tile_release();
  std::free(raw);
  return true;
}
#else
// AMX tiles need the Linux arch_prctl permission request.
bool int8GemmAmxTiles(int, int, int, const signed char *, int, const signed char *, int,
                      int *, int) {
  return false;
}
#endif

// Integer products are exact, so the row sums, the column sums and a
// column-weighted row sum of P = A B must equal the same sums formed from
// A and B (Huang and Abraham, IEEE Trans. Comput. C-33, 518 (1984)).
bool int8ProductChecks(int m, int n, int k, const signed char *A, int lda,
                       const signed char *B, int ldb, const int *P) {
  std::vector<__int128> bRow(static_cast<std::size_t>(k), 0);
  std::vector<__int128> bRowW(static_cast<std::size_t>(k), 0);
  std::vector<__int128> aCol(static_cast<std::size_t>(k), 0);
  for (int t = 0; t < k; t++) {
    for (int j = 0; j < n; j++) {
      const __int128 b = B[t * ldb + j];
      bRow[static_cast<std::size_t>(t)] += b;
      bRowW[static_cast<std::size_t>(t)] += b * (j + 1);
    }
    for (int i = 0; i < m; i++) {
      aCol[static_cast<std::size_t>(t)] += A[i * lda + t];
    }
  }
  for (int i = 0; i < m; i++) {
    __int128 want = 0;
    __int128 wantW = 0;
    for (int t = 0; t < k; t++) {
      const __int128 a = A[i * lda + t];
      want += a * bRow[static_cast<std::size_t>(t)];
      wantW += a * bRowW[static_cast<std::size_t>(t)];
    }
    __int128 got = 0;
    __int128 gotW = 0;
    for (int j = 0; j < n; j++) {
      const __int128 p = P[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
      got += p;
      gotW += p * (j + 1);
    }
    if (got != want || gotW != wantW) {
      return false;
    }
  }
  for (int j = 0; j < n; j++) {
    __int128 want = 0;
    for (int t = 0; t < k; t++) {
      want += aCol[static_cast<std::size_t>(t)] * B[t * ldb + j];
    }
    __int128 got = 0;
    for (int i = 0; i < m; i++) {
      got += P[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
    }
    if (got != want) {
      return false;
    }
  }
  return true;
}

void int8GemmScalar(int m, int n, int k, const signed char *A, int lda,
                    const signed char *B, int ldb, int *C, int ldc);

// This KVM guest also corrupts AMX tiles when separate single-threaded
// processes use AMX at the same time (62 of 1200 runs with 8 concurrent
// processes, 0 of 1200 run one at a time), so every AMX product is
// checked and recomputed off AMX when a checksum disagrees.
bool int8GemmAmx(int m, int n, int k, const signed char *A, int lda,
                 const signed char *B, int ldb, int *C, int ldc) {
  if (!amxAvailable()) {
    return false;
  }
  std::vector<int> P(static_cast<std::size_t>(m) * static_cast<std::size_t>(n), 0);
  if (!int8GemmAmxTiles(m, n, k, A, lda, B, ldb, P.data(), n)) {
    return false;
  }
  if (!int8ProductChecks(m, n, k, A, lda, B, ldb, P.data())) {
    std::fill(P.begin(), P.end(), 0);
    if (!int8GemmVnni(m, n, k, A, lda, B, ldb, P.data(), n)) {
      int8GemmScalar(m, n, k, A, lda, B, ldb, P.data(), n);
    }
  }
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      C[i * ldc + j] += P[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)];
    }
  }
  return true;
}

#endif

void int8GemmScalar(int m, int n, int k, const signed char *A, int lda,
                    const signed char *B, int ldb, int *C, int ldc) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (m >= 32)
#endif
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      int32_t acc = 0;
      for (int t = 0; t < k; t++) {
        acc += static_cast<int32_t>(A[i * lda + t]) *
               static_cast<int32_t>(B[t * ldb + j]);
      }
      C[i * ldc + j] += acc;
    }
  }
}

} // namespace

Mode mode() {
  int v = gMode.load(std::memory_order_relaxed);
  if (v < 0) {
    const int got = fromEnvMode();
    int expected = -1;
    if (!gMode.compare_exchange_strong(expected, got)) {
      v = expected;
    } else {
      v = got;
    }
  }
  return static_cast<Mode>(v);
}

void setMode(Mode m) { gMode.store(static_cast<int>(m), std::memory_order_relaxed); }

const char *modeName(Mode m) {
  switch (m) {
  case Mode::Fp64:
    return "fp64";
  case Mode::Dot2:
    return "dot2";
  case Mode::Repro:
    return "repro";
  case Mode::OzakiI:
    return "ozaki-i";
  case Mode::OzakiII:
    return "ozaki-ii";
  }
  return "fp64";
}

Reduction reduction() {
  int v = gReduction.load(std::memory_order_relaxed);
  if (v < 0) {
    const int got = fromEnvReduction();
    int expected = -1;
    if (!gReduction.compare_exchange_strong(expected, got)) {
      v = expected;
    } else {
      v = got;
    }
  }
  return static_cast<Reduction>(v);
}

void setReduction(Reduction r) {
  gReduction.store(static_cast<int>(r), std::memory_order_relaxed);
}

const char *reductionName(Reduction r) {
  switch (r) {
  case Reduction::Left:
    return "left";
  case Reduction::Pairwise:
    return "pairwise";
  case Reduction::Neumaier:
    return "neumaier";
  case Reduction::Repro:
    return "repro";
  }
  return "left";
}

bool amxAvailable() {
#if defined(__x86_64__) && defined(__linux__)
  static const bool ok = seams::cpu::features().amxInt8 && requestAmx();
  return ok;
#else
  return false;
#endif
}

bool vnniAvailable() {
#if defined(__x86_64__)
  return seams::cpu::features().avx512vnni;
#else
  return false;
#endif
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
void twoSum(double a, double b, double &s, double &e) {
  const auto [hs, he] = rgsafemath::two_sum_inline(a, b);
  s = hs;
  e = he;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
void twoProd(double a, double b, double &hi, double &lo) {
  const auto [ph, pe] = rgsafemath::two_prod_fma_inline(a, b);
  hi = ph;
  lo = pe;
}

bool rgsafemathAvailable() {
  return true;
}

const char *rgsafemathVersion() {
  static const std::string version = [] {
    const auto v = rgsafemath_abi_version();
    return std::to_string(v.major) + "." + std::to_string(v.minor) + "." +
           std::to_string(v.patch);
  }();
  return version.c_str();
}

bool reproDotAvailable() {
  // Full-exponent products require the extended accumulator. A shared library
  // loaded at run time can be older than the one Meson found.
  static const auto v = rgsafemath_abi_version();
  return v.major != 0 || v.minor >= 7;
}

bool verifyNoFpContraction() {
  double hi = 0.0;
  double lo = 0.0;
  const double probe = 1.0 + 0x1p-27;
  twoProd(probe, probe, hi, lo);
  const bool prodExact = hi == (1.0 + 0x1p-26) && lo == 0x1p-54;
  return rgsafemath::verify_no_fp_contraction() && prodExact;
}

double leftSum(const double *x, int n) {
  return n > 0 ? rgsafemath::sum_plain(x, static_cast<std::size_t>(n)) : 0.0;
}

double pairwiseSum(const double *x, int n) {
  if (n <= 0) {
    return 0.0;
  }
  double stack[64];
  std::vector<double> heap;
  double *buf = stack;
  if (n <= 64) {
    for (int i = 0; i < n; i++) {
      stack[i] = x[i];
    }
  } else {
    heap.assign(x, x + n);
    buf = heap.data();
  }
  int len = n;
  while (len > 1) {
    const int half = len / 2;
    for (int i = 0; i < half; i++) {
      buf[i] = buf[2 * i] + buf[2 * i + 1];
    }
    if (len % 2 == 1) {
      buf[half] = buf[len - 1];
      len = half + 1;
    } else {
      len = half;
    }
  }
  return buf[0];
}

double neumaierSum(const double *x, int n) {
  if (n <= 0) {
    return 0.0;
  }
  citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
  if (n <= 32) {
    rgsafemath::Sum2 acc;
    for (int i = 0; i < n; i++) {
      acc.add(x[i]);
    }
    return acc.value();
  }
  return rgsafemath_sum2(x, static_cast<std::size_t>(n));
}

double reproSum(const double *x, int n) {
  if (n <= 0) {
    return 0.0;
  }
  citeRgsafemath(seams::cite::CiteKey::DemmelNguyen2015);
  return rgsafemath_repro_sum(x, static_cast<std::size_t>(n));
}

double reduce(const double *x, int n, Reduction r) {
  switch (r) {
  case Reduction::Pairwise:
    return pairwiseSum(x, n);
  case Reduction::Neumaier:
    return neumaierSum(x, n);
  case Reduction::Repro:
    return reproSum(x, n);
  case Reduction::Left:
    return leftSum(x, n);
  }
  return leftSum(x, n);
}

double mean(const double *x, int n, Reduction r) {
  if (n <= 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (r != Reduction::Neumaier) {
    return reduce(x, n, r) / n;
  }
  citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
  const auto count = static_cast<std::size_t>(n);
  const double value = rgsafemath::mean2(x, count);
  if (std::isfinite(value)) {
    return value;
  }
  // A running sum can overflow before large terms cancel. Recover the
  // small remainder before considering a scale that could erase it.
  const double total = rgsafemath::sum2(x, count);
  if (!std::isinf(total)) {
    return total / n;
  }
  const seams::rows::ScaledSeries scaled(x, count);
  return scaled.restore(rgsafemath::mean2(scaled.data(), count));
}

double pairwiseBound(int n, long double absSum) {
  if (!(absSum > 0) || n <= 1) {
    return 0.0;
  }
  const int levels = std::max(ceilLog2(n), 1);
  constexpr long double u = 0x1p-53L;
  const long double ku = static_cast<long double>(levels) * u;
  if (!(ku < 0.5L)) {
    return std::numeric_limits<double>::infinity();
  }
  const long double gamma = ku / (1.0L - ku);
  long double b = gamma * absSum;
  b *= 1.0L + 8.0L * static_cast<long double>(levels) *
                   std::numeric_limits<long double>::epsilon();
  return upward(b);
}

RealDot realDot(const double *x, const double *y, int n, Mode m) {
  if (n <= 0) {
    return RealDot{0.0, 0.0, true, 0, modeName(m)};
  }
  switch (m) {
  case Mode::Dot2:
    return dotPairwiseProducts(x, y, n);
  case Mode::Repro:
    return dotRepro(x, y, n);
  case Mode::OzakiI:
    return dotOzakiI(x, y, n);
  case Mode::OzakiII:
    return dotOzakiII(x, y, n);
  case Mode::Fp64:
    return dotFp64(x, y, n);
  }
  return dotFp64(x, y, n);
}

double realDotValue(const double *x, const double *y, int n, Mode m) {
  if (n <= 0) {
    return 0.0;
  }
  switch (m) {
  case Mode::Fp64:
    return rgsafemath::dot_plain(x, y, static_cast<std::size_t>(n));
  case Mode::Repro:
    return dotRepro(x, y, n).value;
  case Mode::Dot2: {
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    if (n <= 32) {
      rgsafemath::Sum2 acc;
      for (int i = 0; i < n; i++) {
        acc.add_prod(x[i], y[i]);
      }
      return checkedDot2(acc.value(), x, y, n);
    }
    return checkedDot2(rgsafemath_dot2(x, y, static_cast<std::size_t>(n)), x, y, n);
  }
  case Mode::OzakiII:
    return dotOzakiII(x, y, n).value;
  case Mode::OzakiI:
    return dotOzakiI(x, y, n).value;
  }
  return 0.0;
}

namespace {

template <bool needImaginary, class Dot>
ComplexDot components(const double *left, const double *right, int terms, Dot dot) {
  const RealDot re = dot(left, right, terms);
  if (left == right && re.certified) {
    return {re.value, 0.0, re.value, re.value, re.bound, 0.0, re.bound, re.bound, true,
            re.backend};
  }
  const RealDot na = dot(left, left, terms);
  const RealDot nb = dot(right, right, terms);
  RealDot im{0.0, 0.0, true, 0, re.backend};
  if constexpr (needImaginary) {
    // Re((ai - i ar) conj(b)) is the imaginary component of a conj(b).
    double small[kShortComponents];
    std::vector<double> buffer;
    double *rotated = small;
    if (terms > kShortComponents) {
      buffer.resize(static_cast<std::size_t>(terms));
      rotated = buffer.data();
    }
    for (int i = 0; i < terms; i += 2) {
      rotated[i] = left[i + 1];
      rotated[i + 1] = -left[i];
    }
    im = dot(rotated, right, terms);
  }
  return {re.value, im.value, na.value, nb.value, re.bound, im.bound, na.bound, nb.bound,
          re.certified && im.certified && na.certified && nb.certified, re.backend};
}

enum class Parts { Real, Full, Correlation };

template <Parts parts>
ComplexDot contractComplex(const std::complex<double> *a, const std::complex<double> *b,
                           int n, Mode mode) {
  constexpr bool realOnly = parts == Parts::Real;
  constexpr bool needImaginary = parts == Parts::Full;
  ComplexDot out{};
  if (n <= 0) {
    out.backend = modeName(mode);
    out.certified = true;
    return out;
  }

  if (n > std::numeric_limits<int>::max() / 2) {
    throw std::length_error("too many components in the Hermitian product");
  }
  // Complex arrays store alternating real and imaginary components.
  // One real dot spans both parts, including their cancellation.
  const auto *left = reinterpret_cast<const double *>(a);
  const auto *right = reinterpret_cast<const double *>(b);
  const int terms = 2 * n;
  if (mode == Mode::Dot2) {
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    rgsafemath::Sum2 re;
    if constexpr (realOnly) {
      for (int i = 0; i < terms; ++i) {
        re.add_prod(left[i], right[i]);
      }
      out.re = checkedDot2(re.value(), left, right, terms);
      return out;
    }
    rgsafemath::Sum2 im, nA, nB;
    Dot2Magnitude absRe, absIm, absNA, absNB;
    for (int i = 0; i < n; ++i) {
      const double ar = a[i].real();
      const double ai = a[i].imag();
      const double br = b[i].real();
      const double bi = b[i].imag();
      absRe.add(re, ar, br);
      absRe.add(re, ai, bi);
      if constexpr (needImaginary) {
        absIm.add(im, ai, br);
        absIm.add(im, -ar, bi);
      }
      absNA.add(nA, ar, ar);
      absNA.add(nA, ai, ai);
      absNB.add(nB, br, br);
      absNB.add(nB, bi, bi);
    }
    out.re = re.value();
    out.im = im.value();
    out.normA = nA.value();
    out.normB = nB.value();
    if (absRe.needsExact(out.re) || (needImaginary && absIm.needsExact(out.im)) ||
        absNA.needsExact(out.normA) || absNB.needsExact(out.normB)) {
      prepareRepro();
      return components<needImaginary>(left, right, terms, reproComponent);
    }
    const Dot2Bound bound(terms);
    out.boundRe = bound(out.re, absRe.total, absRe.tiny);
    if constexpr (needImaginary) {
      out.boundIm = bound(out.im, absIm.total, absIm.tiny);
    }
    out.boundNormA = bound(out.normA, absNA.total, absNA.tiny);
    out.boundNormB = bound(out.normB, absNB.total, absNB.tiny);
    out.certified = true;
    out.backend = "rgsafemath-dot2";
    return out;
  }
  if (mode == Mode::Fp64) {
    if constexpr (realOnly) {
      out.re = rgsafemath::dot_plain(left, right, 2 * static_cast<std::size_t>(n));
      return out;
    }
    const auto sums = rgsafemath::hermitian_plain(left, right, static_cast<std::size_t>(n));
    out.re = sums.re;
    out.im = sums.im;
    out.normA = sums.square_a;
    out.normB = sums.square_b;
    out.backend = "fp64";
    if constexpr (needImaginary) {
      constexpr long double u = 0x1p-53L;
      const long double ku = static_cast<long double>(terms) * u;
      const long double gamma = ku / (1.0L - ku);
      auto leftBound = [gamma](double size) {
        return upward(gamma * static_cast<long double>(size) * (1.0L + 8.0L * u));
      };
      out.boundRe = leftBound(sums.size_re);
      out.boundIm = leftBound(sums.size_im);
      out.boundNormA = leftBound(sums.square_a);
      out.boundNormB = leftBound(sums.square_b);
    }
    return out;
  }

  if constexpr (realOnly) {
    out.re = realDotValue(left, right, terms, mode);
    return out;
  }
  if (mode == Mode::Repro) {
    prepareRepro();
    return components<needImaginary>(left, right, terms, reproComponent);
  }
  if (mode == Mode::OzakiII) {
    return components<needImaginary>(left, right, terms, dotOzakiII);
  }
  return components<needImaginary>(left, right, terms, dotOzakiI);
}

} // namespace

ComplexDot complexDot(const std::complex<double> *a, const std::complex<double> *b,
                      int n, Mode mode) {
  return contractComplex<Parts::Full>(a, b, n, mode);
}

double hermitianRealValue(const std::complex<double> *a, const std::complex<double> *b,
                          int n, Mode mode) {
  return contractComplex<Parts::Real>(a, b, n, mode).re;
}

namespace {

// Bring the largest component into [1/2, 1). Scaling the two rows
// independently by powers of two leaves their angle unchanged.
bool unitRange(const std::complex<double> *row, int n, std::complex<double> *dst) {
  double peak = 0.0;
  for (int i = 0; i < n; ++i) {
    if (!finitePair(row[i].real(), row[i].imag())) {
      return false;
    }
    peak = std::max({peak, std::abs(row[i].real()), std::abs(row[i].imag())});
  }
  if (!(peak > 0.0)) {
    return false;
  }
  const int shift = -rgsafemath::frexp_exponent_inline(peak);
  for (int i = 0; i < n; ++i) {
    dst[i] = {rgsafemath::ldexp_inline(row[i].real(), shift),
              rgsafemath::ldexp_inline(row[i].imag(), shift)};
  }
  return true;
}

} // namespace

Cij bondCorrelation(const std::complex<double> *a, const std::complex<double> *b,
                    int n, Mode m) {
  auto d = contractComplex<Parts::Correlation>(a, b, n, m);
  Cij out{std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
          false, d.backend};
  const auto inRange = [](double square) { return square >= 0x1p-500 && square <= 0x1p500; };
  double slack = 0.0;
  if (!inRange(d.normA) || !inRange(d.normB)) {
    if (n <= 0) {
      return out;
    }
    std::vector<std::complex<double>> scaled(2 * static_cast<std::size_t>(n));
    auto *x = scaled.data();
    auto *y = x + n;
    if (!unitRange(a, n, x) || !unitRange(b, n, y)) {
      return out;
    }
    d = contractComplex<Parts::Correlation>(x, y, n, m);
    out.backend = d.backend;
    // Each component rounded into the subnormal range loses at most
    // half a spacing. Each of the two scaled lengths is at least 1/2.
    slack = 8.0 * n * std::numeric_limits<double>::denorm_min();
  }
  const double denom = rgsafemath::sqrt_inline(d.normA * d.normB);
  out.value = d.re / denom;
  if (!d.certified || !std::isfinite(out.value)) {
    return out;
  }
  // If both squared norms lie within the same relative interval, so
  // does their geometric mean. Include the product, root and division.
  constexpr double guard = 8.0 * std::numeric_limits<double>::epsilon();
  const double relative = std::max(d.boundNormA / d.normA, d.boundNormB / d.normB) + guard;
  if (!(relative < 1.0)) {
    return out;
  }
  const double error = (d.boundRe / denom + std::abs(out.value) * relative) / (1.0 - relative);
  out.bound = std::nextafter(error * (1.0 + guard) + slack,
                             std::numeric_limits<double>::infinity());
  out.certified = std::isfinite(out.bound);
  return out;
}

double meanOfFinite(const double *x, int n, Reduction r) {
  if (n <= 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (r == Reduction::Left) {
    double total = 0.0;
    int count = 0;
    for (int i = 0; i < n; ++i) {
      if (std::isfinite(x[i])) {
        total += x[i];
        ++count;
      }
    }
    return count ? total / count : std::numeric_limits<double>::quiet_NaN();
  }
  const auto finite = [](double value) { return std::isfinite(value); };
  const auto *firstMissing = std::find_if_not(x, x + n, finite);
  if (firstMissing == x + n) {
    return mean(x, n, r);
  }
  std::vector<double> kept;
  kept.reserve(static_cast<std::size_t>(n - 1));
  kept.insert(kept.end(), x, firstMissing);
  for (auto p = firstMissing + 1; p != x + n; ++p) {
    if (finite(*p)) {
      kept.push_back(*p);
    }
  }
  return mean(kept.data(), static_cast<int>(kept.size()), r);
}

bool int8Gemm(int m, int n, int k, const signed char *A, int lda,
              const signed char *B, int ldb, int *C, int ldc, Int8Backend backend) {
  if (m <= 0 || n <= 0 || k <= 0) {
    return true;
  }
  if (backend == Int8Backend::Auto) {
    if (k >= 64 && m >= 16 && n >= 16 && amxAvailable()) {
      backend = Int8Backend::Amx;
    } else if (k >= 16 && vnniAvailable()) {
      backend = Int8Backend::Vnni;
    } else {
      backend = Int8Backend::Scalar;
    }
  }
#if defined(__x86_64__)
  if (backend == Int8Backend::Amx) {
    return int8GemmAmx(m, n, k, A, lda, B, ldb, C, ldc);
  }
  if (backend == Int8Backend::Vnni) {
    return int8GemmVnni(m, n, k, A, lda, B, ldb, C, ldc);
  }
#else
  (void)backend;
#endif
  int8GemmScalar(m, n, k, A, lda, B, ldb, C, ldc);
  return true;
}

namespace {

// For binary64 inputs in this range the smallest nonzero product
// exceeds the error-free product floor. Even an int-sized contraction
// of the largest products stays below overflow. Outside it the dot
// kernel can check individual results and recover lost products.
bool regularFactors(const double *values, std::size_t size) {
  bool regular = true;
  for (std::size_t i = 0; i < size; ++i) {
    const double a = std::fabs(values[i]);
    regular &= a == 0.0 || (a >= 0x1p-484 && a <= 0x1p480);
  }
  return regular;
}

double maxBoundOf(const double *v, int m, int n) {
  double hi = 0.0;
  if (v == nullptr) {
    return 0.0;
  }
  const auto count = static_cast<std::size_t>(m) * static_cast<std::size_t>(n);
  for (std::size_t i = 0; i < count; i++) {
    if (v[i] > hi) {
      hi = v[i];
    }
  }
  return hi;
}

// The shared matrix kernels take packed rows. Only a padded operand
// needs storage. A row of bounds always contains exactly n entries.
const double *packed(const double *src, int rows, int cols, int stride,
                     std::vector<double> &storage) {
  if (stride == cols) {
    return src;
  }
  storage.resize(static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols));
  for (int i = 0; i < rows; ++i) {
    const auto row = static_cast<std::ptrdiff_t>(i);
    std::copy_n(src + row * stride, cols, storage.data() + row * cols);
  }
  return storage.data();
}

GemmInfo sharedGemm(int m, int n, int k, const double *A, int lda, const double *B,
                    int ldb, double *C, int ldc, double *bounds, Mode which) {
  const bool repro = which == Mode::Repro;
  if (repro) {
    prepareRepro();
  } else {
    citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
  }
  // The Ozaki-II kernel covers a pair of 53-bit significands with six
  // moduli in every nonempty chunk.
  GemmInfo info{false, repro ? "rgsafemath-repro" : "rgsafemath-ozaki-ii",
                repro ? 0 : 6, repro ? 0 : 53, 0.0};
  std::vector<double> aPack, bPack, cPack;
  const auto *a = packed(A, m, k, lda, aPack);
  const auto *b = packed(B, k, n, ldb, bPack);
  const auto cols = static_cast<std::size_t>(n);
  const auto inner = static_cast<std::size_t>(k);
  if (ldc != n) {
    cPack.resize(static_cast<std::size_t>(m) * cols);
  }
  auto *c = ldc == n ? C : cPack.data();
  const auto strip = [&](int first, int last) {
    const auto start = static_cast<std::size_t>(first);
    const auto rows = static_cast<std::size_t>(last - first);
    const auto *left = a + start * inner;
    auto *out = c + start * cols;
    auto *errors = bounds ? bounds + start * cols : nullptr;
    if (!repro) {
      return rgsafemath_ozaki2_gemm(left, b, rows, inner, cols, out, errors);
    }
    const auto status = rgsafemath_exact_gemm(left, b, rows, inner, cols,
                                               RGSAFEMATH_EXACT_GEMM_AUTO, out);
    if (errors && status == RGSAFEMATH_OK) {
      std::transform(out, out + rows * cols, errors, reproBound);
    }
    return status;
  };
  // The linked kernels have no pool. Each worker owns complete rows
  // so that it sees the entire contraction and rounds only once.
#ifdef SEAMS_HAS_OPENMP
  if (m >= 32 && omp_get_max_threads() > 1) {
    int failed = 0;
#pragma omp parallel reduction(| : failed)
    {
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
      const int first = static_cast<int>((static_cast<long long>(m) * tid) / nt);
      const int last = static_cast<int>((static_cast<long long>(m) * (tid + 1)) / nt);
      if (first < last) {
        failed |= strip(first, last) != RGSAFEMATH_OK;
      }
    }
    if (failed) {
      return info;
    }
  } else
#endif
  if (strip(0, m) != RGSAFEMATH_OK) {
    return info;
  }
  if (ldc != n) {
    for (int i = 0; i < m; ++i) {
      const auto row = static_cast<std::ptrdiff_t>(i);
      std::copy_n(c + row * n, n, C + row * ldc);
    }
  }
  info.ok = true;
  info.maxBound = maxBoundOf(bounds, m, n);
  return info;
}

void fp64Gemm(int m, int n, int k, const double *A, int lda, const double *B,
              int ldb, double *C, int ldc) {
  // Rows of one task. The size is fixed, so the thread count changes no bit.
  constexpr int kRows = 32;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (m >= 2 * kRows)
#endif
  for (int first = 0; first < m; first += kRows) {
    const int rows = std::min(kRows, m - first);
    // The kernel stores matrices by columns, so the factors trade places.
    rgsafemath_gemm_plain(
        0, 0, static_cast<std::size_t>(n), static_cast<std::size_t>(rows),
        static_cast<std::size_t>(k), 1.0, B, static_cast<std::size_t>(ldb),
        A + static_cast<std::ptrdiff_t>(first) * lda, static_cast<std::size_t>(lda), 0.0,
        C + static_cast<std::ptrdiff_t>(first) * ldc, static_cast<std::size_t>(ldc));
  }
}

GemmInfo gemmOzakiII(int m, int n, int k, const double *A, int lda, const double *B,
                     int ldb, double *C, int ldc, double *bounds, Int8Backend backend) {
  GemmInfo info{false, "ozaki-ii", 0, 0, 0.0};
  const CrtTable &table = crt();
  info.moduli = table.s;
  const int kSum = table.sumBits - ceilLog2(std::max(k, 1));
  if (kSum < 4) {
    return info;
  }
  const int kA = kSum / 2;
  const int kB = kSum - kA;
  std::vector<int64_t> Ap(static_cast<std::size_t>(m) * static_cast<std::size_t>(k));
  std::vector<int64_t> Bp(static_cast<std::size_t>(k) * static_cast<std::size_t>(n));
  std::vector<int> rowExp(static_cast<std::size_t>(m));
  std::vector<int> colExp(static_cast<std::size_t>(n));
  for (int i = 0; i < m; i++) {
    std::vector<int64_t> row;
    int exp = 0;
    if (!truncScaled(A + static_cast<std::ptrdiff_t>(i) * lda, k, kA, row, exp)) {
      return info;
    }
    rowExp[static_cast<std::size_t>(i)] = exp;
    for (int t = 0; t < k; t++) {
      Ap[static_cast<std::size_t>(i) * static_cast<std::size_t>(k) + static_cast<std::size_t>(t)] = row[static_cast<std::size_t>(t)];
    }
  }
  for (int j = 0; j < n; j++) {
    std::vector<double> col(static_cast<std::size_t>(k));
    for (int t = 0; t < k; t++) {
      col[static_cast<std::size_t>(t)] = B[static_cast<std::ptrdiff_t>(t) * ldb + j];
    }
    std::vector<int64_t> scaled;
    int exp = 0;
    if (!truncScaled(col.data(), k, kB, scaled, exp)) {
      return info;
    }
    colExp[static_cast<std::size_t>(j)] = exp;
    for (int t = 0; t < k; t++) {
      Bp[static_cast<std::size_t>(t) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = scaled[static_cast<std::size_t>(t)];
    }
  }
  std::vector<i128> acc(static_cast<std::size_t>(m) * static_cast<std::size_t>(n), 0);
  std::vector<signed char> Ai(static_cast<std::size_t>(m) * static_cast<std::size_t>(k));
  std::vector<signed char> Bi(static_cast<std::size_t>(k) * static_cast<std::size_t>(n));
  std::vector<int> partial(static_cast<std::size_t>(m) * static_cast<std::size_t>(n), 0);
  for (int mod = 0; mod < table.s; mod++) {
    const int modulus = static_cast<int>(table.m[mod]);
    for (int i = 0; i < m * k; i++) {
      Ai[static_cast<std::size_t>(i)] = static_cast<signed char>(
          symMod(static_cast<int32_t>(Ap[static_cast<std::size_t>(i)] % modulus), modulus));
    }
    for (int i = 0; i < k * n; i++) {
      Bi[static_cast<std::size_t>(i)] = static_cast<signed char>(
          symMod(static_cast<int32_t>(Bp[static_cast<std::size_t>(i)] % modulus), modulus));
    }
    std::fill(partial.begin(), partial.end(), 0);
    Int8Backend use = backend;
    if (use == Int8Backend::Auto) {
      if (k >= 64 && m >= 16 && n >= 16 && amxAvailable()) {
        use = Int8Backend::Amx;
      } else if (vnniAvailable() && k >= 16 && n >= 16) {
        use = Int8Backend::Vnni;
      } else {
        use = Int8Backend::Scalar;
      }
    }
    if (!int8Gemm(m, n, k, Ai.data(), k, Bi.data(), n, partial.data(), n, use)) {
      return info;
    }
    info.backend = use == Int8Backend::Amx
                       ? "ozaki-ii-amx"
                       : (use == Int8Backend::Vnni ? "ozaki-ii-vnni" : "ozaki-ii-scalar");
    for (int i = 0; i < m * n; i++) {
      const int r = symMod(partial[static_cast<std::size_t>(i)], modulus);
      const i128 term =
          static_cast<i128>(r) * static_cast<i128>(table.weight[mod]);
      acc[static_cast<std::size_t>(i)] =
          remCentered(acc[static_cast<std::size_t>(i)] + term, table.modulus);
    }
  }
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      const int idx = i * n + j;
      const double value =
          roundI128(acc[static_cast<std::size_t>(idx)],
                    -(rowExp[static_cast<std::size_t>(i)] + colExp[static_cast<std::size_t>(j)]));
      C[static_cast<std::ptrdiff_t>(i) * ldc + j] = value;
      if (bounds != nullptr) {
        long double trunc = 0.0;
        const long double invD = std::ldexp(1.0L, -rowExp[static_cast<std::size_t>(i)]);
        const long double invE = std::ldexp(1.0L, -colExp[static_cast<std::size_t>(j)]);
        for (int t = 0; t < k; t++) {
          const double b = B[static_cast<std::ptrdiff_t>(t) * ldb + j];
          trunc += invD * std::fabs(static_cast<long double>(b));
          trunc += std::fabs(static_cast<long double>(Ap[static_cast<std::size_t>(i) * static_cast<std::size_t>(k) + static_cast<std::size_t>(t)])) *
                   invD * invE;
        }
        trunc *= 1.0L + 16.0L * static_cast<long double>(k) *
                            std::numeric_limits<long double>::epsilon();
        const long double roundErr =
            std::ldexp(std::fabs(static_cast<long double>(value)), -53);
        bounds[idx] = upward(trunc + roundErr);
      }
    }
  }
  info.ok = true;
  info.sliceWidth = kA;
  info.maxBound = maxBoundOf(bounds, m, n);
  return info;
}

} // namespace

GemmInfo gemm(int m, int n, int k, const double *A, int lda, const double *B, int ldb,
              double *C, int ldc, Mode which, double *bounds, Int8Backend backend) {
  GemmInfo info{true, modeName(which), 0, 0, 0.0};
  if (m <= 0 || n <= 0) {
    return info;
  }
  if (k <= 0) {
    for (int i = 0; i < m; ++i) {
      std::fill_n(C + static_cast<std::ptrdiff_t>(i) * ldc, n, 0.0);
    }
    if (bounds) {
      std::fill_n(bounds, static_cast<std::ptrdiff_t>(m) * n, 0.0);
    }
    return info;
  }
  if (which == Mode::Repro || (which == Mode::OzakiII && backend == Int8Backend::Auto)) {
    const auto result = sharedGemm(m, n, k, A, lda, B, ldb, C, ldc, bounds, which);
    if (result.ok) {
      return result;
    }
  }
  if (which == Mode::OzakiII) {
    return gemmOzakiII(m, n, k, A, lda, B, ldb, C, ldc, bounds, backend);
  }
  if (which == Mode::Fp64) {
    fp64Gemm(m, n, k, A, lda, B, ldb, C, ldc);
    if (bounds != nullptr) {
      std::fill_n(bounds, static_cast<std::ptrdiff_t>(m) * n, 0.0);
    }
    info.backend = "fp64-avx512";
    return info;
  }
  if (which == Mode::Dot2 && !bounds && lda == k && ldb == n && ldc == n &&
      regularFactors(A, static_cast<std::size_t>(m) * static_cast<std::size_t>(k)) &&
      regularFactors(B, static_cast<std::size_t>(k) * static_cast<std::size_t>(n))) {
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    if (rgsafemath_gemm_dot2(A, B, static_cast<std::size_t>(m), static_cast<std::size_t>(k),
                             static_cast<std::size_t>(n), C) == RGSAFEMATH_OK) {
      info.backend = "rgsafemath-dot2";
      return info;
    }
  }
  // A row is contiguous even with a padded leading dimension. Pack B once
  // for all rows, keeping the output stride independent of the bounds.
  std::vector<double> bt(static_cast<std::size_t>(n) * static_cast<std::size_t>(k));
  for (int j = 0; j < n; ++j) {
    for (int t = 0; t < k; ++t) {
      bt[static_cast<std::size_t>(j) * static_cast<std::size_t>(k) + static_cast<std::size_t>(t)] =
          B[static_cast<std::ptrdiff_t>(t) * ldb + j];
    }
  }
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (static_cast<long long>(m) * n >= 256)
#endif
  for (int i = 0; i < m; i++) {
    errors.run([&] {
      const double *row = A + static_cast<std::ptrdiff_t>(i) * lda;
      for (int j = 0; j < n; j++) {
        const double *col = bt.data() + static_cast<std::ptrdiff_t>(j) * k;
        double &result = C[static_cast<std::ptrdiff_t>(i) * ldc + j];
        if (!bounds) {
          result = realDotValue(row, col, k, which);
        } else {
          const RealDot d = realDot(row, col, k, which);
          result = d.value;
          bounds[static_cast<std::ptrdiff_t>(i) * n + j] = d.bound;
        }
      }
    });
  }
  errors.rethrow();
  info.maxBound = maxBoundOf(bounds, m, n);
  info.ok = true;
  return info;
}

} // namespace seams::product
