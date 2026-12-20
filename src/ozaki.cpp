#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <citations_registry.hpp>
#include <cpu_features.hpp>
#include <ozaki.hpp>
#include <region_errors.hpp>

#ifdef SEAMS_HAS_RGSAFEMATH
#include <rgsafemath.hpp>
#endif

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

#ifdef SEAMS_HAS_RGSAFEMATH
void citeRgsafemath(seams::cite::CiteKey methodKey) noexcept {
  static std::atomic<uint32_t> seen{0};
  const uint32_t bit = 1u << static_cast<uint32_t>(methodKey);
  if ((seen.load(std::memory_order_relaxed) & bit) == 0u) {
    seen.fetch_or(bit, std::memory_order_relaxed);
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
    seams::cite::please_cite(methodKey);
  }
}

#endif

// Certified outward-rounded Ogita-Rump-Oishi (2005) Prop. 5.5 error bound
// for Dot2 of length n:
//   |fl(x.y) - x.y| <= (u * |val| + gamma_{2n}^2 * sum |x_i y_i|) / (1 - u)
// plus subnormal underflow slack when |x_i y_i| < 2^-969.
double dot2Bound(int n, double value, double absSum, long double underflowSlack) {
  if (n <= 0 || (!(absSum > 0.0) && !(underflowSlack > 0.0L))) {
    return 0.0;
  }
  if (!std::isfinite(value) || !std::isfinite(absSum)) {
    return std::numeric_limits<double>::infinity();
  }
  constexpr long double u = 0x1p-53L;
  const long double k2u = 2.0L * static_cast<long double>(n) * u;
  if (!(k2u < 0.5L)) {
    return std::numeric_limits<double>::infinity();
  }
  const long double gamma2n = k2u / (1.0L - k2u);
  const long double absUpper =
      static_cast<long double>(absSum) * (1.0L + 4.0L * static_cast<long double>(n) * u);
  long double b =
      (u * std::fabs(static_cast<long double>(value)) + gamma2n * gamma2n * absUpper) /
          (1.0L - u) +
      underflowSlack;
  b *= 1.0L + 16.0L * std::numeric_limits<long double>::epsilon();
  return upward(b);
}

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
  const double d = std::ldexp(static_cast<double>(static_cast<uint64_t>(mant)), extraExp);
  return neg ? -d : d;
}

int ufpExpOfRecip(double a) {
  const int ea = std::ilogb(a);
  const double p2 = std::ldexp(1.0, ea);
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
  const int e = std::ilogb(amax);
  s.unitExp = e - (w - 1);
  bool any = false;
  for (int i = 0; i < n; i++) {
    const double v = x[static_cast<std::size_t>(i)];
    if (v == 0.0 || !std::isfinite(v)) {
      rem[static_cast<std::size_t>(i)] = v;
      continue;
    }
    if (std::ilogb(std::fabs(v)) < s.unitExp) {
      rem[static_cast<std::size_t>(i)] = v;
      continue;
    }
    const double q = std::ldexp(v, -s.unitExp);
    const double qi = std::trunc(q);
    s.coeff[static_cast<std::size_t>(i)] = qi;
    const double sliced = std::ldexp(qi, s.unitExp);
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

RealDot dotRepro(const double *x, const double *y, int n) {
#ifdef SEAMS_HAS_RGSAFEMATH
  if (reproDotAvailable()) {
    citeRgsafemath(seams::cite::CiteKey::DemmelNguyen2015);
    const double value = rgsafemath_repro_dot(x, y, static_cast<std::size_t>(n));
    // One nearest-even rounding of the exact sum of products. A whole
    // subnormal spacing also covers a nonzero result rounded to zero.
    const bool finite = std::isfinite(value);
    const double bound = finite ? std::max(std::numeric_limits<double>::denorm_min(),
                                           std::fabs(value) * 0x1p-53)
                                : std::numeric_limits<double>::infinity();
    return {value, bound, finite, n, "rgsafemath-repro"};
  }
#else
  (void)x;
  (void)y;
  (void)n;
#endif
  throw std::invalid_argument("SEAMS_PRODUCT=repro requires rgsafemath >= 0.7.0");
}

RealDot dotPairwiseProducts(const double *x, const double *y, int n) {
#ifdef SEAMS_HAS_RGSAFEMATH
  citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
  constexpr auto backend = "rgsafemath-dot2";
  const bool streaming = n <= 32;
#else
  constexpr auto backend = "dot2";
  constexpr bool streaming = true;
#endif
  if (n <= 0) {
    return RealDot{0.0, 0.0, true, 0, backend};
  }
  double absSum = 0.0;
  int underflows = 0;
  bool exact = true;
  double val = 0.0;
  if (streaming) {
    double sum = 0.0;
    double comp = 0.0;
    for (int i = 0; i < n; i++) {
      const double xi = x[i];
      const double yi = y[i];
#ifdef SEAMS_HAS_RGSAFEMATH
      const auto [hi, lo] = rgsafemath::two_prod_fma_inline(xi, yi);
      const auto [s, es] = rgsafemath::two_sum_inline(sum, hi);
#else
      double hi, lo, s, es;
      twoProd(xi, yi, hi, lo);
      twoSum(sum, hi, s, es);
#endif
      sum = s;
      comp += es + lo;
      const double ah = std::fabs(hi);
      absSum += ah;
      if (!finitePair(xi, yi) || !std::isfinite(hi) || !std::isfinite(lo)) {
        exact = false;
      } else if (xi != 0.0 && yi != 0.0 && ah < 0x1p-969) {
        ++underflows;
        if (hi == 0.0 && lo == 0.0) {
          exact = false;
        }
      }
    }
    val = sum + comp;
#ifdef SEAMS_HAS_RGSAFEMATH
  } else {
    val = rgsafemath_dot2(x, y, static_cast<std::size_t>(n));
    for (int i = 0; i < n; i++) {
      const double xi = x[i];
      const double yi = y[i];
      const double hi = xi * yi;
      const double ah = std::fabs(hi);
      absSum += ah;
      if (!finitePair(xi, yi) || !std::isfinite(hi)) {
        exact = false;
      } else if (xi != 0.0 && yi != 0.0 && ah < 0x1p-969) {
        ++underflows;
        if (hi == 0.0) {
          exact = false;
        }
      }
    }
#endif
  }
  RealDot out;
  out.value = val;
  out.certified = exact && std::isfinite(val) && std::isfinite(absSum);
  out.bound = out.certified
                  ? dot2Bound(n, val, absSum,
                              static_cast<long double>(underflows) * 0x1p-1074L)
                  : std::numeric_limits<double>::infinity();
  out.work = 2 * n;
  out.backend = backend;
  return out;
}

// Short harmonic rows usually need three or four slices. Keep the integer
// coefficients on the stack and share the two operands of a squared norm.
// Wider exponent ranges use the general splitter below.
struct ShortSlices {
  static constexpr int capacity = 6;
  double coeff[capacity][64];
  int exponent[capacity];
  int count = 0;

  bool split(const double *x, int n, int width) {
    double residual[64];
    double peak = 0.0;
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(x[i])) return false;
      peak = std::max(peak, std::fabs(x[i]));
    }
    while (peak > 0.0) {
      if (count == capacity) return false;
      const int e = std::ilogb(peak) - (width - 1);
      // The scale, inverse scale and every integer dot rescaled by two
      // such powers of two must stay in the normal binary64 range.
      if (e < -480 || e > 480) return false;
      const double unit = std::ldexp(1.0, e);
      const double scale = std::ldexp(1.0, -e);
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
      const double piece = x == y && j < i
          ? terms[j * b.count + i]
          : std::ldexp(exactIntegerDot(a.coeff[i], b.coeff[j], n),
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
  if (n <= 64 && widthOk && shortOzakiI(x, y, n, w, shortResult)) return shortResult;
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
      const double piece = std::ldexp(idot, a.unitExp + b.unitExp);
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
  const double limit = std::ldexp(1.0, kBits);
  for (int i = 0; i < n; i++) {
    const double scaled = std::ldexp(x[i], exp);
    if (!std::isfinite(scaled) || std::fabs(scaled) >= limit) {
      return false;
    }
    out[static_cast<std::size_t>(i)] = static_cast<int64_t>(std::trunc(scaled));
  }
  return true;
}

RealDot dotOzakiII(const double *x, const double *y, int n) {
#ifdef SEAMS_HAS_RGSAFEMATH
  citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
  if (n <= 0) {
    return RealDot{0.0, 0.0, true, 0, "rgsafemath-ozaki-ii"};
  }
  {
    double val = 0.0;
    double bound = std::numeric_limits<double>::infinity();
    const int32_t rc =
        rgsafemath_ozaki2_dot(x, y, static_cast<std::size_t>(n), &val, &bound);
    if (rc == RGSAFEMATH_OK && std::isfinite(val) && std::isfinite(bound)) {
      return RealDot{val, bound, true, 6, "rgsafemath-ozaki-ii"};
    }
  }
#endif
  RealDot out{0.0, std::numeric_limits<double>::infinity(), false, 0, "ozaki-ii"};
  if (n <= 0) {
    out.value = 0.0;
    out.bound = 0.0;
    out.certified = true;
    return out;
  }
  const CrtTable &table = crt();
  if (table.s < 2 || table.sumBits <= ceilLog2(std::max(n, 1))) {
    return out;
  }
  const int kSum = table.sumBits - ceilLog2(std::max(n, 1));
  const int kA = kSum / 2;
  const int kB = kSum - kA;
  std::vector<int64_t> xp;
  std::vector<int64_t> yp;
  int ex = 0;
  int ey = 0;
  if (!truncScaled(x, n, kA, xp, ex) || !truncScaled(y, n, kB, yp, ey)) {
    return out;
  }
  const int modCount = table.s;
  std::vector<int> residues(static_cast<std::size_t>(modCount));
  for (int t = 0; t < modCount; t++) {
    const int m = static_cast<int>(table.m[t]);
    int32_t acc = 0;
    for (int i = 0; i < n; i++) {
      const int a = symMod(static_cast<int32_t>(xp[static_cast<std::size_t>(i)] % m), m);
      const int b = symMod(static_cast<int32_t>(yp[static_cast<std::size_t>(i)] % m), m);
      acc += static_cast<int32_t>(a) * static_cast<int32_t>(b);
    }
    residues[static_cast<std::size_t>(t)] = symMod(acc, m);
  }
  i128 acc = 0;
  for (int t = 0; t < modCount; t++) {
    const i128 term =
        static_cast<i128>(residues[static_cast<std::size_t>(t)]) *
        static_cast<i128>(table.weight[t]);
    acc = remCentered(acc + term, table.modulus);
  }
  out.value = roundI128(acc, -(ex + ey));
  long double trunc = 0.0;
  const long double invDx = std::ldexp(1.0L, -ex);
  const long double invDy = std::ldexp(1.0L, -ey);
  for (int i = 0; i < n; i++) {
    trunc += invDx * std::fabs(static_cast<long double>(y[i]));
    trunc += std::fabs(static_cast<long double>(xp[static_cast<std::size_t>(i)])) * invDx *
             invDy;
  }
  trunc *= 1.0L + 16.0L * static_cast<long double>(n) *
                       std::numeric_limits<long double>::epsilon();
  const double roundErr =
      std::isfinite(out.value) ? std::ldexp(std::fabs(out.value), -53) : 0.0;
  out.bound = upward(trunc + static_cast<long double>(roundErr));
  out.certified = std::isfinite(out.value);
  out.work = modCount;
  out.backend = "ozaki-ii-scalar";
  return out;
}

void packRealImag(const std::complex<double> *z, int n, std::vector<double> &re,
                  std::vector<double> &im) {
  re.resize(static_cast<std::size_t>(n));
  im.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; i++) {
    re[static_cast<std::size_t>(i)] = z[i].real();
    im[static_cast<std::size_t>(i)] = z[i].imag();
  }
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

__attribute__((noinline, target("avx512f,fma"))) void gemmAvx512OneRow(
    int n, int k, const double *aRow, const double *b, int ldb, double *cRow) {
  int j = 0;
  for (; j + 8 <= n; j += 8) {
    __m512d acc = _mm512_setzero_pd();
    for (int t = 0; t < k; t++) {
      const __m512d bv =
          _mm512_loadu_pd(b + static_cast<std::ptrdiff_t>(t) * ldb + j);
      acc = _mm512_fmadd_pd(_mm512_set1_pd(aRow[t]), bv, acc);
    }
    _mm512_storeu_pd(cRow + j, acc);
  }
  for (; j < n; j++) {
    double acc = 0.0;
    for (int t = 0; t < k; t++) {
      acc += aRow[t] * b[static_cast<std::ptrdiff_t>(t) * ldb + j];
    }
    cRow[j] = acc;
  }
}

void gemmAvx512Rows(int m, int n, int k, const double *A, int lda, const double *B,
                    int ldb, double *C, int ldc) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (m >= 32)
#endif
  for (int i = 0; i < m; i++) {
    gemmAvx512OneRow(n, k, A + static_cast<std::ptrdiff_t>(i) * lda, B, ldb,
                     C + static_cast<std::ptrdiff_t>(i) * ldc);
  }
}
#endif

void gemmScalar(int m, int n, int k, const double *A, int lda, const double *B,
                int ldb, double *C, int ldc) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (m >= 64)
#endif
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      double acc = 0.0;
      for (int t = 0; t < k; t++) {
        acc += A[i * lda + t] * B[t * ldb + j];
      }
      C[i * ldc + j] = acc;
    }
  }
}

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
#ifdef SEAMS_HAS_RGSAFEMATH
  const auto [hs, he] = rgsafemath::two_sum_inline(a, b);
  s = hs;
  e = he;
#else
  s = a + b;
  const double a1 = s - b;
  const double b1 = s - a1;
  const double da = a - a1;
  const double db = b - b1;
  e = da + db;
#endif
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
void twoProd(double a, double b, double &hi, double &lo) {
#ifdef SEAMS_HAS_RGSAFEMATH
  const auto [ph, pe] = rgsafemath::two_prod_fma_inline(a, b);
  hi = ph;
  lo = pe;
#else
  hi = a * b;
  lo = std::fma(a, b, -hi);
#endif
}

bool rgsafemathAvailable() {
#ifdef SEAMS_HAS_RGSAFEMATH
  return true;
#else
  return false;
#endif
}

const char *rgsafemathVersion() {
#ifdef SEAMS_HAS_RGSAFEMATH
  static const std::string version = [] {
    const auto v = rgsafemath_abi_version();
    return std::to_string(v.major) + "." + std::to_string(v.minor) + "." +
           std::to_string(v.patch);
  }();
  return version.c_str();
#else
  return "disabled";
#endif
}

bool reproDotAvailable() {
#ifdef SEAMS_HAS_RGSAFEMATH
  // Full-exponent products require the extended accumulator.
  static const auto v = rgsafemath_abi_version();
  return v.major != 0 || v.minor >= 7;
#else
  return false;
#endif
}

bool verifyNoFpContraction() {
  double hi = 0.0;
  double lo = 0.0;
  const double probe = 1.0 + 0x1p-27;
  twoProd(probe, probe, hi, lo);
  const bool prodExact = hi == (1.0 + 0x1p-26) && lo == 0x1p-54;
#ifdef SEAMS_HAS_RGSAFEMATH
  return rgsafemath::verify_no_fp_contraction() && prodExact;
#else
  double s = 0.0;
  double err = 0.0;
  twoSum(1.0, 0x1p-54, s, err);
  return prodExact && s == 1.0 && err == 0x1p-54;
#endif
}

double leftSum(const double *x, int n) {
  double acc = 0.0;
  for (int i = 0; i < n; i++) {
    acc += x[i];
  }
  return acc;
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
#ifdef SEAMS_HAS_RGSAFEMATH
  citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
  if (n <= 32) {
    rgsafemath::Sum2 acc;
    for (int i = 0; i < n; i++) {
      acc.add(x[i]);
    }
    return acc.value();
  }
  return rgsafemath_sum2(x, static_cast<std::size_t>(n));
#else
  double s = x[0];
  double c = 0.0;
  for (int i = 1; i < n; i++) {
    const double v = x[i];
    const double t = s + v;
    if (std::fabs(s) >= std::fabs(v)) {
      c += (s - t) + v;
    } else {
      c += (v - t) + s;
    }
    s = t;
  }
  return s + c;
#endif
}

double reproSum(const double *x, int n) {
  if (n <= 0) {
    return 0.0;
  }
#ifdef SEAMS_HAS_RGSAFEMATH
  citeRgsafemath(seams::cite::CiteKey::DemmelNguyen2015);
  return rgsafemath_repro_sum(x, static_cast<std::size_t>(n));
#else
  double stack[64];
  std::vector<double> heap;
  double *buf = stack;
  if (n <= 64) {
    for (int i = 0; i < n; i++) {
      stack[i] = x[i];
    }
  } else {
    heap.resize(static_cast<std::size_t>(n));
    buf = heap.data();
    for (int i = 0; i < n; i++) {
      buf[i] = x[i];
    }
  }
  std::sort(buf, buf + n, [](double a, double b) {
    const bool fa = std::isfinite(a);
    const bool fb = std::isfinite(b);
    if (fa != fb) {
      return fa;
    }
    if (!fa) {
      const bool sa = std::signbit(a);
      const bool sb = std::signbit(b);
      if (sa != sb) {
        return sa;
      }
      return false;
    }
    const double aa = std::fabs(a);
    const double bb = std::fabs(b);
    if (aa < bb) {
      return true;
    }
    if (bb < aa) {
      return false;
    }
    if (a < b) {
      return true;
    }
    if (b < a) {
      return false;
    }
    return std::signbit(a) && !std::signbit(b);
  });
  double s = buf[0];
  double c = 0.0;
  for (int i = 1; i < n; i++) {
    const double v = buf[i];
    const double t = s + v;
    if (std::fabs(s) >= std::fabs(v)) {
      c += (s - t) + v;
    } else {
      c += (v - t) + s;
    }
    s = t;
  }
  return s + c;
#endif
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
  case Mode::Fp64: {
    double acc = 0.0;
    for (int i = 0; i < n; i++) {
      acc += x[i] * y[i];
    }
    return acc;
  }
  case Mode::Repro:
    return dotRepro(x, y, n).value;
  case Mode::Dot2: {
#ifdef SEAMS_HAS_RGSAFEMATH
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    if (n <= 32) {
      rgsafemath::Sum2 acc;
      for (int i = 0; i < n; i++) {
        acc.add_prod(x[i], y[i]);
      }
      return acc.value();
    }
    return rgsafemath_dot2(x, y, static_cast<std::size_t>(n));
#else
    return dotPairwiseProducts(x, y, n).value;
#endif
  }
  case Mode::OzakiII: {
#ifdef SEAMS_HAS_RGSAFEMATH
    citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
    double val = 0.0;
    const int32_t rc =
        rgsafemath_ozaki2_dot(x, y, static_cast<std::size_t>(n), &val, nullptr);
    if (rc == RGSAFEMATH_OK && std::isfinite(val)) {
      return val;
    }
#endif
    return dotOzakiII(x, y, n).value;
  }
  case Mode::OzakiI:
    return dotOzakiI(x, y, n).value;
  }
  return 0.0;
}

template <bool RealOnly>
static ComplexDot contractComplex(const std::complex<double> *a, const std::complex<double> *b,
                                  int n, Mode mode) {
  ComplexDot out{};
  out.backend = modeName(mode);
  out.certified = true;
  if (n <= 0) {
    return out;
  }

#ifdef SEAMS_HAS_RGSAFEMATH
  if (mode == Mode::Dot2) {
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    rgsafemath::Sum2 re;
    if constexpr (RealOnly) {
      for (int i = 0; i < n; ++i) {
        re.add_prod(a[i].real(), b[i].real());
        re.add_prod(a[i].imag(), b[i].imag());
      }
      out.re = re.value();
      return out;
    }
    rgsafemath::Sum2 im;
    rgsafemath::Sum2 nA;
    rgsafemath::Sum2 nB;
    double absRe = 0.0;
    double absIm = 0.0;
    double absNA = 0.0;
    double absNB = 0.0;
    int uRe = 0;
    int uIm = 0;
    int uA = 0;
    int uB = 0;
    bool exact = true;
    auto take = [&](rgsafemath::Sum2 &acc, double &absSum, int &under, double px, double py) {
      const auto prod = rgsafemath::two_prod_fma_inline(px, py);
      acc.merge(rgsafemath::Sum2(prod.hi, prod.lo));
      const double ah = std::fabs(prod.hi);
      absSum += ah;
      if (!finitePair(px, py) || !std::isfinite(prod.hi)) {
        exact = false;
      } else if (px != 0.0 && py != 0.0 && ah < 0x1p-969) {
        ++under;
        if (prod.hi == 0.0 && prod.lo == 0.0) {
          exact = false;
        }
      }
    };
    for (int i = 0; i < n; i++) {
      const double ar = a[i].real();
      const double ai = a[i].imag();
      const double br = b[i].real();
      const double bi = b[i].imag();
      take(re, absRe, uRe, ar, br);
      take(re, absRe, uRe, ai, bi);
      take(im, absIm, uIm, ai, br);
      take(im, absIm, uIm, -ar, bi);
      take(nA, absNA, uA, ar, ar);
      take(nA, absNA, uA, ai, ai);
      take(nB, absNB, uB, br, br);
      take(nB, absNB, uB, bi, bi);
    }
    const int terms = n * 2;
    bool cert = true;
    auto finish = [&](const rgsafemath::Sum2 &acc, double absSum, int under, double &value,
                      double &bound) {
      value = acc.value();
      const bool ok = exact && std::isfinite(value) && std::isfinite(absSum);
      bound = ok ? dot2Bound(terms, value, absSum,
                             static_cast<long double>(under) * 0x1p-1074L)
                 : std::numeric_limits<double>::infinity();
      return ok;
    };
    cert = finish(re, absRe, uRe, out.re, out.boundRe) && cert;
    cert = finish(im, absIm, uIm, out.im, out.boundIm) && cert;
    cert = finish(nA, absNA, uA, out.normA, out.boundNormA) && cert;
    cert = finish(nB, absNB, uB, out.normB, out.boundNormB) && cert;
    out.certified = cert;
    out.backend = "rgsafemath-dot2";
    return out;
  }
  if (mode == Mode::OzakiII || mode == Mode::Repro) {
    if (mode == Mode::OzakiII) {
      citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
    }
    const int packed = n * 2;
    double stackL[64];
    double stackR[64];
    double stackI[64];
    std::vector<double> heap;
    double *left = stackL;
    double *right = stackR;
    double *leftIm = stackI;
    if (n > 32) {
      heap.resize(static_cast<std::size_t>(packed) * (RealOnly ? 2u : 3u));
      left = heap.data();
      right = left + packed;
      leftIm = right + packed;
    }
    for (int i = 0; i < n; i++) {
      const double ar = a[i].real();
      const double ai = a[i].imag();
      const double br = b[i].real();
      const double bi = b[i].imag();
      left[i] = ar;
      left[n + i] = ai;
      right[i] = br;
      right[n + i] = bi;
      if constexpr (!RealOnly) {
        leftIm[i] = ai;
        leftIm[n + i] = -ar;
      }
    }
    if (mode == Mode::Repro) {
      // Each component rounds once, including cancellation between the
      // real and imaginary halves of the Hermitian product.
      const auto re = dotRepro(left, right, packed);
      if constexpr (RealOnly) {
        out.re = re.value;
        return out;
      }
      const auto im = dotRepro(leftIm, right, packed);
      const auto na = dotRepro(left, left, packed);
      const auto nb = dotRepro(right, right, packed);
      return {re.value, im.value, na.value, nb.value, re.bound, im.bound, na.bound,
              nb.bound, re.certified && im.certified && na.certified && nb.certified,
              re.backend};
    }
    auto oz = [&](const double *x, const double *y, double &val, double &bound) {
      val = 0.0;
      bound = std::numeric_limits<double>::infinity();
      const int32_t rc =
          rgsafemath_ozaki2_dot(x, y, static_cast<std::size_t>(packed), &val, &bound);
      return rc == RGSAFEMATH_OK && std::isfinite(val) && std::isfinite(bound);
    };
    double re = 0.0;
    double im = 0.0;
    double nA = 0.0;
    double nB = 0.0;
    double bRe = 0.0;
    double bIm = 0.0;
    double bA = 0.0;
    double bB = 0.0;
    if (oz(left, right, re, bRe) &&
        (RealOnly || (oz(leftIm, right, im, bIm) && oz(left, left, nA, bA) &&
                      oz(right, right, nB, bB)))) {
      out.re = re;
      out.im = im;
      out.normA = nA;
      out.normB = nB;
      out.boundRe = bRe;
      out.boundIm = bIm;
      out.boundNormA = bA;
      out.boundNormB = bB;
      out.certified = true;
      out.backend = "rgsafemath-ozaki-ii";
      return out;
    }
  }
#endif

  if (mode == Mode::Fp64) {
    double re = 0.0;
    double im = 0.0;
    double nA = 0.0;
    double nB = 0.0;
    double absRe = 0.0;
    double absIm = 0.0;
    double absNA = 0.0;
    double absNB = 0.0;
    for (int i = 0; i < n; i++) {
      const double ar = a[i].real();
      const double ai = a[i].imag();
      const double br = b[i].real();
      const double bi = b[i].imag();
      const double p1 = ar * br;
      const double p2 = ai * bi;
      const double q1 = ai * br;
      const double q2 = ar * bi;
      const double a1 = ar * ar;
      const double a2 = ai * ai;
      const double b1 = br * br;
      const double b2 = bi * bi;
      re += p1;
      re += p2;
      im += q1;
      im -= q2;
      nA += a1;
      nA += a2;
      nB += b1;
      nB += b2;
      absRe += std::fabs(p1) + std::fabs(p2);
      absIm += std::fabs(q1) + std::fabs(q2);
      absNA += std::fabs(a1) + std::fabs(a2);
      absNB += std::fabs(b1) + std::fabs(b2);
    }
    auto leftBound = [](int terms, double absSum) {
      if (!(absSum > 0.0) || terms <= 1) {
        return 0.0;
      }
      constexpr long double u = 0x1p-53L;
      const long double ku = static_cast<long double>(terms) * u;
      if (!(ku < 0.5L)) {
        return std::numeric_limits<double>::infinity();
      }
      long double bound = (ku / (1.0L - ku)) * static_cast<long double>(absSum);
      bound *= 1.0L + 8.0L * u;
      return upward(bound);
    };
    const int terms = n * 2;
    out.re = re;
    out.im = im;
    out.normA = nA;
    out.normB = nB;
    out.boundRe = leftBound(terms, absRe);
    out.boundIm = leftBound(terms, absIm);
    out.boundNormA = leftBound(terms, absNA);
    out.boundNormB = leftBound(terms, absNB);
    out.certified = false;
    out.backend = "fp64";
    return out;
  }

  double arS[32];
  double aiS[32];
  double brS[32];
  double biS[32];
  const double *ar = arS;
  const double *ai = aiS;
  const double *br = brS;
  const double *bi = biS;
  std::vector<double> har;
  std::vector<double> hai;
  std::vector<double> hbr;
  std::vector<double> hbi;
  if (n <= 32) {
    for (int i = 0; i < n; i++) {
      arS[i] = a[i].real();
      aiS[i] = a[i].imag();
      brS[i] = b[i].real();
      biS[i] = b[i].imag();
    }
  } else {
    packRealImag(a, n, har, hai);
    packRealImag(b, n, hbr, hbi);
    ar = har.data();
    ai = hai.data();
    br = hbr.data();
    bi = hbi.data();
  }
  const RealDot re1 = realDot(ar, br, n, mode);
  const RealDot re2 = realDot(ai, bi, n, mode);
  if constexpr (RealOnly) {
    out.re = re1.value + re2.value;
    return out;
  }
  const RealDot im1 = realDot(ai, br, n, mode);
  const RealDot im2 = realDot(ar, bi, n, mode);
  const RealDot nA1 = realDot(ar, ar, n, mode);
  const RealDot nA2 = realDot(ai, ai, n, mode);
  const RealDot nB1 = realDot(br, br, n, mode);
  const RealDot nB2 = realDot(bi, bi, n, mode);
  out.re = re1.value + re2.value;
  out.im = im1.value - im2.value;
  out.normA = nA1.value + nA2.value;
  out.normB = nB1.value + nB2.value;
  out.boundRe = upward(static_cast<long double>(re1.bound) + re2.bound +
                       0x1p-53L * std::fabs(static_cast<long double>(out.re)));
  out.boundIm = upward(static_cast<long double>(im1.bound) + im2.bound +
                       0x1p-53L * std::fabs(static_cast<long double>(out.im)));
  out.boundNormA = upward(static_cast<long double>(nA1.bound) + nA2.bound +
                          0x1p-53L * std::fabs(static_cast<long double>(out.normA)));
  out.boundNormB = upward(static_cast<long double>(nB1.bound) + nB2.bound +
                          0x1p-53L * std::fabs(static_cast<long double>(out.normB)));
  out.certified = re1.certified && re2.certified && im1.certified && im2.certified &&
                  nA1.certified && nA2.certified && nB1.certified && nB2.certified;
  out.backend = re1.backend;
  return out;
}

ComplexDot complexDot(const std::complex<double> *a, const std::complex<double> *b,
                      int n, Mode mode) {
  return contractComplex<false>(a, b, n, mode);
}

double hermitianRealValue(const std::complex<double> *a, const std::complex<double> *b,
                          int n, Mode mode) {
  return contractComplex<true>(a, b, n, mode).re;
}

Cij bondCorrelation(const std::complex<double> *a, const std::complex<double> *b,
                    int n, Mode m) {
  const ComplexDot d = complexDot(a, b, n, m);
  Cij out;
  out.backend = d.backend;
  out.certified = false;
  out.bound = std::numeric_limits<double>::infinity();
  const double prod = d.normA * d.normB;
  const double denom = std::sqrt(prod);
  out.value = d.re / denom;
  if (!(denom > 0.0) || !std::isfinite(out.value) || !d.certified) {
    return out;
  }
  const long double nA = d.normA;
  const long double nB = d.normB;
  const long double dProd =
      static_cast<long double>(d.boundNormA) * std::fabs(nB) +
      std::fabs(nA) * static_cast<long double>(d.boundNormB) +
      static_cast<long double>(d.boundNormA) * d.boundNormB;
  const long double dDen = dProd / (2.0L * static_cast<long double>(denom));
  const long double dRe = d.boundRe;
  const long double absC = std::fabs(static_cast<long double>(out.value));
  long double dc = dRe / static_cast<long double>(denom) +
                   absC * dDen / static_cast<long double>(denom);
  dc *= 1.0L + 16.0L * std::numeric_limits<long double>::epsilon();
  out.bound = upward(dc);
  out.certified = std::isfinite(out.bound);
  return out;
}

double meanOfFinite(const double *x, int n, Reduction r) {
  if (n <= 0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const auto finite = [](double value) { return std::isfinite(value); };
  const auto *firstMissing = std::find_if_not(x, x + n, finite);
  if (firstMissing == x + n) {
    return reduce(x, n, r) / static_cast<double>(n);
  }
  std::vector<double> kept;
  kept.reserve(static_cast<std::size_t>(n - 1));
  kept.insert(kept.end(), x, firstMissing);
  for (auto p = firstMissing + 1; p != x + n; ++p) {
    if (finite(*p)) {
      kept.push_back(*p);
    }
  }
  if (kept.empty()) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return reduce(kept.data(), static_cast<int>(kept.size()), r) /
         static_cast<double>(kept.size());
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

double maxBoundOf(const double *v, int count) {
  double hi = 0.0;
  if (v == nullptr || count <= 0) {
    return 0.0;
  }
  for (int i = 0; i < count; i++) {
    if (v[i] > hi) {
      hi = v[i];
    }
  }
  return hi;
}

#ifdef SEAMS_HAS_RGSAFEMATH
// Prime count rgsafemath's Ozaki-II kernel reports for inner length k.
// 2 * 53 + ceil(log2(chunk)) + 2 bits, covered by the 21-bit prime prefix.
int ozakiCoveredModuli(int k) {
  if (k <= 0) {
    return 0;
  }
  int total = 0;
  int done = 0;
  constexpr int chunkCap = 32768;
  while (done < k) {
    const int ck = std::min(k - done, chunkCap);
    const int bits = 108 + ceilLog2(ck);
    int nprimes = 6;
    if (bits <= 20) {
      nprimes = 1;
    } else if (bits <= 41) {
      nprimes = 2;
    } else if (bits <= 62) {
      nprimes = 3;
    } else if (bits <= 83) {
      nprimes = 4;
    } else if (bits <= 104) {
      nprimes = 5;
    }
    if (nprimes > total) {
      total = nprimes;
    }
    done += ck;
  }
  return total;
}

// Row strips match one gemm: A is scaled per row and B per column, and the
// C API here is built without its own thread pool.
GemmInfo gemmOzakiIIRgsafemath(int m, int n, int k, const double *A, int lda, const double *B,
                               int ldb, double *C, int ldc, double *bounds) {
  citeRgsafemath(seams::cite::CiteKey::Ozaki2026Scheme2);
  GemmInfo info{false, "rgsafemath-ozaki-ii", 0, 53, 0.0};
  if (m <= 0 || n <= 0) {
    info.ok = true;
    return info;
  }
  if (k <= 0) {
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        C[static_cast<std::ptrdiff_t>(i) * ldc + j] = 0.0;
        if (bounds != nullptr) {
          bounds[static_cast<std::ptrdiff_t>(i) * n + j] = 0.0;
        }
      }
    }
    info.ok = true;
    return info;
  }
  std::vector<double> aPack;
  std::vector<double> bPack;
  std::vector<double> cPack;
  const double *aUse = A;
  const double *bUse = B;
  double *cUse = C;
  if (lda != k) {
    aPack.resize(static_cast<std::size_t>(m) * static_cast<std::size_t>(k));
    for (int i = 0; i < m; i++) {
      for (int t = 0; t < k; t++) {
        aPack[static_cast<std::size_t>(i) * static_cast<std::size_t>(k) + static_cast<std::size_t>(t)] =
            A[static_cast<std::ptrdiff_t>(i) * lda + t];
      }
    }
    aUse = aPack.data();
  }
  if (ldb != n) {
    bPack.resize(static_cast<std::size_t>(k) * static_cast<std::size_t>(n));
    for (int t = 0; t < k; t++) {
      for (int j = 0; j < n; j++) {
        bPack[static_cast<std::size_t>(t) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] =
            B[static_cast<std::ptrdiff_t>(t) * ldb + j];
      }
    }
    bUse = bPack.data();
  }
  const bool cStrided = ldc != n;
  if (cStrided) {
    cPack.resize(static_cast<std::size_t>(m) * static_cast<std::size_t>(n));
    cUse = cPack.data();
  }
  std::atomic<int32_t> status{RGSAFEMATH_OK};
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (m >= 32 && omp_get_max_threads() > 1)
#endif
  {
    int tid = 0;
    int nt = 1;
#ifdef SEAMS_HAS_OPENMP
    tid = omp_get_thread_num();
    nt = omp_get_num_threads();
#endif
    const int i0 = static_cast<int>((static_cast<long long>(m) * tid) / nt);
    const int i1 = static_cast<int>((static_cast<long long>(m) * (tid + 1)) / nt);
    if (i1 > i0) {
      const int32_t local = rgsafemath_ozaki2_gemm(
          aUse + static_cast<std::ptrdiff_t>(i0) * k, bUse, static_cast<std::size_t>(i1 - i0),
          static_cast<std::size_t>(k), static_cast<std::size_t>(n),
          cUse + static_cast<std::ptrdiff_t>(i0) * n,
          bounds == nullptr ? nullptr : bounds + static_cast<std::ptrdiff_t>(i0) * n);
      if (local != RGSAFEMATH_OK) {
        status.store(local, std::memory_order_release);
      }
    }
  }
  if (status.load(std::memory_order_acquire) != RGSAFEMATH_OK) {
    return info;
  }
  if (cStrided) {
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        C[static_cast<std::ptrdiff_t>(i) * ldc + j] =
            cPack[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) +
                  static_cast<std::size_t>(j)];
      }
    }
  }
  info.ok = true;
  info.moduli = ozakiCoveredModuli(k);
  info.sliceWidth = 53;
  info.maxBound = maxBoundOf(bounds, m * n);
  return info;
}
#endif

void fp64Gemm(int m, int n, int k, const double *A, int lda, const double *B,
              int ldb, double *C, int ldc) {
#if defined(__x86_64__)
  if (seams::cpu::features().avx512f && seams::cpu::features().fma) {
    gemmAvx512Rows(m, n, k, A, lda, B, ldb, C, ldc);
    return;
  }
#endif
  gemmScalar(m, n, k, A, lda, B, ldb, C, ldc);
}

GemmInfo gemmOzakiII(int m, int n, int k, const double *A, int lda, const double *B,
                     int ldb, double *C, int ldc, double *bounds, Int8Backend backend) {
  GemmInfo info{false, "ozaki-ii", 0, 0, 0.0};
#ifdef SEAMS_HAS_RGSAFEMATH
  if (backend == Int8Backend::Auto) {
    const GemmInfo fast =
        gemmOzakiIIRgsafemath(m, n, k, A, lda, B, ldb, C, ldc, bounds);
    if (fast.ok) {
      return fast;
    }
  }
#endif
  const CrtTable &table = crt();
  info.moduli = table.s;
  if (m <= 0 || n <= 0 || k <= 0) {
    info.ok = true;
    return info;
  }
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
  info.maxBound = maxBoundOf(bounds, m * n);
  return info;
}

} // namespace

GemmInfo gemm(int m, int n, int k, const double *A, int lda, const double *B, int ldb,
              double *C, int ldc, Mode which, double *bounds, Int8Backend backend) {
  GemmInfo info{true, "fp64-avx512", 0, 0, 0.0};
  if (which == Mode::OzakiII) {
    return gemmOzakiII(m, n, k, A, lda, B, ldb, C, ldc, bounds, backend);
  }
  if (which == Mode::Fp64) {
    fp64Gemm(m, n, k, A, lda, B, ldb, C, ldc);
    if (bounds != nullptr) {
      std::fill(bounds, bounds + static_cast<std::ptrdiff_t>(m) * n, 0.0);
    }
    info.backend = "fp64-avx512";
    return info;
  }
  info.backend = modeName(which);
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
#ifdef SEAMS_HAS_RGSAFEMATH
  if (which == Mode::Dot2 && !bounds && lda == k && ldb == n && ldc == n) {
    citeRgsafemath(seams::cite::CiteKey::OgitaRumpOishi2005);
    if (rgsafemath_gemm_dot2(A, B, static_cast<std::size_t>(m), static_cast<std::size_t>(k),
                             static_cast<std::size_t>(n), C) == RGSAFEMATH_OK) {
      info.backend = "rgsafemath-dot2";
      return info;
    }
  }
#endif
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
  info.maxBound = maxBoundOf(bounds, m * n);
  info.ok = true;
  return info;
}

} // namespace seams::product
