#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <centred.hpp>
#include <citations_registry.hpp>
#include <ozaki.hpp>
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

double seams::rows::RunningMean::value() const {
  return mean(sum_, static_cast<std::size_t>(count_));
}

namespace seams::product {
namespace {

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

} // namespace seams::product
