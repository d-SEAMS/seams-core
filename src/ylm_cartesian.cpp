//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <cpu_features.hpp>
#include <ylm_batch.hpp>

#include <atomic>
#include <cstddef>
#include <type_traits>

#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>

#define RGSAFEMATH_LANES_EACH <ylm_lanes.hpp>
#include <rgsafemath_lanes_each.hpp>

namespace seams {

namespace cpu {
namespace {

std::atomic<bool> gSimdAllowed{true};

} // namespace

// The hook lives in a source that every build of the library compiles,
// dseams-r's vendored file list included.
void allowSimdKernels(bool allow) { gSimdAllowed.store(allow, std::memory_order_relaxed); }

bool simdKernelsAllowed() { return gSimdAllowed.load(std::memory_order_relaxed); }

} // namespace cpu

namespace ylm {

bool avx512Kernels() {
#ifdef RGSAFEMATH_LANES_X86
  const seams::cpu::Features &cpu = seams::cpu::features();
  return cpu.avx512f && cpu.avx512dq && cpu.fma && seams::cpu::simdKernelsAllowed();
#else
  return false;
#endif
}

namespace {

// Calls one kernel of ylm_lanes.hpp on the widest lanes the CPU has, or on the
// narrowest when seams::cpu::allowSimdKernels has turned the wide ones off.
template <class Avx512, class Avx2, class Narrow>
auto dispatch(const Avx512 &avx512, const Avx2 &avx2, const Narrow &narrow) {
#ifdef RGSAFEMATH_LANES_X86
  if (avx512Kernels()) {
    return avx512();
  }
  const seams::cpu::Features &cpu = seams::cpu::features();
  if (cpu.avx2 && cpu.fma && cpu.popcnt && seams::cpu::simdKernelsAllowed()) {
    return avx2();
  }
#else
  (void)avx512;
  (void)avx2;
#endif
  return narrow();
}

// Calls call with the degree and with mirror as types, for l = 3, 4 and 6.
template <class Call> void withDegree(int orderL, bool mirror, const Call &call) {
  const auto with = [&](auto degree) {
    if (mirror) {
      call(degree, std::true_type{});
    } else {
      call(degree, std::false_type{});
    }
  };
  switch (orderL) {
  case 3:
    return with(std::integral_constant<int, 3>{});
  case 4:
    return with(std::integral_constant<int, 4>{});
  case 6:
    return with(std::integral_constant<int, 6>{});
  default:
    return;
  }
}

} // namespace

#ifdef RGSAFEMATH_LANES_X86
#define SEAMS_YLM_PICK(...)                                                                        \
  dispatch([&] { return avx512::__VA_ARGS__; }, [&] { return avx2::__VA_ARGS__; },                 \
           [&] { return sse2::__VA_ARGS__; })
#else
#define SEAMS_YLM_PICK(...) dispatch(0, 0, [&] { return scalar::__VA_ARGS__; })
#endif

void ylm12AddBonds(const double *dx, const double *dy, const double *dz, int n,
                   double *qlmInterleaved, bool pairwise) noexcept {
  if (n > 0) {
    SEAMS_YLM_PICK(addBonds12(dx, dy, dz, n < 8 ? n : 8, qlmInterleaved, pairwise));
  }
}

void ylmOrders(int orderL, bool mirror, const double *dx, const double *dy, const double *dz,
               const int *offsets, int atoms, double prefactor, double *rows, int stride,
               double *ql) {
  withDegree(orderL, mirror, [&](auto degree, auto half) {
    SEAMS_YLM_PICK(orders<decltype(degree)::value, decltype(half)::value>(
        dx, dy, dz, offsets, atoms, prefactor, rows, stride, ql));
  });
}

void ylmAverages(int orderL, bool mirror, const double *rows, int stride, const int *offsets,
                 const int *cols, int begin, int end, double prefactor, double *ql) {
  withDegree(orderL, mirror, [&](auto degree, auto half) {
    SEAMS_YLM_PICK(averages<decltype(degree)::value, decltype(half)::value>(
        rows, stride, offsets, cols, begin, end, prefactor, ql));
  });
}

void ylmCorrelations(int orderL, bool mirror, const double *rows, int stride, const int *ends,
                     const int *kept, int slots, int begin, int end, double *mean) {
  withDegree(orderL, mirror, [&](auto degree, auto half) {
    SEAMS_YLM_PICK(correlations<decltype(degree)::value, decltype(half)::value>(
        rows, stride, ends, kept, slots, begin, end, mean));
  });
}

void ylmBatch(int orderL, const double *dx, const double *dy, const double *dz, int n, double *re,
              double *im) {
  withDegree(orderL, false, [&](auto degree, auto) {
    SEAMS_YLM_PICK(batch<decltype(degree)::value>(dx, dy, dz, n, re, im));
  });
}

#undef SEAMS_YLM_PICK

} // namespace ylm
} // namespace seams
