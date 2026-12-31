//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <cpu_features.hpp>
#include <ylm_batch.hpp>

#include <atomic>
#include <cstddef>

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

} // namespace

#ifdef RGSAFEMATH_LANES_X86
#define SEAMS_YLM_PICK(call)                                                                       \
  dispatch([&] { return avx512::call; }, [&] { return avx2::call; }, [&] { return sse2::call; })
#else
#define SEAMS_YLM_PICK(call) dispatch(0, 0, [&] { return scalar::call; })
#endif

void ylm12AddBonds(const double *dx, const double *dy, const double *dz, int n,
                   double *qlmInterleaved, bool pairwise) noexcept {
  if (n > 0) {
    SEAMS_YLM_PICK(addBonds12(dx, dy, dz, n < 8 ? n : 8, qlmInterleaved, pairwise));
  }
}

bool ylmSumRows4(int orderL, const double *dx, const double *dy, const double *dz, double *rows,
                 int stride, int nKeep) {
  if (nKeep < 1 || nKeep > 2 * orderL + 1 || stride < 2 * nKeep) {
    return false;
  }
  switch (orderL) {
  case 4:
    return SEAMS_YLM_PICK(sumRows4<4>(dx, dy, dz, rows, stride, nKeep));
  case 6:
    return SEAMS_YLM_PICK(sumRows4<6>(dx, dy, dz, rows, stride, nKeep));
  default:
    return false;
  }
}

bool ylmLocalQl(int orderL, const double *dx, const double *dy, const double *dz, int nbonds,
                const int *nUsed, double prefactor, double *ql) {
  if ((orderL != 4 && orderL != 6) || nbonds < 0 || nUsed == nullptr || ql == nullptr) {
    return false;
  }
  if (orderL == 4) {
    SEAMS_YLM_PICK(localQl<4>(dx, dy, dz, nbonds, nUsed, prefactor, ql));
  } else {
    SEAMS_YLM_PICK(localQl<6>(dx, dy, dz, nbonds, nUsed, prefactor, ql));
  }
  return true;
}

void ylmBatch(int orderL, const double *dx, const double *dy, const double *dz, int n, double *re,
              double *im) {
  switch (orderL) {
  case 3:
    return SEAMS_YLM_PICK(batch<3>(dx, dy, dz, n, re, im));
  case 4:
    return SEAMS_YLM_PICK(batch<4>(dx, dy, dz, n, re, im));
  case 6:
    return SEAMS_YLM_PICK(batch<6>(dx, dy, dz, n, re, im));
  default:
    return;
  }
}

#undef SEAMS_YLM_PICK

} // namespace ylm
} // namespace seams
