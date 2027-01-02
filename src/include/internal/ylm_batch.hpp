#ifndef SEAMS_YLM_BATCH_H_
#define SEAMS_YLM_BATCH_H_

#include <ylm_cartesian.hpp>

namespace seams {
namespace ylm {

// The kernels here run on the lanes of rgsafemath and give the same bits on
// every width. True when the widest lanes are in use: the CPU reports AVX-512F,
// AVX-512DQ and FMA, and seams::cpu::allowSimdKernels has not turned the wide
// lanes off.
bool avx512Kernels();

// Add up to eight l = 12 bonds into one interleaved q_lm row (real, imag).
// n is 1..8. noexcept so an OpenMP caller does not treat the call as a path to
// std::terminate: the body is in another translation unit.
// Pairwise combines adjacent bonds in the same tree as product::pairwiseSum.
void ylm12AddBonds(const double *dx, const double *dy, const double *dz, int n,
                   double *qlmInterleaved, bool pairwise = false) noexcept;

// Bond-major output: component m of bond b is at b * (2 * orderL + 1) + m.
// Host only. l is 3, 4 or 6.
void ylmBatch(int orderL, const double *dx, const double *dy, const double *dz,
              int n, double *re, double *im);

// The mean harmonics of l = 3, 4 or 6 over the bonds of each atom of a block,
// and the order sqrt(prefactor * sum |q_lm|^2) of each mean. offsets has the
// ends of the atoms' rows, and dx, dy and dz start with the bond offsets[0] and
// have eight numbers after the last. A bond of length zero does not count, and
// an atom without a bond gets zeros. Atom a has its parts from
// rows[a * stride] on, real and imaginary in turn, from m = -l to 0 with mirror
// and otherwise to l. rows may be null.
void ylmOrders(int orderL, bool mirror, const double *dx, const double *dy, const double *dz,
               const int *offsets, int atoms, double prefactor, double *rows, int stride,
               double *ql);

// The order of the mean over the row of each atom and the rows of its
// neighbours, for the atoms from begin to end. offsets and cols are the list of
// the whole frame. stride is a multiple of eight.
void ylmAverages(int orderL, bool mirror, const double *rows, int stride, const int *offsets,
                 const int *cols, int begin, int end, double prefactor, double *ql);

// The mean of the correlations between the row of each atom and the rows of its
// neighbours, for the atoms from begin to end. Atom i has the neighbours
// ends[i * slots + s] with s below kept[i]. Each other slot names some atom.
void ylmCorrelations(int orderL, bool mirror, const double *rows, int stride, const int *ends,
                     const int *kept, int slots, int begin, int end, double *mean);

} // namespace ylm
} // namespace seams

#endif
