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

// Eight atoms, four bonds each. dx, dy and dz are 4 * 8 values, bond
// slot in the outer index.
// The solid harmonics stay in SoA while the four bonds are added, then
// one blocked transpose writes atom a at rows[a * stride + 2 * m].
// l is 4 or 6. nKeep leading components are written (m = -l upward).
// The positive orders are the conjugate partners of those and are not
// stored. Returns false if any bond has zero length.
bool ylmSumRows4(int orderL, const double *dx, const double *dy,
                 const double *dz, double *rows, int stride, int nKeep);

// Eight atoms, a variable shell. dx/dy/dz are bond-major, nbonds groups
// of eight. nUsed[a] is the number of leading live bonds of atom a;
// a later slot is zero and is not summed. Writes ql[8] for l = 4 or 6.
// The sum is the same Cartesian solid harmonic as ylmSumRows4, added in
// bond order, then divided by nUsed.
bool ylmLocalQl(int orderL, const double *dx, const double *dy, const double *dz,
                int nbonds, const int *nUsed, double prefactor, double *ql);

} // namespace ylm
} // namespace seams

#endif
