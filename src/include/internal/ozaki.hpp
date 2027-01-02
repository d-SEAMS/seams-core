#ifndef SEAMS_OZAKI_H_
#define SEAMS_OZAKI_H_

// Emulated products and sums for the short dots in d-SEAMS.
//
// Ozaki scheme I splits a floating-point vector into slices whose products
// are exact in FP64 (Ozaki, Ogita and Oishi, Numer. Algorithms 59, 95, 2012).
// Ozaki scheme II replaces that slicing by an integer matrix product modulo
// several coprime moduli and a Chinese-remainder reconstruction (Ozaki,
// Uchino and Imamura, Int. J. High Perform. Comput. Appl., 2026,
// doi:10.1177/10943420261467787). rgsafemath computes that one.
//
// TwoProd / TwoSum and pairwise summation are the error-free transformations
// of Dekker, Knuth, and Ogita, Rump and Oishi (SIAM J. Sci. Comput. 26,
// 2005). Pairwise summation is the reduction whose error Higham bounds by
// gamma_{ceil(log2 n)} (Accuracy and Stability of Numerical Algorithms,
// SIAM, 2002). It does not depend on a left-to-right fold.

#include <complex>
#include <cstddef>
#include <vector>

namespace seams::product {

enum class Mode {
  Fp64 = 0,
  Dot2 = 1,
  OzakiI = 2,
  OzakiII = 3,
  Repro = 4,
};

enum class Reduction {
  Left = 0,
  Pairwise = 1,
  Neumaier = 2,
  Repro = 3,
};

struct RealDot {
  double value;
  double bound;
  bool certified;
  int work;
  const char *backend;
};

struct ComplexDot {
  double re;
  double im;
  double normA;
  double normB;
  double boundRe;
  double boundIm;
  double boundNormA;
  double boundNormB;
  bool certified;
  const char *backend;
};

Mode mode();
void setMode(Mode m);
const char *modeName(Mode m);

Reduction reduction();
void setReduction(Reduction r);
const char *reductionName(Reduction r);

bool rgsafemathAvailable();
const char *rgsafemathVersion();
bool reproDotAvailable();
bool verifyNoFpContraction();

void twoSum(double a, double b, double &s, double &e);
void twoProd(double a, double b, double &hi, double &lo);

double pairwiseSum(const double *x, int n);
double neumaierSum(const double *x, int n);
double reproSum(const double *x, int n);
double leftSum(const double *x, int n);
double reduce(const double *x, int n, Reduction r);

// Compensated means retain both parts until division. Other modes divide
// the selected sum. An empty row has no mean.
double mean(const double *x, int n, Reduction r);

// Absolute error bound for pairwise summation of n finite terms whose
// absolute values sum to absSum (Higham's gamma_ceil(log2 n) bound,
// rounded upward).
double pairwiseBound(int n, long double absSum);

RealDot realDot(const double *x, const double *y, int n, Mode m);
double realDotValue(const double *x, const double *y, int n, Mode m);

ComplexDot complexDot(const std::complex<double> *a,
                      const std::complex<double> *b, int n, Mode m);

// Real part of the Hermitian product without the two norms or a certificate.
double hermitianRealValue(const std::complex<double> *a, const std::complex<double> *b,
                          int n, Mode mode);

// c = Re(a · conj(b)) / (|a| |b|), with an absolute certificate.
struct Cij {
  double value;
  double bound;
  bool certified;
  const char *backend;
};

Cij bondCorrelation(const std::complex<double> *a, const std::complex<double> *b,
                    int n, Mode m);

// Mean of the finite entries, in input order. Left matches a plain
// accumulator; pairwise and Neumaier do not depend on a chain of +=.
double meanOfFinite(const double *x, int n, Reduction r);

} // namespace seams::product

#endif
