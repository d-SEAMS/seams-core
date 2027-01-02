The C++ header `ozaki.hpp` has no matrix product. `gemm`, `int8Gemm` and
the processor checks behind them are gone. No analysis called them. The
functions `rgsafemath_gemm_plain`, `rgsafemath_gemm_dot2`,
`rgsafemath_ozaki2_gemm` and `rgsafemath_exact_gemm` take their place.
