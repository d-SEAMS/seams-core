// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

// The polynomials of the bond harmonics, for a double or for a pack of lanes.
// The file has no include guard: a function compiled for one set of lanes has
// to be defined with the instructions of that set in force, so ylm_lanes.hpp
// includes it inside the namespace of each set, and ylm_cartesian.hpp once for
// a double.
//
// Solid harmonics for l = 3, 4 and 6. A bond (x, y, z) of squared length
// r2 contributes Y_lm = S_lm(x, y, z) / r^l, and S_lm is a polynomial.
// Even l divides by a power of r2, so the harmonic has no square root.
// l = 3 keeps one factor 1/(r2 * sqrt(r2)).
//
// phi = atan2(x, y), so (y + i x)^m carries sin(theta)^m exp(i m phi).
// The caller passes inv = 1/r^l. A zero bond passes inv = 0 and a zero
// vector; the polynomials then contribute nothing.

template <class T>
inline void solidTerms(int orderL, T x, T y, T z, T r2, T inv, const double *norm, T *re, T *im) {
  T q0 = T(0);
  T q1 = T(0);
  T q2 = T(0);
  T q3 = T(0);
  T q4 = T(0);
  T q5 = T(0);
  T q6 = T(0);
  const T z2 = z * z;
  if (orderL == 3) {
    q0 = z * (T(5) * z2 - T(3) * r2);
    q1 = T(5) * z2 - r2;
    q2 = z;
    q3 = T(1);
  } else if (orderL == 4) {
    const T z3 = z2 * z;
    const T z4 = z2 * z2;
    const T r4 = r2 * r2;
    q0 = T(35) * z4 - T(30) * z2 * r2 + T(3) * r4;
    q1 = T(7) * z3 - T(3) * z * r2;
    q2 = T(7) * z2 - r2;
    q3 = z;
    q4 = T(1);
  } else {
    const T z3 = z2 * z;
    const T z4 = z2 * z2;
    const T z5 = z4 * z;
    const T z6 = z4 * z2;
    const T r4 = r2 * r2;
    const T r6 = r4 * r2;
    q0 = T(231) * z6 - T(315) * z4 * r2 + T(105) * z2 * r4 - T(5) * r6;
    q1 = T(33) * z5 - T(30) * z3 * r2 + T(5) * z * r4;
    q2 = T(33) * z4 - T(18) * z2 * r2 + r4;
    q3 = T(11) * z3 - T(3) * z * r2;
    q4 = T(11) * z2 - r2;
    q5 = z;
    q6 = T(1);
  }

  T q[7];
  q[0] = q0;
  q[1] = q1;
  q[2] = q2;
  q[3] = q3;
  if (orderL >= 4) {
    q[4] = q4;
  }
  if (orderL == 6) {
    q[5] = q5;
    q[6] = q6;
  }

  T pr = T(1);
  T pi = T(0);
  const T a0 = T(norm[0]) * q[0] * inv;
  re[orderL] = a0;
  im[orderL] = T(0);
  for (int m = 1; m <= orderL; ++m) {
    const T npr = pr * y - pi * x;
    const T npi = pr * x + pi * y;
    pr = npr;
    pi = npi;
    const T amp = T(norm[m]) * q[m] * inv;
    const int ineg = orderL - m;
    const int ipos = orderL + m;
    re[ineg] = amp * pr;
    im[ineg] = -amp * pi;
    const T sign = (m & 1) ? T(-1) : T(1);
    re[ipos] = sign * amp * pr;
    im[ipos] = sign * amp * pi;
  }
}

// l=12 solid harmonic over the roots of each derivative of P_12 in
// u = z^2 / r^2. A root above one half is taken from s = (x^2 + y^2) / r^2, so
// no factor loses digits next to an axis. The leading constants hold the norms.
// The roots are those of the exact polynomials at 60 digits.
template <class T> inline void ylm12Terms(T x, T y, T z, T u, T s, T invR2, T *re, T *im) {
  constexpr int orderL = 12;
  T q[13];
  q[0] =
      T(0x1.d197ecf323b08p+9) * ((((u - T(0x1.00f4f99dfe72ap-6)) * (u - T(0x1.15182c29a963ep-3))) *
                                  (u - T(0x1.6138933a94aa2p-2))) *
                                 (((T(0x1.a1061c4ac5d7cp-2) - s) * (T(0x1.75e84d4179e49p-3) - s)) *
                                  (T(0x1.2b5340a04a0cap-5) - s)));
  q[1] =
      T(-0x1.bf53e5e057130p+9) * ((((u - T(0x1.fd155bbd6d4d5p-5)) * (u - T(0x1.dd98f48da6e3ap-3))) *
                                   (u - T(0x1.e227b6541d240p-2))) *
                                  ((T(0x1.228126d8bfc03p-2) - s) * (T(0x1.758e7bdc5898fp-4) - s)));
  q[2] =
      T(0x1.8c837e8daee8ap+9) * ((((u - T(0x1.07acc99e6ac92p-6)) * (u - T(0x1.1c57eb4c2ad6ap-3))) *
                                  (u - T(0x1.6a7a107f8f9d1p-2))) *
                                 ((T(0x1.910d1677b3bacp-2) - s) * (T(0x1.493299f3dc79ep-3) - s)));
  q[3] =
      T(-0x1.43c085a6b2513p+9) * (((u - T(0x1.0c50b0780ed5bp-4)) * (u - T(0x1.f78e6d8029974p-3))) *
                                  ((u - T(0x1.fca965d9ee894p-2)) * (T(0x1.f178df59cb4c5p-3) - s)));
  q[4] =
      T(0x1.e5a0c87a0b79dp+8) * (((u - T(0x1.1e1f355bc14abp-6)) * (u - T(0x1.34b534cf8dc5ap-3))) *
                                 ((u - T(0x1.8a1a7507c3f12p-2)) * (T(0x1.57bb2f4ad79abp-2) - s)));
  q[5] =
      T(-0x1.4d235a8782f6fp+8) * (((u - T(0x1.2d01c94cb9457p-4)) * (u - T(0x1.1b2b3ac975541p-2))) *
                                  (T(0x1.bf76ce80d02b0p-2) - s));
  q[6] =
      T(0x1.9f7f07afd0ce3p+7) * (((u - T(0x1.4d771e27e05d4p-6)) * (u - T(0x1.690fb9ab32938p-3))) *
                                 (u - T(0x1.d2742bb7369a2p-2)));
  q[7] = T(-0x1.d2fa38abcce92p+6) * ((u - T(0x1.710cb0080bc5dp-4)) * (u - T(0x1.60f47af2dbaa6p-2)));
  q[8] = T(0x1.d2fa38abcce92p+5) * ((u - T(0x1.b234db8ed5204p-6)) * (u - T(0x1.dffc2ce7307d6p-3)));
  q[9] = T(-0x1.979c7f31c9e88p+4) * (u - T(0x1.0b21642c8590bp-3));
  q[10] = T(0x1.2d0a78ec3fb57p+3) * (u - T(0x1.642c8590b2164p-5));
  q[11] = T(-0x1.6316a6c8f1e7dp+1);
  q[12] = T(0x1.21edb4432cec4p-1);
  T pr = T(1);
  T pi = T(0);
  T invPow = T(1);
  for (int m = 0; m <= orderL; ++m) {
    if (m & 1) {
      invPow = invPow * invR2;
    }
    T amp = q[m] * invPow;
    if (m & 1) {
      amp = amp * z;
    }
    const int ineg = orderL - m;
    const int ipos = orderL + m;
    re[ineg] = amp * pr;
    im[ineg] = -amp * pi;
    const T sign = (m & 1) ? T(-1) : T(1);
    re[ipos] = sign * amp * pr;
    im[ipos] = sign * amp * pi;
    const T npr = pr * y - pi * x;
    const T npi = pr * x + pi * y;
    pr = npr;
    pi = npi;
  }
}
