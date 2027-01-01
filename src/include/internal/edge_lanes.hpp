// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

// generic.cpp compiles this loop for each width supported by rgsafemath.
namespace gen::RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// The same lattice translation as tiltedDelta. Only gaps enter the
// fractional solve, so their origin is zero even for a translated frame.
static inline void wrapTilted(rgsafemath::lanes::Cell cell, double px, double py, double pz,
                              const double *x, const double *y, const double *z, std::size_t n,
                              double *dx, double *dy, double *dz, double *square) {
  cell.ox = cell.oy = cell.oz = 0.0;
  const WideCell wide(cell);
  for (std::size_t i = 0; i < n; i += Pack::width) {
    const int count = static_cast<int>(std::min<std::size_t>(Pack::width, n - i));
    const Pack rx = Pack(px) - load_first(x + i, count, px);
    const Pack ry = Pack(py) - load_first(y + i, count, py);
    const Pack rz = Pack(pz) - load_first(z + i, count, pz);
    Pack a = rx, b = ry, c = rz;
    wide.fractions(a, b, c);
    a = round(a);
    b = round(b);
    c = round(c);
    const Pack u = rx - (wide.lx * a + wide.xy * b + wide.xz * c);
    const Pack v = ry - (wide.ly * b + wide.yz * c);
    const Pack w = rz - wide.lz * c;
    store_first(u, dx + i, count);
    store_first(v, dy + i, count);
    store_first(w, dz + i, count);
    store_first(length2(u, v, w), square + i, count);
  }
}

} // namespace gen::RGSAFEMATH_LANES_NAME
