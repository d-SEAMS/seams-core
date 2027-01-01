// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

// generic.cpp compiles this loop for each width supported by rgsafemath.
namespace gen::RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// The second endpoint varies by lane. Load a whole pack before replacing
// those columns with displacements. The caller handles the incomplete pack.
static inline std::size_t wrapEdges(const rgsafemath::lanes::Cell &cell,
                                    const DeltaColumns<double> &d, std::size_t count) {
  const WideCell wide(cell);
  std::size_t i = 0;
  for (; i + Pack::width <= count; i += Pack::width) {
    Pack x = Pack::load(d.dx + i), y = Pack::load(d.dy + i), z = Pack::load(d.dz + i);
    if (wide.tilted) {
      wide.fractions(x, y, z);
    }
    wrap_step(wide, x, y, z, d.x + i, d.y + i, d.z + i, d.dx + i, d.dy + i, d.dz + i, d.r + i);
  }
  return i;
}

} // namespace gen::RGSAFEMATH_LANES_NAME
