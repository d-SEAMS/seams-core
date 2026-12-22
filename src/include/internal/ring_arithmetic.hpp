// SPDX-License-Identifier: MIT
#pragma once

#include <cmath>
#include <rgsafemath.hpp>

// Both ring joins carry the high and low words through the same sequence
// of operations. Compile these routines with FP contraction disabled.
namespace seams::rings {
using DD = rgsafemath::EftPair;
inline DD twoSum(double a, double b) { return rgsafemath::two_sum_inline(a, b); }
inline DD twoProd(double a, double b) { return rgsafemath::two_prod_fma_inline(a, b); }
using OrderedSum = rgsafemath::Sum2;

inline DD ddAdd(DD a, DD b) {
  const DD s = twoSum(a.hi, b.hi);
  const DD t = twoSum(a.lo, b.lo);
  const DD c = twoSum(s.hi, s.lo + t.hi);
  return twoSum(c.hi, c.lo + t.lo);
}

inline DD ddAdd(DD a, double b) {
  const DD s = twoSum(a.hi, b);
  return twoSum(s.hi, s.lo + a.lo);
}

inline DD ddMul(DD a, DD b) {
  const DD p = twoProd(a.hi, b.hi);
  return twoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

inline DD ddMul(DD a, double b) {
  const DD p = twoProd(a.hi, b);
  return twoSum(p.hi, p.lo + a.lo * b);
}

inline DD ddSub(DD a, DD b) {
  return ddAdd(a, DD{-b.hi, -b.lo});
}

inline DD ddDiv(DD a, double b) {
  const double q1 = a.hi / b;
  const DD p = twoProd(q1, b);
  const DD r = ddSub(a, p);
  const double q2 = (r.hi + r.lo) / b;
  return twoSum(q1, q2);
}

} // namespace seams::rings
