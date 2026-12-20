//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <smooth_cv.hpp>

#include <generic.hpp>
#include <neighbours.hpp>
#include <region_errors.hpp>
#include <ring_arithmetic.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <map>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

// Defined in ring_count_fast.cpp. Returns false when maxRing is outside
// 3..6 or the output cannot hold every size. A count of length at most 6
// uses this join when the search did not store the cycles. A stored frame
// adds the ring weights in double, in ring order.
bool algebraicRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                         const std::vector<double> &wcol, int maxRing,
                         std::vector<double> &out);

namespace {

// Forward-mode value with derivatives in 38 slots: the 36 bonds of a
// hexagon pair and its two ring weights.
struct Dual {
  static constexpr int kSlots = 38;
  double v = 0.0;
  std::array<double, kSlots> g{};
  Dual() = default;
  Dual(double value) : v(value) {}
  static Dual seed(double value, int slot) {
    Dual d(value);
    d.g[static_cast<std::size_t>(slot)] = 1.0;
    return d;
  }
};

Dual operator*(const Dual &a, const Dual &b) {
  Dual r(a.v * b.v);
  for (std::size_t k = 0; k < Dual::kSlots; ++k) {
    r.g[k] = a.g[k] * b.v + a.v * b.g[k];
  }
  return r;
}

Dual operator-(double a, const Dual &b) {
  Dual r(a - b.v);
  for (std::size_t k = 0; k < Dual::kSlots; ++k) {
    r.g[k] = -b.g[k];
  }
  return r;
}

// The soft form of the test in ring::basalConditions. bond[i][j] is the
// weight of the bond between member i of the first ring and member j of the
// second. For q in {0, 1} the members q + 1, q + 3, q + 5 of the second ring
// must have no bond to the first ring, and some alternate triplet of the
// first ring must be bonded one to one to the members q, q + 2, q + 4. Each
// "and" is a product and each "some" is 1 - prod (1 - term), so 0/1 weights
// give the boolean test exactly.
template <class T> T basalSoft(const T (&bond)[6][6]) {
  static constexpr int kPerm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                                      {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  T noneQ(1.0);
  for (int q = 0; q < 2; ++q) {
    T quiet(1.0);
    for (int t = 0; t < 3; ++t) {
      const int j = (q + 1 + 2 * t) % 6;
      for (int i = 0; i < 6; ++i) {
        quiet = quiet * (1.0 - bond[i][j]);
      }
    }
    T noneMatch(1.0);
    for (int p = 0; p < 2; ++p) {
      for (const auto &s : kPerm) {
        noneMatch = noneMatch * (1.0 - bond[p][q + 2 * s[0]] * bond[p + 2][q + 2 * s[1]] *
                                           bond[p + 4][q + 2 * s[2]]);
      }
    }
    noneQ = noneQ * (1.0 - quiet * (1.0 - noneMatch));
  }
  return 1.0 - noneQ;
}

template <class T>
T hexPairTerm(const smooth::Topology::HexPair &pair, const std::vector<double> &s, const T &wa,
              const T &wb, bool seedBonds) {
  T fwd[6][6];
  T rev[6][6];
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      const int e = pair.bond[static_cast<std::size_t>(6 * i + j)];
      const double weight = e < 0 ? 0.0 : s[static_cast<std::size_t>(e)];
      T b(weight);
      if constexpr (std::is_same_v<T, Dual>) {
        if (seedBonds) {
          b = Dual::seed(weight, 6 * i + j);
        }
      }
      fwd[i][j] = b;
      rev[j][i] = b;
    }
  }
  const T either = 1.0 - (1.0 - basalSoft(fwd)) * (1.0 - basalSoft(rev));
  return wa * wb * either;
}

// The orientation primitive::ringNetwork reports: lowest member first,
// toward the lesser of its two ring neighbours.
void canonicalSpan(int *begin, int *end) {
  if (end - begin <= 0) {
    return;
  }
  int *low = begin;
  for (int *p = begin + 1; p != end; ++p) {
    if (*p < *low) {
      low = p;
    }
  }
  std::rotate(begin, low, end);
  if (end - begin > 2 && *(end - 1) < *(begin + 1)) {
    std::reverse(begin + 1, end);
  }
}

double logistic(double z) {
  if (z >= 0.0) {
    return 1.0 / (1.0 + std::exp(-z));
  }
  const double e = std::exp(z);
  return e / (1.0 + e);
}

bool sizeMatches(int ringSize, int size) { return size == 0 || ringSize == size; }

// Must run before any output is written, so that an error leaves the
// caller's buffers as they were.
void requireFinite(double value, const std::vector<double> *grad) {
  const auto finite = [](double x) { return std::isfinite(x); };
  if (!finite(value) || (grad != nullptr && !std::all_of(grad->begin(), grad->end(), finite))) {
    throw std::range_error("a value or gradient is outside double range");
  }
}

// Eigenvalues of a symmetric 3x3 matrix. A vanishing off-diagonal part is
// already diagonal. Otherwise the trigonometric form of the cubic is used.
void symmetricEigenvalues(const double m[3][3], double eval[3]) {
  const double a00 = m[0][0];
  const double a01 = m[0][1];
  const double a02 = m[0][2];
  const double a11 = m[1][1];
  const double a12 = m[1][2];
  const double a22 = m[2][2];
  const double p1 = a01 * a01 + a02 * a02 + a12 * a12;
  if (!(p1 > 0.0)) {
    eval[0] = a00;
    eval[1] = a11;
    eval[2] = a22;
    return;
  }
  const double q = (a00 + a11 + a22) / 3.0;
  const double b00 = a00 - q;
  const double b11 = a11 - q;
  const double b22 = a22 - q;
  const double p = std::sqrt((b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * p1) / 6.0);
  const double c00 = b00 / p;
  const double c01 = a01 / p;
  const double c02 = a02 / p;
  const double c11 = b11 / p;
  const double c12 = a12 / p;
  const double c22 = b22 / p;
  const double detC = c00 * (c11 * c22 - c12 * c12) - c01 * (c01 * c22 - c12 * c02) +
                      c02 * (c01 * c12 - c11 * c02);
  double r = 0.5 * detC;
  if (r < -1.0) {
    r = -1.0;
  } else if (r > 1.0) {
    r = 1.0;
  }
  const double pi = std::acos(-1.0);
  const double phi = std::acos(r) / 3.0;
  eval[0] = q + 2.0 * p * std::cos(phi);
  eval[1] = q + 2.0 * p * std::cos(phi + 2.0 * pi / 3.0);
  eval[2] = 3.0 * q - eval[0] - eval[1];
}

// Scale-aware coplanar test: the out-of-plane eigenvalue against the
// largest one. A positive determinant from rounding still counts as flat.
bool gyrationIsFlat(const double g[3][3]) {
  double eval[3];
  symmetricEigenvalues(g, eval);
  const double largest = std::max(eval[0], std::max(eval[1], eval[2]));
  const double smallest = std::min(eval[0], std::min(eval[1], eval[2]));
  const double span = largest > 0.0 ? largest : 0.0;
  return !(smallest > smooth::kFlatEigenRatio * span);
}

} // namespace

namespace smooth {

void RationalSwitch::validate() const {
  const bool finite = std::isfinite(r0) && std::isfinite(d0) && std::isfinite(dOn) &&
                      std::isfinite(dMax);
  if (!finite) {
    throw std::invalid_argument("switching parameters must be finite");
  }
  if (!(r0 > 0.0)) {
    throw std::invalid_argument("r0 must be positive");
  }
  if (n > kMaxSwitchExponent || m > kMaxSwitchExponent) {
    throw std::invalid_argument("switch exponents must be at most " +
                                std::to_string(kMaxSwitchExponent));
  }
  if (n < 1 || m <= n) {
    throw std::invalid_argument("the exponents need n >= 1 and m > n");
  }
  if (!(d0 >= 0.0 && d0 <= dOn && dOn < dMax)) {
    throw std::invalid_argument("the radii need 0 <= d0 <= d_on < d_max");
  }
}

RationalSwitch makeSwitch(double r0, double d0, int n, int m, double dOn, double dMax) {
  if (m == 0 && n > std::numeric_limits<int>::max() / 2) {
    throw std::invalid_argument("m = 0 selects 2n, which is out of range for this n");
  }
  RationalSwitch sw;
  sw.r0 = r0;
  sw.d0 = d0;
  sw.n = n;
  sw.m = m == 0 ? 2 * n : m;
  sw.dOn = dOn;
  sw.dMax = dMax;
  sw.validate();
  return sw;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
double RationalSwitch::operator()(double r, double &dsdr) const {
  dsdr = 0.0;
  if (r >= dMax) {
    return 0.0;
  }
  // Horner for 1 + y + ... + y^(k-1) and its derivative. Only 0 <= y <= 1
  // is evaluated, where they are at most k and k^2.
  auto geometric = [](double y, int k, double &deriv) {
    double sum = 0.0;
    deriv = 0.0;
    for (int i = 0; i < k; ++i) {
      deriv = deriv * y + sum;
      sum = sum * y + 1.0;
    }
    return sum;
  };
  double rational = 1.0;
  double dRational = 0.0;
  const double dr = r - d0;
  if (dr >= 0.0) {
    double dn = 0.0;
    double dm = 0.0;
    if (dr <= r0) {
      const double x = dr / r0;
      const double sn = geometric(x, n, dn);
      const double sm = geometric(x, m, dm);
      rational = sn / sm;
      dRational = (dn * sm - sn * dm) / (sm * sm) / r0;
    } else {
      // Past x = 1 a power of x overflows for large exponents, so use
      // R = y^(m-n) G_n(y) / G_m(y) with y = 1 / x and G_k the geometric sum.
      const double y = r0 / dr;
      const double sn = geometric(y, n, dn);
      const double sm = geometric(y, m, dm);
      const double q = sn / sm;
      const double dq = (dn * sm - sn * dm) / (sm * sm);
      const double gap = static_cast<double>(m - n);
      const double p = std::pow(y, gap);
      rational = p * q;
      dRational = -p * (gap * q + y * dq) / dr;
    }
  }
  if (!(r > dOn)) {
    dsdr = dRational;
    return rational;
  }
  // T = 1 - u^3 (10 - 15u + 6u^2) = v^3 (1 + 3u + 6u^2) with v = 1 - u. Each
  // form is evaluated on the half where it has no cancellation, so T stays
  // in [0, 1] and is not rounded below zero next to dMax. The rational
  // factor multiplies T' before the division by the width so that a zero
  // factor stays zero.
  const double width = dMax - dOn;
  const double u = (r - dOn) / width;
  const double v = (dMax - r) / width;
  const double taper = u <= 0.5 ? 1.0 - u * u * u * (10.0 - 15.0 * u + 6.0 * u * u)
                                : v * v * v * (1.0 + 3.0 * u + 6.0 * u * u);
  dsdr = dRational * taper - rational * (30.0 * u * u * v * v) / width;
  return rational * taper;
}

int Topology::edgeOf(int i, int j) const {
  if (i < 0 || i >= nAtoms) {
    return -1;
  }
  const auto begin = adjAtom.begin() + adjOff[static_cast<std::size_t>(i)];
  const auto end = adjAtom.begin() + adjOff[static_cast<std::size_t>(i) + 1];
  const auto it = std::lower_bound(begin, end, j);
  if (it == end || *it != j) {
    return -1;
  }
  return adjEdge[static_cast<std::size_t>(it - adjAtom.begin())];
}

// sum_{k=1}^{half} degree^k. This is an upper bound on the simple paths of
// length 1..half that one root can grow, and so on the nodes the search visits.
std::int64_t pathNodeBudget(int degree, int half) {
  if (degree <= 0 || half <= 0) {
    return 0;
  }
  std::int64_t term = 1;
  std::int64_t sum = 0;
  for (int k = 0; k < half; ++k) {
    if (term > std::numeric_limits<std::int64_t>::max() / degree) {
      return std::numeric_limits<std::int64_t>::max();
    }
    term *= degree;
    if (sum > std::numeric_limits<std::int64_t>::max() - term) {
      return std::numeric_limits<std::int64_t>::max();
    }
    sum += term;
  }
  return sum;
}

std::int64_t squareBudget(std::int64_t paths) {
  if (paths <= 1) {
    return paths;
  }
  if (paths > std::numeric_limits<std::int64_t>::max() / paths) {
    return std::numeric_limits<std::int64_t>::max();
  }
  return paths * paths;
}

std::int64_t saturatingMul(std::int64_t left, std::int64_t right) {
  if (left <= 0 || right <= 0) {
    return 0;
  }
  if (left > std::numeric_limits<std::int64_t>::max() / right) {
    return std::numeric_limits<std::int64_t>::max();
  }
  return left * right;
}

// Cycles one root may store. The walk forms at most stepBudget^2 arc pairs,
// so that square bounds the cycles of one root. maxRing^2 * stepBudget
// charges each of the stepBudget path nodes maxRing vertex lists of at most
// maxRing atoms. That second number is a cap, not a bound: a dense root can
// have more cycles, and the search then refuses it. The smaller of the two
// is the limit the search names.
std::int64_t cycleStorageBudget(std::int64_t steps, int maxRing) {
  const std::int64_t pairs = squareBudget(steps);
  const std::int64_t shaped = saturatingMul(saturatingMul(maxRing, maxRing), steps);
  return shaped < pairs ? shaped : pairs;
}

// P(n, k) = n (n-1) ... (n-k+1). Saturated at the top of int64.
std::int64_t falling(int n, int k) {
  if (k < 0) {
    return 0;
  }
  if (k == 0) {
    return 1;
  }
  std::int64_t prod = 1;
  for (int i = 0; i < k; ++i) {
    const int factor = n - i;
    if (factor <= 0) {
      return 0;
    }
    if (prod > std::numeric_limits<std::int64_t>::max() / factor) {
      return std::numeric_limits<std::int64_t>::max();
    }
    prod *= factor;
  }
  return prod;
}

// Simple cycles of length 3..maxRing whose lowest vertex is adjacent to
// `degree` higher-index vertices in a clique. That is P(degree, len-1) / 2
// at each length.
std::int64_t cliqueRootCycles(int degree, int maxRing) {
  std::int64_t total = 0;
  for (int len = 3; len <= maxRing; ++len) {
    const std::int64_t paths = falling(degree, len - 1);
    const std::int64_t add =
        paths == std::numeric_limits<std::int64_t>::max() ? paths : paths / 2;
    if (total > std::numeric_limits<std::int64_t>::max() - add) {
      return std::numeric_limits<std::int64_t>::max();
    }
    total += add;
  }
  return total;
}

// Nodes a clique root grows: sum_{k=1}^{half} P(degree, k).
std::int64_t cliqueRootNodes(int degree, int half) {
  std::int64_t total = 0;
  for (int k = 1; k <= half; ++k) {
    const std::int64_t term = falling(degree, k);
    if (total > std::numeric_limits<std::int64_t>::max() - term) {
      return std::numeric_limits<std::int64_t>::max();
    }
    total += term;
  }
  return total;
}

// Visits, and paths, of the shortcut walk on one ring. A shortcut is a
// simple path of at most L-1 edges, L = floor(maxRing/2), and one ring has
// at most maxRing*(maxRing-1)/2 pairs. A chord and a length-2 path are not
// charged against this; they are one read of the neighbour rows.
std::int64_t shortcutVisitBudget(int degree, int maxRing) {
  const int reach = maxRing / 2 - 1;
  if (reach <= 0) {
    return 0;
  }
  const std::int64_t perPair = pathNodeBudget(degree, reach);
  const std::int64_t pairs = static_cast<std::int64_t>(maxRing) * (maxRing - 1) / 2;
  return saturatingMul(perPair, pairs);
}

// A path grown from the root. at[0 .. len) starts with the first step and
// ends at `end`. Interiors are at[0 .. len-1).
struct Arc {
  int first = -1;
  int end = -1;
  int len = 0;
  int at[8]{};
};

bool interiorsDisjoint(const Arc &a, const Arc &b) {
  for (int i = 0; i < a.len - 1; ++i) {
    const int v = a.at[i];
    if (v == b.end) {
      return false;
    }
    for (int j = 0; j < b.len - 1; ++j) {
      if (v == b.at[j]) {
        return false;
      }
    }
  }
  for (int j = 0; j < b.len - 1; ++j) {
    if (b.at[j] == a.end) {
      return false;
    }
  }
  return true;
}

void pushCycle(std::vector<int> &atoms, int root, const Arc &a, const Arc &b, bool odd) {
  atoms.push_back(root);
  for (int i = 0; i < a.len; ++i) {
    atoms.push_back(a.at[i]);
  }
  if (odd) {
    atoms.push_back(b.end);
  }
  for (int i = b.len - 2; i >= 0; --i) {
    atoms.push_back(b.at[i]);
  }
}

constexpr std::size_t kMaxStoredRingAtoms =
    static_cast<std::size_t>(std::numeric_limits<int>::max());

// Three-edge paths with the same endpoints form a six-ring if their two
// interior vertices are disjoint. For a fixed path, each of its two
// vertices can occupy either interior position in a conflicting path,
// with at most degree choices for the other position. The 4*degree
// bound includes the path itself. Each disjoint pair occurs twice.
bool sixRingsExceedBudget(const std::vector<Arc> &arcs, const std::vector<int> &order,
                          int degree, std::int64_t remaining) {
  const std::int64_t conflicts = 4LL * degree;
  std::size_t end = order.size();
  while (end > static_cast<std::size_t>(conflicts)) {
    const Arc &last = arcs[static_cast<std::size_t>(order[end - 1])];
    if (last.len != 3) {
      break;
    }
    std::size_t begin = end - 1;
    while (begin > 0) {
      const Arc &prev = arcs[static_cast<std::size_t>(order[begin - 1])];
      if (prev.len != 3 || prev.end != last.end) {
        break;
      }
      --begin;
    }
    const auto paths = static_cast<std::int64_t>(end - begin);
    if (paths > conflicts) {
      remaining -= saturatingMul(paths, paths - conflicts) / 2;
      if (remaining < 0) {
        return true;
      }
    }
    end = begin;
  }
  return false;
}

// Every simple cycle of length 3..maxRing, once, from its lowest-index atom.
// The two arcs are vertex-disjoint paths of length at most floor(maxRing/2).
void enumerateCycles(Topology &topo, std::vector<int> &flatOff, std::vector<int> &flatAtoms) {
  const int n = topo.nAtoms;
  const int maxRing = topo.maxRing;
  const int half = maxRing / 2;
  int degree = 0;
  for (int i = 0; i < n; ++i) {
    const int d = topo.adjOff[static_cast<std::size_t>(i) + 1] - topo.adjOff[static_cast<std::size_t>(i)];
    if (d > degree) {
      degree = d;
    }
  }
  topo.stepBudget = pathNodeBudget(degree, half);
  topo.ringBudget = cycleStorageBudget(topo.stepBudget, maxRing);
  // A clique's first root is the busiest. Its simple-path node count and
  // its closed-form cycle count are known before any arc is stored. Either
  // one past the degree-and-ring budget refuses the frame here.
  bool complete = n >= 2 && degree == n - 1;
  for (int i = 0; i < n && complete; ++i) {
    const int d =
        topo.adjOff[static_cast<std::size_t>(i) + 1] - topo.adjOff[static_cast<std::size_t>(i)];
    complete = d == n - 1;
  }
  if (complete) {
    const std::int64_t nodes = cliqueRootNodes(degree, half);
    if (nodes > topo.stepBudget) {
      throw std::length_error("smooth collective-variable ring search exceeded " +
                              std::to_string(topo.stepBudget) + " steps");
    }
    const std::int64_t cycles = cliqueRootCycles(degree, maxRing);
    if (cycles > topo.ringBudget) {
      throw std::length_error("smooth collective-variable ring search exceeded " +
                              std::to_string(topo.ringBudget) + " rings");
    }
  }
  topo.maxRootSteps = 0;
  topo.maxRootStepAtom = -1;
  topo.maxRootRings = 0;
  topo.maxRootRingAtom = -1;
  flatOff.assign(1, 0);
  flatAtoms.clear();

  std::vector<Arc> arcs;
  std::vector<int> stack;
  std::vector<char> on(static_cast<std::size_t>(n), 0);
  auto fail = [&](bool rings, std::int64_t limit, int root) {
    throw std::length_error("smooth collective-variable ring search exceeded " +
                            std::to_string(limit) + (rings ? " rings at root " : " steps at root ") +
                            std::to_string(root));
  };
  for (int root = 0; root < n; ++root) {
    arcs.clear();
    std::int64_t steps = 0;
    const auto grow = [&](auto &&self, int node, int depth) -> void {
      if (++steps > topo.stepBudget) {
        topo.maxRootSteps = steps;
        topo.maxRootStepAtom = root;
        fail(false, topo.stepBudget, root);
      }
      if (depth > 5) {
        return;
      }
      Arc arc;
      arc.len = depth;
      arc.first = stack.front();
      arc.end = node;
      for (int i = 0; i < 5; ++i) {
        if (i < depth) {
          arc.at[i] = stack[static_cast<std::size_t>(i)];
        }
      }
      arcs.push_back(arc);
      if (depth == half || depth == 5) {
        return;
      }
      for (int a = topo.adjOff[static_cast<std::size_t>(node)];
           a < topo.adjOff[static_cast<std::size_t>(node) + 1]; ++a) {
        const int v = topo.adjAtom[static_cast<std::size_t>(a)];
        if (v <= root || on[static_cast<std::size_t>(v)] != 0) {
          continue;
        }
        on[static_cast<std::size_t>(v)] = 1;
        stack.push_back(v);
        self(self, v, depth + 1);
        stack.pop_back();
        on[static_cast<std::size_t>(v)] = 0;
      }
    };
    for (int a = topo.adjOff[static_cast<std::size_t>(root)];
         a < topo.adjOff[static_cast<std::size_t>(root) + 1]; ++a) {
      const int v = topo.adjAtom[static_cast<std::size_t>(a)];
      if (v <= root) {
        continue;
      }
      stack.clear();
      stack.push_back(v);
      on[static_cast<std::size_t>(v)] = 1;
      grow(grow, v, 1);
      on[static_cast<std::size_t>(v)] = 0;
    }
    if (steps > topo.maxRootSteps) {
      topo.maxRootSteps = steps;
      topo.maxRootStepAtom = root;
    }
    std::vector<int> order(arcs.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) {
      const Arc &a = arcs[static_cast<std::size_t>(i)];
      const Arc &b = arcs[static_cast<std::size_t>(j)];
      if (a.len != b.len) {
        return a.len < b.len;
      }
      if (a.end != b.end) {
        return a.end < b.end;
      }
      return a.first < b.first;
    });
    // Preserve the first refusal, including its root and diagnostic. A
    // frame-wide offset overflow can take precedence over the root limit.
    if (maxRing == 6 &&
        topo.ringBudget <= static_cast<std::int64_t>((kMaxStoredRingAtoms - flatAtoms.size()) / 6) &&
        sixRingsExceedBudget(arcs, order, degree, topo.ringBudget)) {
      topo.maxRootRings = static_cast<int>(topo.ringBudget);
      topo.maxRootRingAtom = root;
      fail(true, topo.ringBudget, root);
    }
    int born = 0;
    auto emit = [&](const Arc &a, const Arc &b, bool odd) {
      if (static_cast<std::int64_t>(born) >= topo.ringBudget) {
        topo.maxRootRings = born;
        topo.maxRootRingAtom = root;
        fail(true, topo.ringBudget, root);
      }
      // The budget is per root, and ring offsets are int across the frame.
      if (flatAtoms.size() > kMaxStoredRingAtoms - static_cast<std::size_t>(maxRing)) {
        throw std::length_error("smooth collective-variable ring search exceeded " +
                                std::to_string(kMaxStoredRingAtoms) + " stored ring atoms");
      }
      pushCycle(flatAtoms, root, a, b, odd);
      flatOff.push_back(static_cast<int>(flatAtoms.size()));
      ++born;
    };
    for (std::size_t g = 0; g < order.size();) {
      const Arc &head = arcs[static_cast<std::size_t>(order[g])];
      std::size_t g1 = g + 1;
      while (g1 < order.size()) {
        const Arc &next = arcs[static_cast<std::size_t>(order[g1])];
        if (next.len != head.len || next.end != head.end) {
          break;
        }
        ++g1;
      }
      const int len = head.len;
      if (len >= 2 && 2 * len <= maxRing) {
        for (std::size_t i = g; i < g1; ++i) {
          const Arc &a = arcs[static_cast<std::size_t>(order[i])];
          for (std::size_t j = i + 1; j < g1; ++j) {
            const Arc &b = arcs[static_cast<std::size_t>(order[j])];
            if (a.first < b.first && interiorsDisjoint(a, b)) {
              emit(a, b, false);
            }
          }
        }
      }
      g = g1;
    }
    for (int len = 1; len <= half && 2 * len + 1 <= maxRing; ++len) {
      std::size_t begin = 0;
      while (begin < order.size() && arcs[static_cast<std::size_t>(order[begin])].len < len) {
        ++begin;
      }
      std::size_t span = begin;
      while (span < order.size() && arcs[static_cast<std::size_t>(order[span])].len == len) {
        ++span;
      }
      for (std::size_t g = begin; g < span;) {
        const int u = arcs[static_cast<std::size_t>(order[g])].end;
        std::size_t g1 = g + 1;
        while (g1 < span && arcs[static_cast<std::size_t>(order[g1])].end == u) {
          ++g1;
        }
        for (std::size_t h = g1; h < span;) {
          const int v = arcs[static_cast<std::size_t>(order[h])].end;
          std::size_t h1 = h + 1;
          while (h1 < span && arcs[static_cast<std::size_t>(order[h1])].end == v) {
            ++h1;
          }
          if (topo.edgeOf(u, v) >= 0) {
            for (std::size_t i = g; i < g1; ++i) {
              const Arc &a = arcs[static_cast<std::size_t>(order[i])];
              for (std::size_t j = h; j < h1; ++j) {
                const Arc &b = arcs[static_cast<std::size_t>(order[j])];
                if (!interiorsDisjoint(a, b)) {
                  continue;
                }
                if (a.first < b.first) {
                  emit(a, b, true);
                } else if (b.first < a.first) {
                  emit(b, a, true);
                }
              }
            }
          }
          h = h1;
        }
        g = g1;
      }
    }
    if (born > topo.maxRootRings) {
      topo.maxRootRings = born;
      topo.maxRootRingAtom = root;
    }
  }
}

// Shortcuts of one ring, in the same neighbour order as a stored walk.
// fn(edges, nedges) sees each simple path shorter than the ring separation.
// A chord and a length-2 path are not charged. A longer path is charged
// against visitBudget, which is one ring's degree-and-ring limit.
template <class Fn>
void eachShortcut(const Topology &topo, const int *ring, int k, std::vector<char> &onPath,
                  std::int64_t visitBudget, Fn &&fn) {
  std::vector<int> path;
  std::int64_t steps = 0;
  std::int64_t recorded = 0;
  bool stop = false;
  auto emit = [&](const int *edges, int nedges) {
    if (stop) {
      return;
    }
    using Result = std::invoke_result_t<Fn &, const int *, int>;
    if constexpr (std::is_same_v<Result, bool>) {
      stop = !fn(edges, nedges);
    } else {
      fn(edges, nedges);
    }
  };
  for (int pa = 0; pa < k && !stop; ++pa) {
      for (int pb = pa + 1; pb < k && !stop; ++pb) {
      const int d = std::min(pb - pa, k - (pb - pa));
      if (d < 2) {
        continue;
      }
      const int from = ring[pa];
      const int goal = ring[pb];
      const int limit = d - 1;
      if (d <= 3) {
        onPath[static_cast<std::size_t>(from)] = 1;
        for (int a = topo.adjOff[static_cast<std::size_t>(from)];
             a < topo.adjOff[static_cast<std::size_t>(from) + 1] && !stop; ++a) {
          const int v = topo.adjAtom[static_cast<std::size_t>(a)];
          const int e = topo.adjEdge[static_cast<std::size_t>(a)];
          if (onPath[static_cast<std::size_t>(v)] != 0) {
            continue;
          }
          if (v == goal) {
            emit(&e, 1);
            continue;
          }
          if (d < 3) {
            continue;
          }
          onPath[static_cast<std::size_t>(v)] = 1;
          for (int b = topo.adjOff[static_cast<std::size_t>(v)];
               b < topo.adjOff[static_cast<std::size_t>(v) + 1]; ++b) {
            const int w = topo.adjAtom[static_cast<std::size_t>(b)];
            if (onPath[static_cast<std::size_t>(w)] != 0 || w != goal) {
              continue;
            }
            const int pair[2] = {e, topo.adjEdge[static_cast<std::size_t>(b)]};
            emit(pair, 2);
            if (stop) {
              break;
            }
          }
          onPath[static_cast<std::size_t>(v)] = 0;
        }
        onPath[static_cast<std::size_t>(from)] = 0;
        continue;
      }
      path.clear();
      onPath[static_cast<std::size_t>(from)] = 1;
      auto walk = [&](auto &&self, int u) -> void {
        for (int a = topo.adjOff[static_cast<std::size_t>(u)];
             a < topo.adjOff[static_cast<std::size_t>(u) + 1]; ++a) {
          const int v = topo.adjAtom[static_cast<std::size_t>(a)];
          const int edge = topo.adjEdge[static_cast<std::size_t>(a)];
          if (++steps > visitBudget) {
            throw std::length_error("smooth collective-variable shortcut search exceeded " +
                                    std::to_string(visitBudget) + " steps");
          }
          if (onPath[static_cast<std::size_t>(v)] != 0) {
            continue;
          }
          if (v == goal) {
            if (++recorded > visitBudget) {
              throw std::length_error("smooth collective-variable shortcut search exceeded " +
                                      std::to_string(visitBudget) + " paths");
            }
            std::vector<int> found = path;
            found.push_back(edge);
            emit(found.data(), static_cast<int>(found.size()));
            continue;
          }
          if (static_cast<int>(path.size()) + 1 < limit) {
            onPath[static_cast<std::size_t>(v)] = 1;
            path.push_back(edge);
            self(self, v);
            path.pop_back();
            onPath[static_cast<std::size_t>(v)] = 0;
          }
        }
      };
      walk(walk, from);
      onPath[static_cast<std::size_t>(from)] = 0;
    }
  }
}

Topology buildTopology(const std::vector<std::vector<int>> &rows, int maxRing) {
  if (maxRing < 3 || maxRing > 10) {
    throw std::invalid_argument("max_ring must be from 3 to 10");
  }
  Topology topo;
  topo.nAtoms = static_cast<int>(rows.size());
  topo.maxRing = maxRing;
  const int n = topo.nAtoms;

  std::vector<std::vector<int>> nbrs(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const auto &row = rows[static_cast<std::size_t>(i)];
    for (std::size_t k = 1; k < row.size(); ++k) {
      const int j = row[k];
      if (j < 0 || j >= n || j == i) {
        throw std::invalid_argument("a neighbour row names an atom outside the graph");
      }
      nbrs[static_cast<std::size_t>(i)].push_back(j);
    }
  }
  for (int i = 0; i < n; ++i) {
    auto &row = nbrs[static_cast<std::size_t>(i)];
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
  }
  for (int i = 0; i < n; ++i) {
    for (const int j : nbrs[static_cast<std::size_t>(i)]) {
      const auto &back = nbrs[static_cast<std::size_t>(j)];
      if (!std::binary_search(back.begin(), back.end(), i)) {
        throw std::invalid_argument("neighbour rows are not symmetric");
      }
      if (i < j) {
        topo.edges.push_back({i, j});
      }
    }
  }
  topo.adjOff.assign(static_cast<std::size_t>(n) + 1, 0);
  for (int i = 0; i < n; ++i) {
    topo.adjOff[static_cast<std::size_t>(i) + 1] =
        topo.adjOff[static_cast<std::size_t>(i)] +
        static_cast<int>(nbrs[static_cast<std::size_t>(i)].size());
  }
  topo.adjAtom.resize(static_cast<std::size_t>(topo.adjOff.back()));
  topo.adjEdge.assign(topo.adjAtom.size(), -1);
  for (int i = 0; i < n; ++i) {
    std::copy(nbrs[static_cast<std::size_t>(i)].begin(), nbrs[static_cast<std::size_t>(i)].end(),
              topo.adjAtom.begin() + topo.adjOff[static_cast<std::size_t>(i)]);
  }
  for (int e = 0; e < static_cast<int>(topo.edges.size()); ++e) {
    const auto [i, j] = topo.edges[static_cast<std::size_t>(e)];
    for (const auto [a, b] : {std::pair<int, int>{i, j}, std::pair<int, int>{j, i}}) {
      const auto begin = topo.adjAtom.begin() + topo.adjOff[static_cast<std::size_t>(a)];
      const auto end = topo.adjAtom.begin() + topo.adjOff[static_cast<std::size_t>(a) + 1];
      const auto it = std::lower_bound(begin, end, b);
      topo.adjEdge[static_cast<std::size_t>(it - topo.adjAtom.begin())] = e;
    }
  }

  std::vector<int> flatOff;
  std::vector<int> flatAtoms;
  try {
    enumerateCycles(topo, flatOff, flatAtoms);
  } catch (const std::length_error &ex) {
    if (maxRing > 6) {
      throw;
    }
    topo.summed = true;
    topo.refusal = ex.what();
    return topo;
  }
  const int nRaw = flatOff.empty() ? 0 : static_cast<int>(flatOff.size()) - 1;
  for (int raw = 0; raw < nRaw; ++raw) {
    const int begin = flatOff[static_cast<std::size_t>(raw)];
    const int end = flatOff[static_cast<std::size_t>(raw + 1)];
    if (end - begin >= 3) {
      canonicalSpan(flatAtoms.data() + begin, flatAtoms.data() + end);
    }
  }
  std::vector<int> order(static_cast<std::size_t>(std::max(nRaw, 0)));
  std::iota(order.begin(), order.end(), 0);
  auto atomsOf = [&](int raw) {
    const int begin = flatOff[static_cast<std::size_t>(raw)];
    const int end = flatOff[static_cast<std::size_t>(raw + 1)];
    return std::pair<const int *, const int *>{flatAtoms.data() + begin,
                                               flatAtoms.data() + end};
  };
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    const auto [ab, ae] = atomsOf(a);
    const auto [bb, be] = atomsOf(b);
    const auto as = ae - ab;
    const auto bs = be - bb;
    if (as != bs) {
      return as < bs;
    }
    return std::lexicographical_compare(ab, ae, bb, be);
  });
  // Compact the sorted indices in place. The retained spans give the
  // exact storage needed for both vertex and edge lists.
  std::size_t retained = 0;
  std::size_t storedAtoms = 0;
  for (const int raw : order) {
    const auto [b, e] = atomsOf(raw);
    if (e - b < 3) {
      continue;
    }
    if (retained > 0) {
      const auto [pb, pe] = atomsOf(order[retained - 1]);
      if (pe - pb == e - b && std::equal(b, e, pb)) {
        continue;
      }
    }
    order[retained++] = raw;
    storedAtoms += static_cast<std::size_t>(e - b);
  }
  order.resize(retained);
  topo.ringAtoms.reserve(storedAtoms);
  topo.ringEdges.reserve(storedAtoms);
  topo.ringOff.reserve(retained + 1);

  int degree = 0;
  for (int i = 0; i < n; ++i) {
    const int d =
        topo.adjOff[static_cast<std::size_t>(i) + 1] - topo.adjOff[static_cast<std::size_t>(i)];
    if (d > degree) {
      degree = d;
    }
  }
  const std::int64_t shortcutLimit = shortcutVisitBudget(degree, maxRing);
  std::vector<char> onPath(static_cast<std::size_t>(n), 0);
  for (const int raw : order) {
    const auto span = atomsOf(raw);
    const int *ring = span.first;
    const int k = static_cast<int>(span.second - span.first);
    for (int t = 0; t < k; ++t) {
      topo.ringAtoms.push_back(ring[t]);
      topo.ringEdges.push_back(topo.edgeOf(ring[t], ring[(t + 1) % k]));
    }
    topo.ringOff.push_back(static_cast<int>(topo.ringAtoms.size()));
    // Rings of length at most 6 have no shortcut longer than two edges.
    // A longer ring's shortcut walk is bounded per ring and is not stored.
    if (maxRing > 6) {
      eachShortcut(topo, ring, k, onPath, shortcutLimit, [](const int *, int) {});
    }
  }

  return topo;
}

int maxDegree(const Topology &topo) {
  int degree = 0;
  for (int i = 0; i < topo.nAtoms; ++i) {
    const int d =
        topo.adjOff[static_cast<std::size_t>(i) + 1] - topo.adjOff[static_cast<std::size_t>(i)];
    if (d > degree) {
      degree = d;
    }
  }
  return degree;
}

std::vector<Topology::HexPair> hexPairsOf(const Topology &topo, const std::vector<double> &s) {
  std::vector<Topology::HexPair> out;
  if (topo.maxRing < 6 || s.size() != topo.edges.size()) {
    return out;
  }
  const int n = topo.nAtoms;
  // Partners are the open hexagons that share an alternating triplet,
  // indexed by vertex pair. A ring with a zero bond weight is left out:
  // the switch and its first two derivatives are zero there, so the pair
  // does not move the value or the position gradient. The same index runs
  // at every frame size.
  std::vector<int> hexes;
  for (int r = 0; r < topo.ringCount(); ++r) {
    if (topo.ringSize(r) != 6) {
      continue;
    }
    // Each bond is tested, not their product: a product of nonzero weights
    // can underflow to 0, and the index must follow the zero pattern alone.
    bool open = true;
    const int begin = topo.ringOff[static_cast<std::size_t>(r)];
    const int end = topo.ringOff[static_cast<std::size_t>(r) + 1];
    for (int t = begin; t < end && open; ++t) {
      open = s[static_cast<std::size_t>(topo.ringEdges[static_cast<std::size_t>(t)])] != 0.0;
    }
    if (open) {
      hexes.push_back(r);
    }
  }
    struct Ref {
      std::uint64_t key = 0;
      int z = 0;
      int hex = 0;
    };
    std::vector<Ref> refs;
    std::vector<int> slotBegin;
    std::vector<std::uint64_t> slotKey;
    std::vector<int> slotOf;
    {
      const auto pairKey = [](int a, int b) {
        if (a > b) {
          std::swap(a, b);
        }
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) |
               static_cast<std::uint32_t>(b);
      };
      refs.reserve(hexes.size() * 6);
      for (const int h : hexes) {
        const int *v = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(h)];
        for (int side = 0; side < 2; ++side) {
          const int t0 = v[side];
          const int t1 = v[side + 2];
          const int t2 = v[side + 4];
          refs.push_back(Ref{pairKey(t0, t1), t2, h});
          refs.push_back(Ref{pairKey(t1, t2), t0, h});
          refs.push_back(Ref{pairKey(t2, t0), t1, h});
        }
      }
      std::sort(refs.begin(), refs.end(), [](const Ref &a, const Ref &b) {
        if (a.key != b.key) {
          return a.key < b.key;
        }
        if (a.z != b.z) {
          return a.z < b.z;
        }
        return a.hex < b.hex;
      });
      std::size_t cap = 1;
      while (cap < refs.size() * 2 + 1) {
        cap <<= 1;
      }
      slotOf.assign(cap, -1);
      slotKey.reserve(refs.size() / 3 + 1);
      slotBegin.reserve(refs.size() / 3 + 1);
      for (int i = 0; i < static_cast<int>(refs.size());) {
        int j = i + 1;
        while (j < static_cast<int>(refs.size()) && refs[static_cast<std::size_t>(j)].key == refs[static_cast<std::size_t>(i)].key) {
          ++j;
        }
        const std::uint64_t key = refs[static_cast<std::size_t>(i)].key;
        std::size_t bit = key;
        bit ^= bit >> 30;
        bit *= 0xbf58476d1ce4e5b9ULL;
        bit ^= bit >> 27;
        bit *= 0x94d049bb133111ebULL;
        bit ^= bit >> 31;
        std::size_t at = bit & (cap - 1);
        while (slotOf[at] >= 0) {
          at = (at + 1) & (cap - 1);
        }
        slotOf[at] = static_cast<int>(slotKey.size());
        slotKey.push_back(key);
        slotBegin.push_back(i);
        slotBegin.push_back(j);
        i = j;
      }
    }
    static constexpr int kPerm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                                        {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    auto reachable = [](const std::array<int, 36> &bond, bool transpose) {
      auto at = [&](int i, int j) {
        return transpose ? bond[static_cast<std::size_t>(6 * j + i)]
                         : bond[static_cast<std::size_t>(6 * i + j)];
      };
      for (int q = 0; q < 2; ++q) {
        for (int p = 0; p < 2; ++p) {
          for (const auto &perm : kPerm) {
            if (at(p, q + 2 * perm[0]) >= 0 && at(p + 2, q + 2 * perm[1]) >= 0 &&
                at(p + 4, q + 2 * perm[2]) >= 0) {
              return true;
            }
          }
        }
      }
      return false;
    };
    const auto findSlot = [&](std::uint64_t key) {
      std::size_t bit = key;
      bit ^= bit >> 30;
      bit *= 0xbf58476d1ce4e5b9ULL;
      bit ^= bit >> 27;
      bit *= 0x94d049bb133111ebULL;
      bit ^= bit >> 31;
      std::size_t at = bit & (slotOf.size() - 1);
      while (slotOf[at] >= 0 && slotKey[static_cast<std::size_t>(slotOf[at])] != key) {
        at = (at + 1) & (slotOf.size() - 1);
      }
      return slotOf[at];
    };
    std::vector<char> onA(static_cast<std::size_t>(n), 0);
    std::vector<int> stamp(static_cast<std::size_t>(std::max(topo.ringCount(), 0)), -1);
    std::vector<int> partners;
    for (const int a : hexes) {
      const int *ra = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(a)];
      partners.clear();
      {
        for (int i = 0; i < 6; ++i) {
          onA[static_cast<std::size_t>(ra[i])] = 1;
        }
        const auto pairKey = [](int p, int q) {
          if (p > q) {
            std::swap(p, q);
          }
          return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(p)) << 32) |
                 static_cast<std::uint32_t>(q);
        };
        for (int side = 0; side < 2; ++side) {
          const int t0 = ra[side];
          const int t1 = ra[side + 2];
          const int t2 = ra[side + 4];
          for (int ix = topo.adjOff[static_cast<std::size_t>(t0)];
               ix < topo.adjOff[static_cast<std::size_t>(t0) + 1]; ++ix) {
            const int x = topo.adjAtom[static_cast<std::size_t>(ix)];
            if (onA[static_cast<std::size_t>(x)] != 0) {
              continue;
            }
            for (int iy = topo.adjOff[static_cast<std::size_t>(t1)];
                 iy < topo.adjOff[static_cast<std::size_t>(t1) + 1]; ++iy) {
              const int y = topo.adjAtom[static_cast<std::size_t>(iy)];
              if (y == x || onA[static_cast<std::size_t>(y)] != 0) {
                continue;
              }
              const int slot = findSlot(pairKey(x, y));
              if (slot < 0) {
                continue;
              }
              const int from = slotBegin[static_cast<std::size_t>(2 * slot)];
              const int to = slotBegin[static_cast<std::size_t>(2 * slot + 1)];
              for (int iz = topo.adjOff[static_cast<std::size_t>(t2)];
                   iz < topo.adjOff[static_cast<std::size_t>(t2) + 1]; ++iz) {
                const int z = topo.adjAtom[static_cast<std::size_t>(iz)];
                if (z == x || z == y || onA[static_cast<std::size_t>(z)] != 0) {
                  continue;
                }
                const auto first = refs.begin() + from;
                const auto last = refs.begin() + to;
                const auto it = std::lower_bound(
                    first, last, z, [](const Ref &ref, int zz) { return ref.z < zz; });
                for (auto hit = it; hit != last && hit->z == z; ++hit) {
                  const int b = hit->hex;
                  if (b <= a || stamp[static_cast<std::size_t>(b)] == a) {
                    continue;
                  }
                  const int *rb = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(b)];
                  bool disjoint = true;
                  for (int j = 0; j < 6; ++j) {
                    if (onA[static_cast<std::size_t>(rb[j])] != 0) {
                      disjoint = false;
                      break;
                    }
                  }
                  stamp[static_cast<std::size_t>(b)] = a;
                  if (disjoint) {
                    partners.push_back(b);
                  }
                }
              }
            }
          }
        }
        std::sort(partners.begin(), partners.end());
        for (int i = 0; i < 6; ++i) {
          onA[static_cast<std::size_t>(ra[i])] = 0;
        }
      }
      for (const int b : partners) {
        const int *rb = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(b)];
        Topology::HexPair pair;
        pair.a = a;
        pair.b = b;
        for (int i = 0; i < 6; ++i) {
          for (int j = 0; j < 6; ++j) {
            pair.bond[static_cast<std::size_t>(6 * i + j)] = topo.edgeOf(ra[i], rb[j]);
          }
        }
        if (reachable(pair.bond, false) || reachable(pair.bond, true)) {
          out.push_back(pair);
        }
      }
    }
  return out;
}

void indexHexPairs(Topology &topo, const std::vector<double> &s) {
  topo.hexPairs = hexPairsOf(topo, s);
}

namespace {

template <typename Visit>
void eachRingWeight(const Topology &topo, const std::vector<double> &s, Visit visit) {
  std::vector<char> onPath(static_cast<std::size_t>(std::max(topo.nAtoms, 0)), 0);
  const std::int64_t shortcutLimit = shortcutVisitBudget(maxDegree(topo), topo.maxRing);
  for (int r = 0; r < topo.ringCount(); ++r) {
    double bonds = 1.0;
    for (int t = topo.ringOff[static_cast<std::size_t>(r)];
         t < topo.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      bonds *= s[static_cast<std::size_t>(topo.ringEdges[static_cast<std::size_t>(t)])];
    }
    if (bonds == 0.0) {
      visit(r, 0.0);
      continue;
    }
    double open = 1.0;
    const int *ring = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(r)];
    const int k = topo.ringSize(r);
    eachShortcut(topo, ring, k, onPath, shortcutLimit, [&](const int *edges, int nedges) -> bool {
      if (open == 0.0) {
        return false;
      }
      double through = 1.0;
      for (int q = 0; q < nedges; ++q) {
        through *= s[static_cast<std::size_t>(edges[q])];
      }
      open *= 1.0 - through;
      return open != 0.0;
    });
    visit(r, bonds * open);
  }
}

std::vector<double> storedRingSums(const Topology &topo, const std::vector<double> &s) {
  // Each size and the total see the same ordered weights as the gradient
  // path. Summing rounded subtotals would change the all-size result.
  std::vector<seams::rings::OrderedSum> sums(static_cast<std::size_t>(topo.maxRing) + 1);
  eachRingWeight(topo, s, [&](int r, double weight) {
    sums[0].add(weight);
    sums[static_cast<std::size_t>(topo.ringSize(r))].add(weight);
  });
  std::vector<double> values(sums.size());
  for (std::size_t k = 0; k < sums.size(); ++k) {
    values[k] = sums[k].value();
  }
  return values;
}

} // namespace

std::vector<double> ringWeights(const Topology &topo, const std::vector<double> &s) {
  std::vector<double> w(static_cast<std::size_t>(topo.ringCount()));
  eachRingWeight(topo, s, [&](int r, double weight) {
    w[static_cast<std::size_t>(r)] = weight;
  });
  return w;
}

namespace {

// A count of length 3 to 6 is the neighbourhood join. The only caller asks
// for at most 6, which that join answers.
std::vector<double> ringCountSums(const Topology &topo,
                                  const std::vector<double> &weight,
                                  int maxRing) {
  const int n = topo.nAtoms;
  std::vector<double> out(static_cast<std::size_t>(std::max(maxRing, 0)) + 1,
                          0.0);
  if (n < 3 || maxRing < 3) {
    return out;
  }
  std::vector<int> off(static_cast<std::size_t>(n) + 1, 0);
  std::vector<int> col;
  std::vector<double> wcol;
  col.reserve(weight.size() * 2);
  wcol.reserve(weight.size() * 2);
  for (int i = 0; i < n; ++i) {
    for (int a = topo.adjOff[static_cast<std::size_t>(i)];
         a < topo.adjOff[static_cast<std::size_t>(i) + 1]; ++a) {
      const double w = weight[static_cast<std::size_t>(
          topo.adjEdge[static_cast<std::size_t>(a)])];
      if (w != 0.0) {
        col.push_back(topo.adjAtom[static_cast<std::size_t>(a)]);
        wcol.push_back(w);
      }
    }
    off[static_cast<std::size_t>(i) + 1] = static_cast<int>(col.size());
  }
  if (!algebraicRingCounts(n, off, col, wcol, maxRing, out)) {
    throw std::logic_error("ring count sums need a ring length of 3 to 6, got " +
                           std::to_string(maxRing));
  }
  return out;
}

void refuseStoredRings(const Topology &topo) {
  if (!topo.refusal.empty()) {
    throw std::length_error(topo.refusal);
  }
  throw std::length_error("smooth collective-variable ring search exceeded " +
                          std::to_string(topo.ringBudget) + " rings");
}


// prefix[k] * suffix[k] is the product of every factor but factor k.
void leaveOneOut(const std::vector<double> &factors, std::vector<double> &out) {
  const std::size_t n = factors.size();
  out.assign(n, 1.0);
  double run = 1.0;
  for (std::size_t k = 0; k < n; ++k) {
    out[k] = run;
    run *= factors[k];
  }
  run = 1.0;
  for (std::size_t k = n; k-- > 0;) {
    out[k] *= run;
    run *= factors[k];
  }
}

} // namespace

void ringWeightsAdjoint(const Topology &topo, const std::vector<double> &s,
                        const std::vector<double> &wbar, std::vector<double> &sbar) {
  std::vector<double> factors;
  std::vector<double> others;
  std::vector<double> pathOthers;
  std::vector<double> edgeOthers;
  std::vector<std::vector<int>> paths;
  std::vector<char> onPath(static_cast<std::size_t>(std::max(topo.nAtoms, 0)), 0);
  const std::int64_t shortcutLimit = shortcutVisitBudget(maxDegree(topo), topo.maxRing);
  for (int r = 0; r < topo.ringCount(); ++r) {
    const double gbar = wbar[static_cast<std::size_t>(r)];
    if (gbar == 0.0) {
      continue;
    }
    const int r0 = topo.ringOff[static_cast<std::size_t>(r)];
    const int r1 = topo.ringOff[static_cast<std::size_t>(r) + 1];
    factors.clear();
    for (int t = r0; t < r1; ++t) {
      factors.push_back(s[static_cast<std::size_t>(topo.ringEdges[static_cast<std::size_t>(t)])]);
    }
    leaveOneOut(factors, others);
    const double bonds = others.front() * factors.front();
    paths.clear();
    const int *ring = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(r)];
    eachShortcut(topo, ring, topo.ringSize(r), onPath, shortcutLimit,
                 [&](const int *edges, int nedges) {
                   paths.emplace_back(edges, edges + nedges);
                 });
    factors.clear();
    for (const auto &path : paths) {
      double prod = 1.0;
      for (const int edge : path) {
        prod *= s[static_cast<std::size_t>(edge)];
      }
      factors.push_back(1.0 - prod);
    }
    leaveOneOut(factors, pathOthers);
    const double open = factors.empty() ? 1.0 : pathOthers.front() * factors.front();
    for (int t = r0; t < r1; ++t) {
      sbar[static_cast<std::size_t>(topo.ringEdges[static_cast<std::size_t>(t)])] +=
          gbar * open * others[static_cast<std::size_t>(t - r0)];
    }
    if (bonds == 0.0) {
      continue;
    }
    for (int p = 0; p < static_cast<int>(paths.size()); ++p) {
      const double dPath = -gbar * bonds * pathOthers[static_cast<std::size_t>(p)];
      if (dPath == 0.0) {
        continue;
      }
      const auto &path = paths[static_cast<std::size_t>(p)];
      factors.clear();
      for (const int edge : path) {
        factors.push_back(s[static_cast<std::size_t>(edge)]);
      }
      leaveOneOut(factors, edgeOthers);
      for (int q = 0; q < static_cast<int>(path.size()); ++q) {
        sbar[static_cast<std::size_t>(path[static_cast<std::size_t>(q)])] +=
            dPath * edgeOthers[static_cast<std::size_t>(q)];
      }
    }
  }
}

double hexBasalPairs(const Topology &topo, const std::vector<double> &s,
                     const std::vector<double> &w, std::vector<double> *sbar,
                     std::vector<double> *wbar) {
  double total = 0.0;
  for (const auto &pair : topo.hexPairs) {
    const double wa = w[static_cast<std::size_t>(pair.a)];
    const double wb = w[static_cast<std::size_t>(pair.b)];
    if (sbar == nullptr || wbar == nullptr) {
      if (wa != 0.0 && wb != 0.0) {
        total += hexPairTerm<double>(pair, s, wa, wb, false);
      }
      continue;
    }
    const Dual term =
        hexPairTerm<Dual>(pair, s, Dual::seed(wa, 36), Dual::seed(wb, 37), true);
    total += term.v;
    for (int k = 0; k < 36; ++k) {
      const int e = pair.bond[static_cast<std::size_t>(k)];
      if (e >= 0) {
        (*sbar)[static_cast<std::size_t>(e)] += term.g[static_cast<std::size_t>(k)];
      }
    }
    (*wbar)[static_cast<std::size_t>(pair.a)] += term.g[36];
    (*wbar)[static_cast<std::size_t>(pair.b)] += term.g[37];
  }
  return total;
}

BasalDirs basalDirections(const Topology::HexPair &pair, const std::vector<double> &s) {
  Dual fwd[6][6];
  Dual rev[6][6];
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      const int e = pair.bond[static_cast<std::size_t>(6 * i + j)];
      const double weight = e < 0 ? 0.0 : s[static_cast<std::size_t>(e)];
      const Dual b = e < 0 ? Dual(weight) : Dual::seed(weight, 6 * i + j);
      fwd[i][j] = b;
      rev[j][i] = b;
    }
  }
  const Dual f = basalSoft(fwd);
  const Dual r = basalSoft(rev);
  const Dual either = 1.0 - (1.0 - f) * (1.0 - r);
  BasalDirs out;
  out.fwd = f.v;
  out.rev = r.v;
  out.either = either.v;
  for (int k = 0; k < 36; ++k) {
    out.dfwd[static_cast<std::size_t>(k)] = f.g[static_cast<std::size_t>(k)];
    out.drev[static_cast<std::size_t>(k)] = r.g[static_cast<std::size_t>(k)];
    out.deither[static_cast<std::size_t>(k)] = either.g[static_cast<std::size_t>(k)];
  }
  return out;
}

std::vector<double> ringParticipation(const Topology &topo, const std::vector<double> &w,
                                      int size) {
  std::vector<double> none(static_cast<std::size_t>(topo.nAtoms), 1.0);
  for (int r = 0; r < topo.ringCount(); ++r) {
    if (!sizeMatches(topo.ringSize(r), size)) {
      continue;
    }
    for (int t = topo.ringOff[static_cast<std::size_t>(r)];
         t < topo.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      none[static_cast<std::size_t>(topo.ringAtoms[static_cast<std::size_t>(t)])] *=
          1.0 - w[static_cast<std::size_t>(r)];
    }
  }
  for (double &p : none) {
    p = 1.0 - p;
  }
  return none;
}

void ringParticipationAdjoint(const Topology &topo, const std::vector<double> &w, int size,
                              const std::vector<double> &pbar, std::vector<double> &wbar) {
  std::vector<std::vector<int>> through(static_cast<std::size_t>(topo.nAtoms));
  for (int r = 0; r < topo.ringCount(); ++r) {
    if (!sizeMatches(topo.ringSize(r), size)) {
      continue;
    }
    for (int t = topo.ringOff[static_cast<std::size_t>(r)];
         t < topo.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      through[static_cast<std::size_t>(topo.ringAtoms[static_cast<std::size_t>(t)])].push_back(r);
    }
  }
  std::vector<double> factors;
  std::vector<double> others;
  for (int i = 0; i < topo.nAtoms; ++i) {
    const double g = pbar[static_cast<std::size_t>(i)];
    const auto &rings = through[static_cast<std::size_t>(i)];
    if (g == 0.0 || rings.empty()) {
      continue;
    }
    factors.clear();
    for (const int r : rings) {
      factors.push_back(1.0 - w[static_cast<std::size_t>(r)]);
    }
    leaveOneOut(factors, others);
    for (std::size_t k = 0; k < rings.size(); ++k) {
      wbar[static_cast<std::size_t>(rings[k])] += g * others[k];
    }
  }
}

Workspace::Workspace(const RationalSwitch &sw, int maxRing) : sw_(sw), maxRing_(maxRing) {
  sw_.validate();
  if (maxRing < 3 || maxRing > 10) {
    throw std::invalid_argument("max_ring must be from 3 to 10");
  }
}

void Workspace::rebuild(const Cloud &cloud, std::vector<int> selected, double skin) {
  if (!std::isfinite(skin) || skin < 0.0) {
    throw std::invalid_argument("skin must be finite and not negative");
  }
  const gen::FracBox box = gen::makeFracBox(cloud);
  if (!box.ok) {
    throw std::invalid_argument("the cell has no volume");
  }
  const double listCutoff = sw_.dMax + skin;
  if (!(listCutoff < box.halfMin)) {
    throw std::invalid_argument("d_max + skin must be below half the narrowest cell width");
  }
  const int n = cloud.nop;
  std::vector<int> mask(static_cast<std::size_t>(n), 0);
  for (const int i : selected) {
    if (i < 0 || i >= n) {
      throw std::invalid_argument("a selected atom is outside the frame");
    }
    mask[static_cast<std::size_t>(i)] = 1;
  }
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    rows[static_cast<std::size_t>(i)].push_back(i);
  }
  if (!selected.empty()) {
    linkcell::PairCsr csr;
    nneigh::linkcellCutoffCsr(cloud, listCutoff, false, {true, true, true}, mask, 1, csr);
    for (int i = 0; i < n; ++i) {
      for (auto k = csr.offsets[static_cast<std::size_t>(i)];
           k < csr.offsets[static_cast<std::size_t>(i) + 1]; ++k) {
        rows[static_cast<std::size_t>(i)].push_back(
            static_cast<int>(csr.cols[static_cast<std::size_t>(k)]));
      }
    }
  }
  Topology topo = buildTopology(rows, maxRing_);
  reference_.resize(3 * static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    reference_[3 * static_cast<std::size_t>(i)] = p.x;
    reference_[3 * static_cast<std::size_t>(i) + 1] = p.y;
    reference_[3 * static_cast<std::size_t>(i) + 2] = p.z;
  }
  topo_ = std::move(topo);
  selected_ = std::move(selected);
  types_.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    types_[static_cast<std::size_t>(i)] = cloud.pts[static_cast<std::size_t>(i)].type;
  }
  box_ = cloud.box;
  boxLow_ = cloud.boxLow;
  skin_ = skin;
  built_ = true;
  sumsReady_ = false;
  sumBy_.clear();
  sumAt_.clear();
  cage_ = CageIndex{};
  hexZero_.clear();
  edgeWeights(cloud);
}

bool Workspace::stale(const Cloud &cloud) const {
  if (!built_ || cloud.nop != topo_.nAtoms || cloud.box != box_ || cloud.boxLow != boxLow_ ||
      types_.size() != static_cast<std::size_t>(cloud.nop)) {
    return true;
  }
  for (int i = 0; i < cloud.nop; ++i) {
    if (cloud.pts[static_cast<std::size_t>(i)].type != types_[static_cast<std::size_t>(i)]) {
      return true;
    }
  }
  const gen::FracBox box = gen::makeFracBox(cloud);
  const double limit = 0.25 * skin_ * skin_;
  for (const int i : selected_) {
    const auto &p = cloud.pts[static_cast<std::size_t>(i)];
    const double *r = reference_.data() + 3 * static_cast<std::size_t>(i);
    const auto d = gen::exactDelta(box, p.x, p.y, p.z, r[0], r[1], r[2]);
    if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] > limit) {
      return true;
    }
  }
  return false;
}

void Workspace::checkKind(Kind kind, int arg) const {
  const bool size = arg == 0 || (arg >= 3 && arg <= maxRing_);
  switch (kind) {
  case Kind::RingCount:
  case Kind::RingAtoms:
    if (!size) {
      throw std::invalid_argument("the ring size must be 0 or from 3 to max_ring");
    }
    return;
  case Kind::HexBasalPairs:
    if (arg != 0 || maxRing_ < 6) {
      throw std::invalid_argument("hexagon pairs take arg 0 and need max_ring >= 6");
    }
    return;
  case Kind::GyrationRg2:
  case Kind::GyrationVolume:
  case Kind::GyrationE2:
    if (!(arg == -1 || size)) {
      throw std::invalid_argument("gyration weights are -1, 0 or a ring size up to max_ring");
    }
    return;
  case Kind::State:
    if (arg < 0 || arg >= stateCount()) {
      throw std::invalid_argument("no state with that index");
    }
    return;
  case Kind::PrismStacks:
    if (!size) {
      throw std::invalid_argument("prism stacks take arg 0 or a ring size from 3 to max_ring");
    }
    return;
  case Kind::CageLabel:
    if (arg < 0 || arg > 3) {
      throw std::invalid_argument("a cage label is 0, 1, 2 or 3");
    }
    return;
  case Kind::EquatorCount:
    if (arg != 0) {
      throw std::invalid_argument("the equatorial count takes arg 0");
    }
    return;
  }
  throw std::invalid_argument("unknown collective variable kind");
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
void Workspace::edgeWeights(const Cloud &cloud) {
  const gen::FracBox box = gen::makeFracBox(cloud);
  const std::size_t ne = topo_.edges.size();
  s_.assign(ne, 0.0);
  ds_.assign(ne, 0.0);
  unit_.assign(ne, {0.0, 0.0, 0.0});
  for (std::size_t e = 0; e < ne; ++e) {
    const auto &pi = cloud.pts[static_cast<std::size_t>(topo_.edges[e][0])];
    const auto &pj = cloud.pts[static_cast<std::size_t>(topo_.edges[e][1])];
    const auto d = gen::exactDelta(box, pj.x, pj.y, pj.z, pi.x, pi.y, pi.z);
    const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    double dsdr = 0.0;
    s_[e] = sw_(r, dsdr);
    ds_[e] = dsdr;
    if (r > 0.0) {
      unit_[e] = {d[0] / r, d[1] / r, d[2] / r};
    }
  }
}

std::size_t Workspace::hexPairCount() const {
  bool current = hexZero_.size() == s_.size();
  for (std::size_t e = 0; e < s_.size() && current; ++e) {
    current = (s_[e] == 0.0) == (hexZero_[e] != 0);
  }
  return current ? topo_.hexPairs.size() : hexPairsOf(topo_, s_).size();
}

void Workspace::refreshHexPairs() {
  bool changed = hexZero_.size() != s_.size();
  for (std::size_t e = 0; e < s_.size() && !changed; ++e) {
    changed = (s_[e] == 0.0) != (hexZero_[e] != 0);
  }
  if (!changed) {
    return;
  }
  // The key is stored last, so a throw while indexing leaves it unmatched.
  hexZero_.clear();
  cage_ = CageIndex{};
  indexHexPairs(topo_, s_);
  hexZero_.assign(s_.size(), 0);
  for (std::size_t e = 0; e < s_.size(); ++e) {
    hexZero_[e] = s_[e] == 0.0 ? 1 : 0;
  }
}

void Workspace::edgesToAtoms(const std::vector<double> &sbar, std::vector<double> &grad) const {
  for (std::size_t e = 0; e < topo_.edges.size(); ++e) {
    const double g = sbar[e] * ds_[e];
    if (g == 0.0) {
      continue;
    }
    const std::size_t i = 3 * static_cast<std::size_t>(topo_.edges[e][0]);
    const std::size_t j = 3 * static_cast<std::size_t>(topo_.edges[e][1]);
    for (std::size_t k = 0; k < 3; ++k) {
      grad[j + k] += g * unit_[e][k];
      grad[i + k] -= g * unit_[e][k];
    }
  }
}

double Workspace::gyration(const Cloud &cloud, GyrationTerm term, int arg,
                           std::vector<double> *grad) {
  const int n = topo_.nAtoms;
  std::vector<double> weight(static_cast<std::size_t>(n), 0.0);
  std::vector<double> w;
  std::vector<double> participation;
  if (arg >= 0) {
    if (topo_.summed) {
      refuseStoredRings(topo_);
    }
    w = ringWeights(topo_, s_);
    participation = ringParticipation(topo_, w, arg);
  }
  for (const int i : selected_) {
    weight[static_cast<std::size_t>(i)] =
        arg >= 0 ? participation[static_cast<std::size_t>(i)] : 1.0;
  }
  if (selected_.empty()) {
    return 0.0;
  }
  // Unwrap along graph bonds; a component the graph does not reach is placed
  // by the minimum image of its first atom from the first selected atom. Both
  // images are Euclidean: a bond may outgrow the Smith ball by the skin
  // before the list goes stale, and a placement is any distance.
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::vector<std::array<double, 3>> u(static_cast<std::size_t>(n));
  std::vector<char> seen(static_cast<std::size_t>(n), 0);
  const auto &origin = cloud.pts[static_cast<std::size_t>(selected_.front())];
  std::vector<int> queue;
  for (const int start : selected_) {
    if (seen[static_cast<std::size_t>(start)] != 0) {
      continue;
    }
    const auto &ps = cloud.pts[static_cast<std::size_t>(start)];
    const auto d0 = gen::exactDelta(box, ps.x, ps.y, ps.z, origin.x, origin.y, origin.z);
    u[static_cast<std::size_t>(start)] = {origin.x + d0[0], origin.y + d0[1], origin.z + d0[2]};
    seen[static_cast<std::size_t>(start)] = 1;
    queue.assign(1, start);
    for (std::size_t head = 0; head < queue.size(); ++head) {
      const int a = queue[head];
      const auto &pa = cloud.pts[static_cast<std::size_t>(a)];
      for (int x = topo_.adjOff[static_cast<std::size_t>(a)];
           x < topo_.adjOff[static_cast<std::size_t>(a) + 1]; ++x) {
        const int b = topo_.adjAtom[static_cast<std::size_t>(x)];
        if (seen[static_cast<std::size_t>(b)] != 0) {
          continue;
        }
        const auto &pb = cloud.pts[static_cast<std::size_t>(b)];
        const auto d = gen::exactDelta(box, pb.x, pb.y, pb.z, pa.x, pa.y, pa.z);
        const auto &ua = u[static_cast<std::size_t>(a)];
        u[static_cast<std::size_t>(b)] = {ua[0] + d[0], ua[1] + d[1], ua[2] + d[2]};
        seen[static_cast<std::size_t>(b)] = 1;
        queue.push_back(b);
      }
    }
  }
  double total = 0.0;
  std::array<double, 3> c{0.0, 0.0, 0.0};
  for (const int i : selected_) {
    const double wi = weight[static_cast<std::size_t>(i)];
    total += wi;
    for (std::size_t k = 0; k < 3; ++k) {
      c[k] += wi * u[static_cast<std::size_t>(i)][k];
    }
  }
  if (!(total > 0.0)) {
    return 0.0;
  }
  for (double &ck : c) {
    ck /= total;
  }
  double g[3][3] = {};
  for (const int i : selected_) {
    const double wi = weight[static_cast<std::size_t>(i)];
    const auto &ui = u[static_cast<std::size_t>(i)];
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        g[a][b] += wi * (ui[static_cast<std::size_t>(a)] - c[static_cast<std::size_t>(a)]) *
                   (ui[static_cast<std::size_t>(b)] - c[static_cast<std::size_t>(b)]);
      }
    }
  }
  for (auto &row : g) {
    for (double &x : row) {
      x /= total;
    }
  }
  const double rg2 = g[0][0] + g[1][1] + g[2][2];
  const double cof[3][3] = {{g[1][1] * g[2][2] - g[1][2] * g[2][1],
                             g[0][2] * g[2][1] - g[0][1] * g[2][2],
                             g[0][1] * g[1][2] - g[0][2] * g[1][1]},
                            {g[1][2] * g[2][0] - g[1][0] * g[2][2],
                             g[0][0] * g[2][2] - g[0][2] * g[2][0],
                             g[0][2] * g[1][0] - g[0][0] * g[1][2]},
                            {g[1][0] * g[2][1] - g[1][1] * g[2][0],
                             g[0][1] * g[2][0] - g[0][0] * g[2][1],
                             g[0][0] * g[1][1] - g[0][1] * g[1][0]}};
  const double det = g[0][0] * cof[0][0] + g[0][1] * cof[1][0] + g[0][2] * cof[2][0];
  // A uniform solid ellipsoid with semi-axes a, b, c has gyration
  // eigenvalues a^2/5, b^2/5, c^2/5, so its volume is this multiple of
  // sqrt(det G).
  const double kEllipsoid = 4.0 * 3.14159265358979323846 / 3.0 * std::pow(5.0, 1.5);
  // Coplanar within kFlatEigenRatio, including a determinant that rounds
  // positive. The volume and its gradient are then the flat-cluster value 0.
  const bool flat = term == GyrationTerm::Volume && gyrationIsFlat(g);
  const double vol =
      term == GyrationTerm::Volume && !flat && det > 0.0 ? kEllipsoid * std::sqrt(det) : 0.0;
  // e2 is the sum of the pairwise eigenvalue products. It is a polynomial,
  // so a zero eigenvalue leaves a finite value and a finite gradient. On a
  // plane it is the product of the two in-plane eigenvalues.
  const double e2 = g[0][0] * g[1][1] + g[0][0] * g[2][2] + g[1][1] * g[2][2] -
                    g[0][1] * g[0][1] - g[0][2] * g[0][2] - g[1][2] * g[1][2];
  const double result =
      term == GyrationTerm::Rg2 ? rg2 : term == GyrationTerm::Volume ? vol : e2;
  if (grad == nullptr || (term == GyrationTerm::Volume && (flat || !(det > 0.0)))) {
    return result;
  }
  std::vector<double> wbar(static_cast<std::size_t>(n), 0.0);
  for (const int i : selected_) {
    const double wi = weight[static_cast<std::size_t>(i)];
    const auto &ui = u[static_cast<std::size_t>(i)];
    const double x[3] = {ui[0] - c[0], ui[1] - c[1], ui[2] - c[2]};
    double *gi = grad->data() + 3 * static_cast<std::size_t>(i);
    if (term == GyrationTerm::Rg2) {
      for (int k = 0; k < 3; ++k) {
        gi[k] += 2.0 * wi * x[k] / total;
      }
      wbar[static_cast<std::size_t>(i)] = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - rg2) / total;
    } else if (term == GyrationTerm::Volume) {
      double gx[3];
      for (int a = 0; a < 3; ++a) {
        gx[a] = (cof[a][0] * x[0] + cof[a][1] * x[1] + cof[a][2] * x[2]) / det;
      }
      for (int k = 0; k < 3; ++k) {
        gi[k] += vol * wi * gx[k] / total;
      }
      wbar[static_cast<std::size_t>(i)] =
          0.5 * vol * (x[0] * gx[0] + x[1] * gx[1] + x[2] * gx[2] - 3.0) / total;
    } else {
      // q = (tr G) x - G x. Then de2 = (2 w / W) q · du and
      // de2/dw = (x · q - 2 e2) / W.
      const double yG0 = g[0][0] * x[0] + g[0][1] * x[1] + g[0][2] * x[2];
      const double yG1 = g[1][0] * x[0] + g[1][1] * x[1] + g[1][2] * x[2];
      const double yG2 = g[2][0] * x[0] + g[2][1] * x[1] + g[2][2] * x[2];
      const double q0 = rg2 * x[0] - yG0;
      const double q1 = rg2 * x[1] - yG1;
      const double q2 = rg2 * x[2] - yG2;
      gi[0] += 2.0 * wi * q0 / total;
      gi[1] += 2.0 * wi * q1 / total;
      gi[2] += 2.0 * wi * q2 / total;
      wbar[static_cast<std::size_t>(i)] =
          (x[0] * q0 + x[1] * q1 + x[2] * q2 - 2.0 * e2) / total;
    }
  }
  if (arg >= 0) {
    std::vector<double> ringBar(w.size(), 0.0);
    ringParticipationAdjoint(topo_, w, arg, wbar, ringBar);
    std::vector<double> sbar(s_.size(), 0.0);
    ringWeightsAdjoint(topo_, s_, ringBar, sbar);
    edgesToAtoms(sbar, *grad);
  }
  return result;
}

double Workspace::channel(const Cloud &cloud, Kind kind, int arg, std::vector<double> *grad) {
  if (grad != nullptr) {
    grad->assign(3 * static_cast<std::size_t>(cloud.nop), 0.0);
  }
  if (kind == Kind::GyrationRg2 || kind == Kind::GyrationVolume || kind == Kind::GyrationE2) {
    const GyrationTerm term = kind == Kind::GyrationRg2       ? GyrationTerm::Rg2
                              : kind == Kind::GyrationVolume ? GyrationTerm::Volume
                                                             : GyrationTerm::E2;
    return gyration(cloud, term, arg, grad);
  }
  if (kind == Kind::RingCount && grad == nullptr) {
    if (!sumsReady_ || sumAt_ != s_) {
      auto totals = topo_.summed ? ringCountSums(topo_, s_, maxRing_) : storedRingSums(topo_, s_);
      sumAt_ = s_;
      sumBy_ = std::move(totals);
      sumsReady_ = true;
    }
    return sumBy_[static_cast<std::size_t>(arg)];
  }
  if (topo_.summed) {
    refuseStoredRings(topo_);
  }
  const std::vector<double> w = ringWeights(topo_, s_);
  std::vector<double> wbar(grad ? w.size() : 0, 0.0);
  std::vector<double> sbar(grad ? s_.size() : 0, 0.0);
  double total = 0.0;
  if (kind == Kind::RingCount) {
    // Keep the order of the stored weights for both values and gradients.
    seams::rings::OrderedSum sum;
    for (int r = 0; r < topo_.ringCount(); ++r) {
      if (!sizeMatches(topo_.ringSize(r), arg)) {
        continue;
      }
      sum.add(w[static_cast<std::size_t>(r)]);
      wbar[static_cast<std::size_t>(r)] = 1.0;
    }
    total = sum.value();
  } else if (kind == Kind::RingAtoms) {
    const auto p = ringParticipation(topo_, w, arg);
    std::vector<double> pbar(grad ? p.size() : 0, 0.0);
    seams::rings::OrderedSum sum;
    for (const int i : selected_) {
      sum.add(p[static_cast<std::size_t>(i)]);
      if (grad) {
        pbar[static_cast<std::size_t>(i)] = 1.0;
      }
    }
    total = sum.value();
    if (grad != nullptr) {
      ringParticipationAdjoint(topo_, w, arg, pbar, wbar);
    }
  } else if (kind == Kind::HexBasalPairs) {
    refreshHexPairs();
    total = hexBasalPairs(topo_, s_, w, grad != nullptr ? &sbar : nullptr,
                          grad != nullptr ? &wbar : nullptr);
  } else if (kind == Kind::PrismStacks || kind == Kind::CageLabel || kind == Kind::EquatorCount) {
    refreshHexPairs();
    total = cageValue(kind, arg, w, grad != nullptr ? &sbar : nullptr,
                      grad != nullptr ? &wbar : nullptr);
  }
  if (grad != nullptr) {
    ringWeightsAdjoint(topo_, s_, wbar, sbar);
    edgesToAtoms(sbar, *grad);
  }
  return total;
}

void Workspace::addClause(int state, Kind kind, int arg, double threshold, double width,
                          bool above) {
  if (state < 0 || state > stateCount()) {
    throw std::invalid_argument("a clause opens the next state or extends an existing one");
  }
  if (!std::isfinite(threshold) || !std::isfinite(width) || width < 0.0) {
    throw std::invalid_argument("threshold and width must be finite, width not negative");
  }
  if (kind == Kind::State) {
    if (arg < 0 || arg >= state) {
      throw std::invalid_argument("a state clause refers to an earlier state");
    }
  } else {
    checkKind(kind, arg);
    if (!(width > 0.0)) {
      throw std::invalid_argument("width must be positive");
    }
  }
  if (state == stateCount()) {
    states_.emplace_back();
  }
  states_[static_cast<std::size_t>(state)].push_back({kind, arg, threshold, width, above});
}

void Workspace::stateValues(const Cloud &cloud, std::vector<double> &chi,
                            std::vector<std::vector<double>> *grads) {
  const std::size_t dim = 3 * static_cast<std::size_t>(cloud.nop);
  std::map<std::pair<int, int>, std::pair<double, std::vector<double>>> cache;
  chi.assign(states_.size(), 0.0);
  if (grads != nullptr) {
    grads->assign(states_.size(), std::vector<double>(dim, 0.0));
  }
  std::vector<double> factors;
  std::vector<double> slopes;
  std::vector<double> others;
  for (std::size_t k = 0; k < states_.size(); ++k) {
    const auto &clauses = states_[k];
    factors.clear();
    slopes.clear();
    std::vector<const std::vector<double> *> sources;
    for (const auto &clause : clauses) {
      double v = 0.0;
      const std::vector<double> *source = nullptr;
      if (clause.kind == Kind::State) {
        v = chi[static_cast<std::size_t>(clause.arg)];
        if (grads != nullptr) {
          source = &(*grads)[static_cast<std::size_t>(clause.arg)];
        }
      } else {
        const auto key = std::make_pair(static_cast<int>(clause.kind), clause.arg);
        auto it = cache.find(key);
        if (it == cache.end()) {
          std::vector<double> g;
          const double val =
              channel(cloud, clause.kind, clause.arg, grads != nullptr ? &g : nullptr);
          it = cache.emplace(key, std::make_pair(val, std::move(g))).first;
        }
        v = it->second.first;
        source = grads != nullptr ? &it->second.second : nullptr;
      }
      double f = 0.0;
      double slope = 0.0;
      if (clause.width == 0.0) {
        f = clause.above ? v : 1.0 - v;
        slope = clause.above ? 1.0 : -1.0;
      } else {
        const double sig = logistic((v - clause.threshold) / clause.width);
        const double dsig = sig * (1.0 - sig) / clause.width;
        f = clause.above ? sig : 1.0 - sig;
        slope = clause.above ? dsig : -dsig;
      }
      factors.push_back(f);
      slopes.push_back(slope);
      sources.push_back(source);
    }
    leaveOneOut(factors, others);
    chi[k] = factors.empty() ? 1.0 : others.front() * factors.front();
    if (grads != nullptr) {
      auto &out = (*grads)[k];
      for (std::size_t c = 0; c < factors.size(); ++c) {
        const double scale = others[c] * slopes[c];
        if (scale == 0.0 || sources[c] == nullptr) {
          continue;
        }
        const auto &src = *sources[c];
        for (std::size_t d = 0; d < dim; ++d) {
          out[d] += scale * src[d];
        }
      }
    }
  }
}

double Workspace::value(const Cloud &cloud, Kind kind, int arg, double *grad) {
  checkKind(kind, arg);
  edgeWeights(cloud);
  const std::size_t dim = 3 * static_cast<std::size_t>(cloud.nop);
  if (kind == Kind::State) {
    std::vector<double> chi;
    std::vector<std::vector<double>> grads;
    stateValues(cloud, chi, grad != nullptr ? &grads : nullptr);
    const auto k = static_cast<std::size_t>(arg);
    requireFinite(chi[k], grad != nullptr ? &grads[k] : nullptr);
    if (grad != nullptr) {
      std::copy(grads[k].begin(), grads[k].end(), grad);
    }
    return chi[k];
  }
  std::vector<double> g;
  const double v = channel(cloud, kind, arg, grad != nullptr ? &g : nullptr);
  requireFinite(v, grad != nullptr ? &g : nullptr);
  if (grad != nullptr) {
    std::copy(g.begin(), g.begin() + static_cast<std::ptrdiff_t>(dim), grad);
  }
  return v;
}

void Workspace::states(const Cloud &cloud, double *chi, double *grad) {
  edgeWeights(cloud);
  std::vector<double> values;
  std::vector<std::vector<double>> grads;
  stateValues(cloud, values, grad != nullptr ? &grads : nullptr);
  for (std::size_t k = 0; k < values.size(); ++k) {
    requireFinite(values[k], grad != nullptr ? &grads[k] : nullptr);
  }
  std::copy(values.begin(), values.end(), chi);
  if (grad != nullptr) {
    const std::size_t dim = 3 * static_cast<std::size_t>(cloud.nop);
    for (std::size_t k = 0; k < grads.size(); ++k) {
      std::copy(grads[k].begin(), grads[k].end(), grad + k * dim);
    }
  }
}

} // namespace smooth
