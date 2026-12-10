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

#include <smooth_cv.hpp>

#include <franzblau.hpp>
#include <generic.hpp>
#include <neighbours.hpp>
#include <region_errors.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <new>
#include <set>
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
std::vector<int> canonicalCycle(std::vector<int> ring) {
  const auto low = std::min_element(ring.begin(), ring.end());
  std::rotate(ring.begin(), low, ring.end());
  if (ring.size() > 2 && ring.back() < ring[1]) {
    std::reverse(ring.begin() + 1, ring.end());
  }
  return ring;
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

  // Every simple cycle, from the backtracking search behind the Franzblau
  // rings. The shortest-path filter is replaced by the soft factors below.
  std::vector<std::vector<int>> graphRows(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    auto &row = graphRows[static_cast<std::size_t>(i)];
    row.push_back(i);
    row.insert(row.end(), nbrs[static_cast<std::size_t>(i)].begin(),
               nbrs[static_cast<std::size_t>(i)].end());
  }
  // A complete graph's first root visits every simple path of length
  // maxRing. That count is a lower bound, so passing the step budget is
  // known before the search allocates a ring.
  bool complete = n >= 2;
  for (int i = 0; i < n && complete; ++i) {
    complete = static_cast<int>(nbrs[static_cast<std::size_t>(i)].size()) == n - 1;
  }
  if (complete) {
    double paths = 1.0;
    for (int len = 0; len < maxRing - 1; ++len) {
      const int factor = n - 1 - len;
      if (factor <= 0) {
        paths = 0.0;
        break;
      }
      paths *= static_cast<double>(factor);
    }
    if (paths > static_cast<double>(kMaxRingSearchSteps)) {
      // Lengths through 6 are summed from this neighbour graph when a ring
      // count is read. A longer ring still has to be listed.
      if (maxRing > 6) {
        throw std::length_error("smooth collective-variable ring search exceeded " +
                                std::to_string(kMaxRingSearchSteps) + " steps");
      }
      topo.summed = true;
      return topo;
    }
  }
  std::vector<std::vector<int>> cycles;
  try {
    auto graph = primitive::countAllRingsFromIndexWithin(
        graphRows, maxRing,
        primitive::RingSearchBudget{kMaxRingSearchSteps, kMaxCandidateRings});
    cycles.reserve(graph.rings.size());
    for (auto &ring : graph.rings) {
      if (ring.size() >= 3) {
        cycles.push_back(canonicalCycle(std::move(ring)));
      }
    }
  } catch (const std::length_error &) {
    if (maxRing > 6) {
      throw;
    }
    topo.summed = true;
    return topo;
  }
  std::sort(cycles.begin(), cycles.end(), [](const auto &a, const auto &b) {
    return a.size() != b.size() ? a.size() < b.size() : a < b;
  });
  cycles.erase(std::unique(cycles.begin(), cycles.end()), cycles.end());

  std::vector<int> path;
  std::vector<char> onPath(static_cast<std::size_t>(n), 0);
  std::int64_t shortcutSteps = 0;
  int shortcutPaths = 0;
  for (const auto &ring : cycles) {
    const int k = static_cast<int>(ring.size());
    for (int t = 0; t < k; ++t) {
      topo.ringAtoms.push_back(ring[static_cast<std::size_t>(t)]);
      topo.ringEdges.push_back(topo.edgeOf(ring[static_cast<std::size_t>(t)],
                                           ring[static_cast<std::size_t>((t + 1) % k)]));
    }
    topo.ringOff.push_back(static_cast<int>(topo.ringAtoms.size()));
    // Shortcuts: simple paths between members a and b shorter than their
    // separation d around the ring. Paths may pass other members; such a
    // path holds a shorter shortcut of its own, so the product is unchanged
    // in the 0/1 limit and stays a polynomial in the weights.
    for (int pa = 0; pa < k; ++pa) {
      for (int pb = pa + 1; pb < k; ++pb) {
        const int d = std::min(pb - pa, k - (pb - pa));
        if (d < 2) {
          continue;
        }
        const int from = ring[static_cast<std::size_t>(pa)];
        const int goal = ring[static_cast<std::size_t>(pb)];
        const int limit = d - 1;
        path.clear();
        onPath[static_cast<std::size_t>(from)] = 1;
        auto walk = [&](auto &&self, int u) -> void {
          for (int a = topo.adjOff[static_cast<std::size_t>(u)];
               a < topo.adjOff[static_cast<std::size_t>(u) + 1]; ++a) {
            const int v = topo.adjAtom[static_cast<std::size_t>(a)];
            const int e = topo.adjEdge[static_cast<std::size_t>(a)];
            if (++shortcutSteps > kMaxShortcutSearchSteps) {
              throw std::length_error("smooth collective-variable shortcut search exceeded " +
                                      std::to_string(kMaxShortcutSearchSteps) + " steps");
            }
            if (onPath[static_cast<std::size_t>(v)] != 0) {
              continue;
            }
            if (v == goal) {
              if (++shortcutPaths > kMaxShortcutPaths) {
                throw std::length_error("smooth collective-variable shortcut search exceeded " +
                                        std::to_string(kMaxShortcutPaths) + " paths");
              }
              topo.pathEdges.insert(topo.pathEdges.end(), path.begin(), path.end());
              topo.pathEdges.push_back(e);
              topo.pathEdgeOff.push_back(static_cast<int>(topo.pathEdges.size()));
              continue;
            }
            if (static_cast<int>(path.size()) + 1 < limit) {
              onPath[static_cast<std::size_t>(v)] = 1;
              path.push_back(e);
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
    topo.pathOff.push_back(static_cast<int>(topo.pathEdgeOff.size()) - 1);
  }

  // Hexagon pairs that can pass the basal test: vertex-disjoint, with every
  // bond of at least one matched triplet in the graph. A pair without one
  // has weight zero until the next rebuild.
  if (maxRing >= 6) {
    std::vector<std::vector<int>> hexOf(static_cast<std::size_t>(n));
    std::vector<int> hexes;
    for (int r = 0; r < topo.ringCount(); ++r) {
      if (topo.ringSize(r) == 6) {
        hexes.push_back(r);
        for (int t = 0; t < 6; ++t) {
          hexOf[static_cast<std::size_t>(topo.ringAtoms[static_cast<std::size_t>(
                    topo.ringOff[static_cast<std::size_t>(r)] + t)])]
              .push_back(r);
        }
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
          for (const auto &s : kPerm) {
            if (at(p, q + 2 * s[0]) >= 0 && at(p + 2, q + 2 * s[1]) >= 0 &&
                at(p + 4, q + 2 * s[2]) >= 0) {
              return true;
            }
          }
        }
      }
      return false;
    };
    for (const int a : hexes) {
      const int *ra = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(a)];
      std::set<int> partners;
      for (int t = 0; t < 6; ++t) {
        const int atom = ra[t];
        for (int x = topo.adjOff[static_cast<std::size_t>(atom)];
             x < topo.adjOff[static_cast<std::size_t>(atom) + 1]; ++x) {
          const int nbr = topo.adjAtom[static_cast<std::size_t>(x)];
          for (const int b : hexOf[static_cast<std::size_t>(nbr)]) {
            if (b > a) {
              partners.insert(b);
            }
          }
        }
      }
      for (const int b : partners) {
        const int *rb = topo.ringAtoms.data() + topo.ringOff[static_cast<std::size_t>(b)];
        bool disjoint = true;
        for (int i = 0; i < 6 && disjoint; ++i) {
          for (int j = 0; j < 6; ++j) {
            if (ra[i] == rb[j]) {
              disjoint = false;
              break;
            }
          }
        }
        if (!disjoint) {
          continue;
        }
        Topology::HexPair pair;
        pair.a = a;
        pair.b = b;
        for (int i = 0; i < 6; ++i) {
          for (int j = 0; j < 6; ++j) {
            pair.bond[static_cast<std::size_t>(6 * i + j)] = topo.edgeOf(ra[i], rb[j]);
          }
        }
        if (reachable(pair.bond, false) || reachable(pair.bond, true)) {
          topo.hexPairs.push_back(pair);
        }
      }
    }
  }
  return topo;
}

std::vector<double> ringWeights(const Topology &topo, const std::vector<double> &s) {
  std::vector<double> w(static_cast<std::size_t>(topo.ringCount()), 0.0);
  for (int r = 0; r < topo.ringCount(); ++r) {
    double bonds = 1.0;
    for (int t = topo.ringOff[static_cast<std::size_t>(r)];
         t < topo.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      bonds *= s[static_cast<std::size_t>(topo.ringEdges[static_cast<std::size_t>(t)])];
    }
    if (bonds == 0.0) {
      continue;
    }
    double open = 1.0;
    for (int p = topo.pathOff[static_cast<std::size_t>(r)];
         p < topo.pathOff[static_cast<std::size_t>(r) + 1] && open != 0.0; ++p) {
      double through = 1.0;
      for (int q = topo.pathEdgeOff[static_cast<std::size_t>(p)];
           q < topo.pathEdgeOff[static_cast<std::size_t>(p) + 1]; ++q) {
        through *= s[static_cast<std::size_t>(topo.pathEdges[static_cast<std::size_t>(q)])];
      }
      open *= 1.0 - through;
    }
    w[static_cast<std::size_t>(r)] = bonds * open;
  }
  return w;
}

namespace {

// Open-addressed map from a vertex id to a double. Empty slots hold key -1.
// Each row is at most half full, so a lookup stops at an empty slot.
struct IdPairs {
  std::vector<int> off;
  std::vector<int> key;
  std::vector<double> val;

  static int capOf(int count) {
    if (count <= 0) {
      return 0;
    }
    std::size_t cap = 1;
    const std::size_t need = static_cast<std::size_t>(count) * 2;
    while (cap < need) {
      if (cap > (static_cast<std::size_t>(1) << 30)) {
        throw std::bad_alloc();
      }
      cap <<= 1;
    }
    return static_cast<int>(cap);
  }

  void reset(const std::vector<int> &counts) {
    const int n = static_cast<int>(counts.size());
    off.assign(static_cast<std::size_t>(n) + 1, 0);
    std::size_t total = 0;
    for (int i = 0; i < n; ++i) {
      total +=
          static_cast<std::size_t>(capOf(counts[static_cast<std::size_t>(i)]));
      if (total > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::bad_alloc();
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(total);
    }
    key.assign(total, -1);
    val.assign(total, 0.0);
  }

  void insert(int i, int id, double v) {
    const int begin = off[static_cast<std::size_t>(i)];
    const int cap = off[static_cast<std::size_t>(i) + 1] - begin;
    const int mask = cap - 1;
    const std::uint32_t mixed = static_cast<std::uint32_t>(id) * 2654435761u;
    int slot = static_cast<int>(mixed & static_cast<std::uint32_t>(mask));
    while (key[static_cast<std::size_t>(begin + slot)] >= 0) {
      slot = (slot + 1) & mask;
    }
    key[static_cast<std::size_t>(begin + slot)] = id;
    val[static_cast<std::size_t>(begin + slot)] = v;
  }

  bool find(int i, int id, double &out) const {
    const int begin = off[static_cast<std::size_t>(i)];
    const int cap = off[static_cast<std::size_t>(i) + 1] - begin;
    if (cap == 0) {
      return false;
    }
    const int mask = cap - 1;
    const std::uint32_t mixed = static_cast<std::uint32_t>(id) * 2654435761u;
    int slot = static_cast<int>(mixed & static_cast<std::uint32_t>(mask));
    for (;;) {
      const int found = key[static_cast<std::size_t>(begin + slot)];
      if (found == id) {
        out = val[static_cast<std::size_t>(begin + slot)];
        return true;
      }
      if (found < 0) {
        return false;
      }
      slot = (slot + 1) & mask;
    }
  }
};

// DirectB and DirectG are constant in each copy, so a dense row is an index
// in the loop instead of a call that still carries the hash probe.
// Clang rejects an OpenMP region inside a generic lambda when a nested
// lambda names a local of the enclosing function. This template takes those
// values as arguments, so the parallel region is the template's own.
template <bool DirectB, bool DirectG, class BondAt, class GapOf>
static void accumulateRingCounts(
    int n, const std::vector<int> &off, const std::vector<int> &col,
    const std::vector<double> &wcol, const std::vector<int> &denseBondOf,
    const std::vector<double> &denseBond, std::size_t nSz, int maxRing,
    const std::vector<int> &denseGapOf, const std::vector<double> &denseGap,
    const std::vector<char> &denseGapOn, const IdPairs &gaps,
    const BondAt &bondAt, const GapOf &gapOf,
    std::vector<long double> &part3, std::vector<long double> &part4,
    std::vector<long double> &part5, std::vector<long double> &part6) {
  const int span = n;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel
#endif
  {
    std::vector<double> brow;
    std::vector<int> browTouch;
    int browBuilt = -1;
    // One scratch copy per thread. Bins are cleared after the source, so a
    // later source does not walk the atoms that received no path.
    struct P2 {
      int u;
      int c;
      double w;
    };
    struct Short {
      int u;
      double w;
    };
    struct Long {
      int u;
      int v;
      double w;
    };
    std::vector<P2> paths;
    std::vector<int> head;
    std::vector<int> link;
    std::vector<int> touched;
    std::vector<int> idx;
    std::vector<std::vector<Short>> shorts;
    std::vector<std::vector<Long>> longs;
    std::vector<int> shortTouch;
    std::vector<int> longTouch;
    // Hexagon paths reuse the long-path bins after those bins are cleared.
    std::vector<int> hexTouch;
    errors.run([&] {
      brow.assign(static_cast<std::size_t>(n), 0.0);
      head.assign(static_cast<std::size_t>(span), -1);
      shorts.resize(static_cast<std::size_t>(span));
      longs.resize(static_cast<std::size_t>(span));
    });
    auto bondLine = [&](int b) -> const double * {
      const int bondRow = denseBondOf[static_cast<std::size_t>(b)];
      if (bondRow >= 0) {
        return denseBond.data() + static_cast<std::size_t>(bondRow);
      }
      if (browBuilt == b) {
        return brow.data();
      }
      for (const int nb : browTouch) {
        brow[static_cast<std::size_t>(nb)] = 0.0;
      }
      browTouch.clear();
      for (int na = off[static_cast<std::size_t>(b)];
           na < off[static_cast<std::size_t>(b) + 1]; ++na) {
        const int nb = col[static_cast<std::size_t>(na)];
        brow[static_cast<std::size_t>(nb)] = wcol[static_cast<std::size_t>(na)];
        browTouch.push_back(nb);
      }
      browBuilt = b;
      return brow.data();
    };
    auto countSource = [&](int s) {
      const int b0 = off[static_cast<std::size_t>(s)];
      const int b1 = off[static_cast<std::size_t>(s) + 1];
      auto at = [&](int i, int j) {
        if constexpr (DirectB) {
          return denseBond[nSz * static_cast<std::size_t>(i) +
                           static_cast<std::size_t>(j)];
        } else {
          return bondAt(i, j);
        }
      };
      auto gat = [&](int i, int j) {
        if constexpr (DirectG) {
          return denseGap[nSz * static_cast<std::size_t>(i) +
                          static_cast<std::size_t>(j)];
        } else if (maxRing < 6) {
          return 0.0;
        } else {
          const int base = denseGapOf[static_cast<std::size_t>(i)];
          if (base >= 0) {
            const std::size_t at =
                static_cast<std::size_t>(base) + static_cast<std::size_t>(j);
            if (denseGapOn[at] != 0) {
              return denseGap[at];
            }
          }
          double g = 0.0;
          return gaps.find(i, j, g) ? g : gapOf(i, j);
        }
      };
      long double tri = 0.0L;
      long double sq = 0.0L;
      long double pent = 0.0L;
      long double hex = 0.0L;
      if (maxRing >= 3) {
        for (int ia = b0; ia < b1; ++ia) {
          const int a = col[static_cast<std::size_t>(ia)];
          if (a <= s || at(s, a) == 0.0) {
            continue;
          }
          for (int ib = ia + 1; ib < b1; ++ib) {
            const int b = col[static_cast<std::size_t>(ib)];
            const double sab = at(a, b);
            if (b <= a || sab == 0.0) {
              continue;
            }
            tri += static_cast<long double>(at(s, a)) * at(s, b) * sab;
          }
        }
      }
      if (maxRing >= 4) {
        paths.clear();
        touched.clear();
        for (int ia = b0; ia < b1; ++ia) {
          const int u = col[static_cast<std::size_t>(ia)];
          const double su = at(s, u);
          if (u <= s || su == 0.0) {
            continue;
          }
          for (int ib = off[static_cast<std::size_t>(u)];
               ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
            const int c = col[static_cast<std::size_t>(ib)];
            const double suc = at(u, c);
            if (c <= s || c == u || suc == 0.0) {
              continue;
            }
            paths.push_back({u, c, su * suc});
          }
        }
        link.resize(paths.size());
        for (int i = 0; i < static_cast<int>(paths.size()); ++i) {
          const int c = paths[static_cast<std::size_t>(i)].c;
          if (head[static_cast<std::size_t>(c)] < 0) {
            touched.push_back(c);
          }
          link[static_cast<std::size_t>(i)] = head[static_cast<std::size_t>(c)];
          head[static_cast<std::size_t>(c)] = i;
        }
        for (const int c : touched) {
          idx.clear();
          for (int i = head[static_cast<std::size_t>(c)]; i >= 0;
               i = link[static_cast<std::size_t>(i)]) {
            idx.push_back(i);
          }
          head[static_cast<std::size_t>(c)] = -1;
          const double fsc = 1.0 - at(s, c);
          if (fsc == 0.0) {
            continue;
          }
          for (std::size_t i = 0; i < idx.size(); ++i) {
            const P2 &pi = paths[static_cast<std::size_t>(idx[i])];
            for (std::size_t j = 0; j < i; ++j) {
              const P2 &pj = paths[static_cast<std::size_t>(idx[j])];
              if (pi.u == pj.u) {
                continue;
              }
              const double fuv = 1.0 - at(pi.u, pj.u);
              if (fuv == 0.0) {
                continue;
              }
              sq += static_cast<long double>(pi.w) * pj.w * fsc * fuv;
            }
          }
        }
      }
      if (maxRing >= 5) {
        shortTouch.clear();
        longTouch.clear();
        for (int ia = b0; ia < b1; ++ia) {
          const int u = col[static_cast<std::size_t>(ia)];
          const double su = at(s, u);
          if (u <= s || su == 0.0) {
            continue;
          }
          for (int ib = off[static_cast<std::size_t>(u)];
               ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
            const int c = col[static_cast<std::size_t>(ib)];
            if (c <= s || c == u || at(u, c) == 0.0 || 1.0 - at(s, c) == 0.0) {
              continue;
            }
            if (shorts[static_cast<std::size_t>(c)].empty()) {
              shortTouch.push_back(c);
            }
            shorts[static_cast<std::size_t>(c)].push_back({u, su * at(u, c)});
          }
        }
        for (int ia = b0; ia < b1; ++ia) {
          const int u = col[static_cast<std::size_t>(ia)];
          const double su = at(s, u);
          if (u <= s || su == 0.0) {
            continue;
          }
          for (int ib = off[static_cast<std::size_t>(u)];
               ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
            const int v = col[static_cast<std::size_t>(ib)];
            const double suv = at(u, v);
            const double fsv = 1.0 - at(s, v);
            if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
              continue;
            }
            const double left = su * suv * fsv;
            for (int ic = off[static_cast<std::size_t>(v)];
                 ic < off[static_cast<std::size_t>(v) + 1]; ++ic) {
              const int c = col[static_cast<std::size_t>(ic)];
              if (c <= s || c == u || c == v ||
                  shorts[static_cast<std::size_t>(c)].empty() ||
                  at(v, c) == 0.0 || 1.0 - at(u, c) == 0.0) {
                continue;
              }
              if (longs[static_cast<std::size_t>(c)].empty()) {
                longTouch.push_back(c);
              }
              longs[static_cast<std::size_t>(c)].push_back(
                  {u, v, left * at(v, c) * (1.0 - at(u, c))});
            }
          }
        }
        std::sort(shortTouch.begin(), shortTouch.end());
        for (const int c : shortTouch) {
          const auto &shs = shorts[static_cast<std::size_t>(c)];
          const auto &lgs = longs[static_cast<std::size_t>(c)];
          if (lgs.empty()) {
            continue;
          }
          const double fsc = 1.0 - at(s, c);
          for (const Short &sh : shs) {
            // One row for every long path that starts at sh.u. The probe
            // below is the same bond the hash would return.
            const int bondBase = denseBondOf[static_cast<std::size_t>(sh.u)];
            const double *row =
                bondBase >= 0 ? denseBond.data() + static_cast<std::size_t>(bondBase) : nullptr;
            if (row != nullptr) {
              for (const Long &lg : lgs) {
                if (sh.u >= lg.u || sh.u == lg.v) {
                  continue;
                }
                const double fad = 1.0 - row[static_cast<std::size_t>(lg.v)];
                const double fab = 1.0 - row[static_cast<std::size_t>(lg.u)];
                if (fad == 0.0 || fab == 0.0) {
                  continue;
                }
                pent += static_cast<long double>(sh.w) * lg.w * fsc * fad * fab;
              }
            } else {
              for (const Long &lg : lgs) {
                if (sh.u >= lg.u || sh.u == lg.v) {
                  continue;
                }
                const double fad = 1.0 - at(sh.u, lg.v);
                const double fab = 1.0 - at(sh.u, lg.u);
                if (fad == 0.0 || fab == 0.0) {
                  continue;
                }
                pent += static_cast<long double>(sh.w) * lg.w * fsc * fad * fab;
              }
            }
          }
        }
        for (const int c : shortTouch) {
          shorts[static_cast<std::size_t>(c)].clear();
        }
        for (const int c : longTouch) {
          longs[static_cast<std::size_t>(c)].clear();
        }
        if (maxRing >= 6) {
          hexTouch.clear();
          for (int ia = b0; ia < b1; ++ia) {
            const int u = col[static_cast<std::size_t>(ia)];
            const double su = at(s, u);
            if (u <= s || su == 0.0) {
              continue;
            }
            for (int ib = off[static_cast<std::size_t>(u)];
                 ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
              const int v = col[static_cast<std::size_t>(ib)];
              const double suv = at(u, v);
              const double fsv = 1.0 - at(s, v);
              if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
                continue;
              }
              const double left = su * suv * fsv;
              for (int ic = off[static_cast<std::size_t>(v)];
                   ic < off[static_cast<std::size_t>(v) + 1]; ++ic) {
                const int c = col[static_cast<std::size_t>(ic)];
                if (c <= s || c == u || c == v || gat(s, c) == 0.0 ||
                    at(v, c) == 0.0 || 1.0 - at(u, c) == 0.0) {
                  continue;
                }
                if (longs[static_cast<std::size_t>(c)].empty()) {
                  hexTouch.push_back(c);
                }
                longs[static_cast<std::size_t>(c)].push_back(
                    {u, v, left * at(v, c) * (1.0 - at(u, c))});
              }
            }
          }
          std::sort(hexTouch.begin(), hexTouch.end());
          for (const int c : hexTouch) {
            auto &ps = longs[static_cast<std::size_t>(c)];
            if (ps.size() < 2) {
              ps.clear();
              continue;
            }
            const double gsc = gat(s, c);
            if (gsc == 0.0) {
              ps.clear();
              continue;
            }
            std::sort(ps.begin(), ps.end(), [](const Long &a, const Long &b) {
              return a.u < b.u || (a.u == b.u && a.v < b.v);
            });
            std::vector<int> group;
            std::vector<int> stop;
            for (int i = 0; i < static_cast<int>(ps.size());) {
              const int u = ps[static_cast<std::size_t>(i)].u;
              int j = i + 1;
              while (j < static_cast<int>(ps.size()) &&
                     ps[static_cast<std::size_t>(j)].u == u) {
                ++j;
              }
              group.push_back(i);
              stop.push_back(j);
              i = j;
            }
            long double joined = 0.0L;
            std::vector<int> ds;
            std::vector<double> gd;
            for (int ia = 0; ia < static_cast<int>(group.size()); ++ia) {
              const int a = ps[static_cast<std::size_t>(
                                   group[static_cast<std::size_t>(ia)])]
                                .u;
              for (int ie = ia + 1; ie < static_cast<int>(group.size()); ++ie) {
                const int e = ps[static_cast<std::size_t>(
                                     group[static_cast<std::size_t>(ie)])]
                                  .u;
                const double chord = 1.0 - at(a, e);
                if (chord == 0.0) {
                  continue;
                }
                ds.clear();
                gd.clear();
                for (int i = group[static_cast<std::size_t>(ie)];
                     i < stop[static_cast<std::size_t>(ie)]; ++i) {
                  const int d = ps[static_cast<std::size_t>(i)].v;
                  if (d == a || d == e) {
                    continue;
                  }
                  const double gad = gat(a, d);
                  if (gad == 0.0) {
                    continue;
                  }
                  const double term = ps[static_cast<std::size_t>(i)].w * gad;
                  ds.push_back(d);
                  gd.push_back(term);
                }
                if (ds.empty()) {
                  continue;
                }
                long double acc = 0.0L;
                for (int i = group[static_cast<std::size_t>(ia)];
                     i < stop[static_cast<std::size_t>(ia)]; ++i) {
                  const int b = ps[static_cast<std::size_t>(i)].v;
                  if (b == e) {
                    continue;
                  }
                  const double gbe = gat(b, e);
                  if (gbe == 0.0) {
                    continue;
                  }
                  const double *row = bondLine(b);
                  long double compatible = 0.0L;
                  // Retain the non-negative weight of each compatible path.
                  // Subtracting a chorded-path sum from the total loses
                  // small surviving weights when a chord is close to one.
                  for (int k = 0; k < static_cast<int>(ds.size()); ++k) {
                    const int d = ds[static_cast<std::size_t>(k)];
                    if (d != b) {
                      compatible += static_cast<long double>(
                                        gd[static_cast<std::size_t>(k)]) *
                                    (1.0 - row[static_cast<std::size_t>(d)]);
                    }
                  }
                  acc += static_cast<long double>(
                             ps[static_cast<std::size_t>(i)].w) *
                         gbe * compatible;
                }
                joined += acc * chord;
              }
            }
            hex += joined * gsc;
            ps.clear();
          }
        }
      }
      part3[static_cast<std::size_t>(s)] = tri;
      part4[static_cast<std::size_t>(s)] = sq;
      part5[static_cast<std::size_t>(s)] = pent;
      part6[static_cast<std::size_t>(s)] = hex;
    };
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int s = 0; s < n; ++s) {
      errors.run([&] { countSource(s); });
    }
  }
  errors.rethrow();
}

// The weight of a simple cycle is its bond product times (1 - s) for every
// pair at ring distance 2 and G for every pair at ring distance 3.
// G(i, j) = (1 - s_ij) * prod (1 - s_ik * s_kj) over common neighbours k.
// For a cycle of length at most 6 those are all the shortcuts, so the sum
// equals the ring-count value of the retained search. Each cycle is added
// once, at its lowest vertex. A bond of weight 0 is left out of the walk:
// it kills any cycle that uses it, and a shortcut through it contributes 1.
// Sources do not share terms. Their long-double partials are added in index
// order, so the double result does not depend on how many threads run.
// Bond weights and G are stored on each vertex's nonzero neighbourhood out
// to distance 3. The memory follows that ball, not a dense pair matrix.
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
  if (algebraicRingCounts(n, off, col, wcol, maxRing, out)) {
    return out;
  }
  IdPairs bonds;
  std::vector<int> degree(static_cast<std::size_t>(n), 0);
  for (int i = 0; i < n; ++i) {
    degree[static_cast<std::size_t>(i)] =
        off[static_cast<std::size_t>(i) + 1] - off[static_cast<std::size_t>(i)];
  }
  // A hash slot is an id, a double and an empty neighbour, about four
  // doubles. A plain row of n doubles is smaller than that once the row
  // holds more than n/4 entries, and a missing bond is 0 either way.
  // The cap keeps a large sparse frame on the neighbourhood table.
  // A row that is stored densely is not also hashed: the plain row is the
  // value a probe would have returned. When every row is dense they sit at
  // i * n, so a lookup is an index and not a reload of the base.
  constexpr std::size_t kDenseCap = std::size_t{64} * 1024u * 1024u;
  const std::size_t nSz = static_cast<std::size_t>(n);
  std::size_t denseBytes = 0;
  auto denseBase = [&](std::vector<double> &rows, int count) -> int {
    if (count <= 0 ||
        static_cast<std::size_t>(count) * 4u <= static_cast<std::size_t>(n)) {
      return -1;
    }
    const std::size_t bytes = static_cast<std::size_t>(n) * sizeof(double);
    if (denseBytes + bytes > kDenseCap) {
      return -1;
    }
    const int base = static_cast<int>(rows.size());
    rows.resize(rows.size() + static_cast<std::size_t>(n), 0.0);
    denseBytes += bytes;
    return base;
  };
  std::vector<int> denseBondOf(nSz, -1);
  std::vector<double> denseBond;
  std::vector<int> hashDegree(nSz, 0);
  for (int i = 0; i < n; ++i) {
    const int base = denseBase(denseBond, degree[static_cast<std::size_t>(i)]);
    if (base < 0) {
      hashDegree[static_cast<std::size_t>(i)] = degree[static_cast<std::size_t>(i)];
      continue;
    }
    denseBondOf[static_cast<std::size_t>(i)] = base;
    for (int a = off[static_cast<std::size_t>(i)];
         a < off[static_cast<std::size_t>(i) + 1]; ++a) {
      denseBond[static_cast<std::size_t>(base) +
                static_cast<std::size_t>(col[static_cast<std::size_t>(a)])] =
          wcol[static_cast<std::size_t>(a)];
    }
  }
  bool directBond = n > 0 && denseBond.size() == nSz * nSz;
  for (int i = 0; i < n && directBond; ++i) {
    directBond = denseBondOf[static_cast<std::size_t>(i)] == i * n;
  }
  bonds.reset(hashDegree);
  for (int i = 0; i < n; ++i) {
    if (denseBondOf[static_cast<std::size_t>(i)] >= 0) {
      continue;
    }
    for (int a = off[static_cast<std::size_t>(i)];
         a < off[static_cast<std::size_t>(i) + 1]; ++a) {
      bonds.insert(i, col[static_cast<std::size_t>(a)],
                   wcol[static_cast<std::size_t>(a)]);
    }
  }
  auto bondAt = [&](int i, int j) {
    if (directBond) {
      return denseBond[nSz * static_cast<std::size_t>(i) +
                       static_cast<std::size_t>(j)];
    }
    const int base = denseBondOf[static_cast<std::size_t>(i)];
    if (base >= 0) {
      return denseBond[static_cast<std::size_t>(base) +
                       static_cast<std::size_t>(j)];
    }
    double v = 0.0;
    return bonds.find(i, j, v) ? v : 0.0;
  };
  // Same product, in the same neighbour order, as the dense gap table.
  auto gapOf = [&](int i, int j) {
    double open = 1.0 - bondAt(i, j);
    if (open == 0.0) {
      return 0.0;
    }
    for (int b = off[static_cast<std::size_t>(j)];
         b < off[static_cast<std::size_t>(j) + 1]; ++b) {
      const double bik = bondAt(i, col[static_cast<std::size_t>(b)]);
      if (bik == 0.0) {
        continue;
      }
      open *= 1.0 - bik * wcol[static_cast<std::size_t>(b)];
      if (open == 0.0) {
        break;
      }
    }
    return open;
  };
  IdPairs gaps;
  bool directGap = false;
  // A stored 0 is a real G. An unstored pair is not, so a dense gap row
  // carries a flag for each entry it holds.
  std::vector<int> denseGapOf(static_cast<std::size_t>(n), -1);
  std::vector<double> denseGap;
  std::vector<char> denseGapOn;
  if (maxRing >= 6) {
    std::vector<int> dist(static_cast<std::size_t>(n), -1);
    std::vector<int> bfs;
    std::vector<int> ball(static_cast<std::size_t>(n), 0);
    auto walk = [&](int i) {
      bfs.clear();
      dist[static_cast<std::size_t>(i)] = 0;
      bfs.push_back(i);
      for (std::size_t q = 0; q < bfs.size(); ++q) {
        const int u = bfs[q];
        if (dist[static_cast<std::size_t>(u)] == 3) {
          continue;
        }
        for (int a = off[static_cast<std::size_t>(u)];
             a < off[static_cast<std::size_t>(u) + 1]; ++a) {
          const int v = col[static_cast<std::size_t>(a)];
          if (dist[static_cast<std::size_t>(v)] >= 0) {
            continue;
          }
          dist[static_cast<std::size_t>(v)] =
              dist[static_cast<std::size_t>(u)] + 1;
          bfs.push_back(v);
        }
      }
    };
    auto wipe = [&]() {
      for (const int v : bfs) {
        dist[static_cast<std::size_t>(v)] = -1;
      }
    };
    for (int i = 0; i < n; ++i) {
      walk(i);
      ball[static_cast<std::size_t>(i)] = static_cast<int>(bfs.size()) - 1;
      wipe();
    }
    // A row copied into the plain matrix is not hashed as well. The probe
    // reads the matrix, and an empty hash row is what a miss would return.
    std::vector<int> gapDegree(nSz, 0);
    {
      std::size_t bytes = denseBytes;
      for (int i = 0; i < n; ++i) {
        const int count = ball[static_cast<std::size_t>(i)];
        const bool room =
            count > 0 &&
            static_cast<std::size_t>(count) * 4u > static_cast<std::size_t>(n) &&
            bytes + nSz * sizeof(double) <= kDenseCap;
        if (room) {
          bytes += nSz * sizeof(double);
        } else {
          gapDegree[static_cast<std::size_t>(i)] = count;
        }
      }
    }
    gaps.reset(gapDegree);
    for (int i = 0; i < n; ++i) {
      walk(i);
      const int base = denseBase(denseGap, ball[static_cast<std::size_t>(i)]);
      if (base >= 0) {
        denseGapOf[static_cast<std::size_t>(i)] = base;
        if (denseGapOn.size() < denseGap.size()) {
          denseGapOn.resize(denseGap.size(), 0);
        }
      }
      for (const int j : bfs) {
        if (j == i) {
          continue;
        }
        const double g = gapOf(i, j);
        if (base < 0) {
          gaps.insert(i, j, g);
        }
        if (base >= 0) {
          const std::size_t at =
              static_cast<std::size_t>(base) + static_cast<std::size_t>(j);
          denseGap[at] = g;
          denseGapOn[at] = 1;
        }
      }
      wipe();
    }
    directGap = n > 0 && denseGap.size() == nSz * nSz;
    for (int i = 0; i < n && directGap; ++i) {
      // A full distance-3 ball stores every off-diagonal G, so the flag
      // byte is set wherever a lookup can ask.
      directGap = denseGapOf[static_cast<std::size_t>(i)] == i * n &&
                  ball[static_cast<std::size_t>(i)] == n - 1;
    }
  }

  std::vector<long double> part3(static_cast<std::size_t>(n), 0.0L);
  std::vector<long double> part4(static_cast<std::size_t>(n), 0.0L);
  std::vector<long double> part5(static_cast<std::size_t>(n), 0.0L);
  std::vector<long double> part6(static_cast<std::size_t>(n), 0.0L);
  auto run = [&]<bool DirectB, bool DirectG>() {
    accumulateRingCounts<DirectB, DirectG>(
        n, off, col, wcol, denseBondOf, denseBond, nSz, maxRing, denseGapOf,
        denseGap, denseGapOn, gaps, bondAt, gapOf, part3, part4, part5, part6);
  };
  if (directBond && directGap) {
    run.template operator()<true, true>();
  } else if (directBond) {
    run.template operator()<true, false>();
  } else if (directGap) {
    run.template operator()<false, true>();
  } else {
    run.template operator()<false, false>();
  }

  long double tri = 0.0L;
  long double sq = 0.0L;
  long double pent = 0.0L;
  long double hex = 0.0L;
  for (int s = 0; s < n; ++s) {
    tri += part3[static_cast<std::size_t>(s)];
    sq += part4[static_cast<std::size_t>(s)];
    pent += part5[static_cast<std::size_t>(s)];
    hex += part6[static_cast<std::size_t>(s)];
  }
  if (maxRing >= 3) {
    out[3] = static_cast<double>(tri);
  }
  if (maxRing >= 4) {
    out[4] = static_cast<double>(sq);
  }
  if (maxRing >= 5) {
    out[5] = static_cast<double>(pent);
  }
  if (maxRing >= 6) {
    out[6] = static_cast<double>(hex);
  }
  long double total = 0.0L;
  if (maxRing >= 3) {
    total += tri;
  }
  if (maxRing >= 4) {
    total += sq;
  }
  if (maxRing >= 5) {
    total += pent;
  }
  if (maxRing >= 6) {
    total += hex;
  }
  out[0] = static_cast<double>(total);
  return out;
}

void refuseStoredRings() {
  throw std::length_error("smooth collective-variable ring search exceeded " +
                          std::to_string(kMaxCandidateRings) + " rings");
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
  std::vector<double> through;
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
    const int p0 = topo.pathOff[static_cast<std::size_t>(r)];
    const int p1 = topo.pathOff[static_cast<std::size_t>(r) + 1];
    through.clear();
    factors.clear();
    for (int p = p0; p < p1; ++p) {
      double prod = 1.0;
      for (int q = topo.pathEdgeOff[static_cast<std::size_t>(p)];
           q < topo.pathEdgeOff[static_cast<std::size_t>(p) + 1]; ++q) {
        prod *= s[static_cast<std::size_t>(topo.pathEdges[static_cast<std::size_t>(q)])];
      }
      through.push_back(prod);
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
    for (int p = p0; p < p1; ++p) {
      const double dPath = -gbar * bonds * pathOthers[static_cast<std::size_t>(p - p0)];
      if (dPath == 0.0) {
        continue;
      }
      const int q0 = topo.pathEdgeOff[static_cast<std::size_t>(p)];
      const int q1 = topo.pathEdgeOff[static_cast<std::size_t>(p) + 1];
      factors.clear();
      for (int q = q0; q < q1; ++q) {
        factors.push_back(s[static_cast<std::size_t>(topo.pathEdges[static_cast<std::size_t>(q)])]);
      }
      leaveOneOut(factors, edgeOthers);
      for (int q = q0; q < q1; ++q) {
        sbar[static_cast<std::size_t>(topo.pathEdges[static_cast<std::size_t>(q)])] +=
            dPath * edgeOthers[static_cast<std::size_t>(q - q0)];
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
    if (!(arg == -1 || size)) {
      throw std::invalid_argument("gyration weights are -1, 0 or a ring size up to max_ring");
    }
    return;
  case Kind::State:
    if (arg < 0 || arg >= stateCount()) {
      throw std::invalid_argument("no state with that index");
    }
    return;
  }
  throw std::invalid_argument("unknown collective variable kind");
}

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

double Workspace::gyration(const Cloud &cloud, bool volume, int arg, std::vector<double> *grad) {
  const int n = topo_.nAtoms;
  std::vector<double> weight(static_cast<std::size_t>(n), 0.0);
  std::vector<double> w;
  std::vector<double> participation;
  if (arg >= 0) {
    if (topo_.summed) {
      refuseStoredRings();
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
  const bool flat = volume && gyrationIsFlat(g);
  const double vol = !flat && det > 0.0 ? kEllipsoid * std::sqrt(det) : 0.0;
  const double result = volume ? vol : rg2;
  if (grad == nullptr || (volume && (flat || !(det > 0.0)))) {
    return result;
  }
  std::vector<double> wbar(static_cast<std::size_t>(n), 0.0);
  for (const int i : selected_) {
    const double wi = weight[static_cast<std::size_t>(i)];
    const auto &ui = u[static_cast<std::size_t>(i)];
    const double x[3] = {ui[0] - c[0], ui[1] - c[1], ui[2] - c[2]};
    double *gi = grad->data() + 3 * static_cast<std::size_t>(i);
    if (!volume) {
      for (int k = 0; k < 3; ++k) {
        gi[k] += 2.0 * wi * x[k] / total;
      }
      wbar[static_cast<std::size_t>(i)] = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - rg2) / total;
    } else {
      double gx[3];
      for (int a = 0; a < 3; ++a) {
        gx[a] = (cof[a][0] * x[0] + cof[a][1] * x[1] + cof[a][2] * x[2]) / det;
      }
      for (int k = 0; k < 3; ++k) {
        gi[k] += vol * wi * gx[k] / total;
      }
      wbar[static_cast<std::size_t>(i)] =
          0.5 * vol * (x[0] * gx[0] + x[1] * gx[1] + x[2] * gx[2] - 3.0) / total;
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
  if (kind == Kind::GyrationRg2 || kind == Kind::GyrationVolume) {
    return gyration(cloud, kind == Kind::GyrationVolume, arg, grad);
  }
  if (kind == Kind::RingCount && grad == nullptr && maxRing_ <= 6 && topo_.summed) {
    if (!sumsReady_ || sumAt_ != s_) {
      sumBy_ = ringCountSums(topo_, s_, maxRing_);
      sumAt_ = s_;
      sumsReady_ = true;
    }
    return arg == 0 ? sumBy_[0] : sumBy_[static_cast<std::size_t>(arg)];
  }
  if (topo_.summed) {
    refuseStoredRings();
  }
  const std::vector<double> w = ringWeights(topo_, s_);
  std::vector<double> wbar(w.size(), 0.0);
  std::vector<double> sbar(s_.size(), 0.0);
  double total = 0.0;
  if (kind == Kind::RingCount) {
    for (int r = 0; r < topo_.ringCount(); ++r) {
      if (sizeMatches(topo_.ringSize(r), arg)) {
        total += w[static_cast<std::size_t>(r)];
        wbar[static_cast<std::size_t>(r)] = 1.0;
      }
    }
  } else if (kind == Kind::RingAtoms) {
    const auto p = ringParticipation(topo_, w, arg);
    std::vector<double> pbar(p.size(), 0.0);
    for (const int i : selected_) {
      total += p[static_cast<std::size_t>(i)];
      pbar[static_cast<std::size_t>(i)] = 1.0;
    }
    if (grad != nullptr) {
      ringParticipationAdjoint(topo_, w, arg, pbar, wbar);
    }
  } else if (kind == Kind::HexBasalPairs) {
    total = hexBasalPairs(topo_, s_, w, grad != nullptr ? &sbar : nullptr,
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
