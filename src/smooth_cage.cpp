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

#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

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

template <class Row>
void flatten(const std::vector<Row> &rows, std::vector<int> &off,
             std::vector<typename Row::value_type> &flat) {
  off.assign(rows.size() + 1, 0);
  flat.clear();
  for (std::size_t r = 0; r < rows.size(); ++r) {
    off[r] = static_cast<int>(flat.size());
    flat.insert(flat.end(), rows[r].begin(), rows[r].end());
  }
  off[rows.size()] = static_cast<int>(flat.size());
}

bool inRing(const int *ring, int n, int atom) {
  for (int i = 0; i < n; ++i) {
    if (ring[i] == atom) {
      return true;
    }
  }
  return false;
}

int shareCount(const int *a, const int *b, int n) {
  int count = 0;
  for (int i = 0; i < n; ++i) {
    count += static_cast<int>(inRing(b, n, a[i]));
  }
  return count;
}

bool commonAtom(const int *a, const int *b, const int *c) {
  for (int i = 0; i < 6; ++i) {
    if (inRing(b, 6, a[i]) && inRing(c, 6, a[i])) {
      return true;
    }
  }
  return false;
}

// The even/odd chain bits of equatorialConditions: bit t is set when the
// ring on that leg shares three atoms with both of the other two.
unsigned chainBits(const int *a, const int *b, const int *c) {
  if (!commonAtom(a, b, c)) {
    return 0U;
  }
  const bool ab = shareCount(a, b, 6) >= 3;
  const bool bc = shareCount(b, c, 6) >= 3;
  const bool ca = shareCount(c, a, 6) >= 3;
  return (ca && ab ? 1U : 0U) | (ab && bc ? 2U : 0U) | (bc && ca ? 4U : 0U);
}

// hit0 * cover, the soft form of ring::basalPrismConditions. bond is
// row-major, first ring against second. "and" is a product and "some"
// is 1 - prod (1 - term), so 0/1 weights reproduce the boolean test.
template <class T> T prismDir(const T *bond, int n) {
  T miss(1.0);
  for (int j = 0; j < n; ++j) {
    miss = miss * (1.0 - bond[j]);
  }
  const T hit = 1.0 - miss;
  T cover(1.0);
  for (int j = 0; j < n; ++j) {
    T none(1.0);
    for (int i = 0; i < n; ++i) {
      none = none * (1.0 - bond[i * n + j]);
    }
    cover = cover * (1.0 - none);
  }
  return hit * cover;
}

struct StackDual {
  static constexpr int kSlots = 102;
  double v = 0.0;
  std::array<double, kSlots> g{};
  StackDual() = default;
  explicit StackDual(double value) : v(value) {}
  static StackDual seed(double value, int slot) {
    StackDual d(value);
    d.g[static_cast<std::size_t>(slot)] = 1.0;
    return d;
  }
};

StackDual operator*(const StackDual &a, const StackDual &b) {
  StackDual r(a.v * b.v);
  for (int k = 0; k < StackDual::kSlots; ++k) {
    r.g[static_cast<std::size_t>(k)] =
        a.g[static_cast<std::size_t>(k)] * b.v + a.v * b.g[static_cast<std::size_t>(k)];
  }
  return r;
}

StackDual operator-(double a, const StackDual &b) {
  StackDual r(a - b.v);
  for (int k = 0; k < StackDual::kSlots; ++k) {
    r.g[static_cast<std::size_t>(k)] = -b.g[static_cast<std::size_t>(k)];
  }
  return r;
}

bool zeroPatternMatches(const std::vector<double> &key, const std::vector<double> &weights) {
  if (key.size() != weights.size()) {
    return false;
  }
  for (std::size_t i = 0; i < weights.size(); ++i) {
    if ((key[i] == 0.0) != (weights[i] == 0.0)) {
      return false;
    }
  }
  return true;
}

void storeZeroPattern(std::vector<double> &key, const std::vector<double> &weights) {
  key.resize(weights.size());
  for (std::size_t i = 0; i < weights.size(); ++i) {
    key[i] = weights[i] == 0.0 ? 0.0 : 1.0;
  }
}

void refuseSummed(const smooth::Topology &topo) {
  if (!topo.refusal.empty()) {
    throw std::length_error(topo.refusal);
  }
  throw std::length_error("smooth collective-variable ring search exceeded " +
                          std::to_string(topo.ringBudget) + " rings");
}

} // namespace

namespace smooth {

void Workspace::indexNeighbourRows(const std::vector<std::vector<int>> &rows) {
  topo_ = buildTopology(rows, maxRing_);
  s_.assign(topo_.edges.size(), 1.0);
  indexHexPairs(topo_, s_);
  selected_.resize(static_cast<std::size_t>(std::max(topo_.nAtoms, 0)));
  for (int i = 0; i < topo_.nAtoms; ++i) {
    selected_[static_cast<std::size_t>(i)] = i;
  }
  s_.assign(topo_.edges.size(), 1.0);
  cage_ = CageIndex{};
  ensureChains();
}

void Workspace::ensurePrisms() {
  if (cage_.prismsReady && zeroPatternMatches(cage_.prismsAt, s_)) {
    return;
  }
  if (topo_.summed) {
    refuseSummed(topo_);
  }
  cage_.prisms.clear();
  const int nR = topo_.ringCount();
  const int nA = topo_.nAtoms;
  std::vector<int> size(static_cast<std::size_t>(nR), 0);
  std::vector<const int *> atoms(static_cast<std::size_t>(nR), nullptr);
  std::vector<std::vector<int>> ringsOf(static_cast<std::size_t>(std::max(nA, 0)));
  auto bondsOpen = [&](int r) {
    double bonds = 1.0;
    const int begin = topo_.ringOff[static_cast<std::size_t>(r)];
    const int end = topo_.ringOff[static_cast<std::size_t>(r) + 1];
    for (int t = begin; t < end; ++t) {
      bonds *= s_[static_cast<std::size_t>(topo_.ringEdges[static_cast<std::size_t>(t)])];
      if (bonds == 0.0) {
        return false;
      }
    }
    return true;
  };
  for (int r = 0; r < nR; ++r) {
    if (!bondsOpen(r)) {
      continue;
    }
    size[static_cast<std::size_t>(r)] = topo_.ringSize(r);
    const int *ring = topo_.ringAtoms.data() + topo_.ringOff[static_cast<std::size_t>(r)];
    atoms[static_cast<std::size_t>(r)] = ring;
    const int n = size[static_cast<std::size_t>(r)];
    for (int t = 0; t < n; ++t) {
      const int atom = ring[t];
      if (atom >= 0 && atom < nA) {
        ringsOf[static_cast<std::size_t>(atom)].push_back(r);
      }
    }
  }
  auto shares = [&](int a, int b) {
    const int n = size[static_cast<std::size_t>(a)];
    const int *x = atoms[static_cast<std::size_t>(a)];
    const int *y = atoms[static_cast<std::size_t>(b)];
    for (int i = 0; i < n; ++i) {
      if (inRing(y, n, x[i])) {
        return true;
      }
    }
    return false;
  };
  auto possible = [](const std::array<int, 100> &bond, int n, bool rev) {
    auto at = [&](int i, int j) {
      return rev ? bond[static_cast<std::size_t>(j * n + i)]
                 : bond[static_cast<std::size_t>(i * n + j)];
    };
    bool hit = false;
    for (int j = 0; j < n; ++j) {
      hit = hit || at(0, j) >= 0;
    }
    if (!hit) {
      return false;
    }
    for (int j = 0; j < n; ++j) {
      bool any = false;
      for (int i = 0; i < n; ++i) {
        any = any || at(i, j) >= 0;
      }
      if (!any) {
        return false;
      }
    }
    return true;
  };
  const int maxN = std::min(topo_.maxRing, 10);
  for (int n = 3; n <= maxN; ++n) {
    std::vector<int> ids;
    for (int r = 0; r < nR; ++r) {
      if (size[static_cast<std::size_t>(r)] == n) {
        ids.push_back(r);
      }
    }
    std::vector<int> seen(static_cast<std::size_t>(std::max(nR, 0)), 0);
    int stamp = 0;
    std::vector<int> partners;
    for (const int a : ids) {
      partners.clear();
      if (++stamp == 0) {
        std::fill(seen.begin(), seen.end(), 0);
        stamp = 1;
      }
      const int *ra = atoms[static_cast<std::size_t>(a)];
      for (int t = 0; t < n; ++t) {
        const int atom = ra[t];
        for (int x = topo_.adjOff[static_cast<std::size_t>(atom)];
             x < topo_.adjOff[static_cast<std::size_t>(atom) + 1]; ++x) {
          const int nbr = topo_.adjAtom[static_cast<std::size_t>(x)];
          if (nbr < 0 || nbr >= nA) {
            continue;
          }
          for (const int b : ringsOf[static_cast<std::size_t>(nbr)]) {
            if (b > a && size[static_cast<std::size_t>(b)] == n &&
                seen[static_cast<std::size_t>(b)] != stamp) {
              seen[static_cast<std::size_t>(b)] = stamp;
              partners.push_back(b);
            }
          }
        }
      }
      for (const int b : partners) {
        if (shares(a, b)) {
          continue;
        }
        CageIndex::Prism pair;
        pair.a = a;
        pair.b = b;
        pair.n = n;
        pair.bond.fill(-1);
        const int *rb = atoms[static_cast<std::size_t>(b)];
        bool any = false;
        for (int i = 0; i < n; ++i) {
          for (int j = 0; j < n; ++j) {
            const int e = topo_.edgeOf(ra[i], rb[j]);
            pair.bond[static_cast<std::size_t>(i * n + j)] = e;
            any = any || e >= 0;
          }
        }
        if (!any) {
          continue;
        }
        if (possible(pair.bond, n, false) || possible(pair.bond, n, true)) {
          cage_.prisms.push_back(pair);
        }
      }
    }
  }
  storeZeroPattern(cage_.prismsAt, s_);
  cage_.prismsReady = true;
}

void Workspace::ensureChains() {
  if (cage_.chainsReady && zeroPatternMatches(cage_.chainsAt, s_)) {
    return;
  }
  if (topo_.summed) {
    refuseSummed(topo_);
  }
  const int nR = topo_.ringCount();
  const int nA = topo_.nAtoms;
  std::vector<const int *> atoms(static_cast<std::size_t>(std::max(nR, 0)), nullptr);
  std::vector<int> hexes;
  std::vector<std::vector<int>> hexOf(static_cast<std::size_t>(std::max(nA, 0)));
  auto bondsOpen = [&](int r) {
    double bonds = 1.0;
    const int begin = topo_.ringOff[static_cast<std::size_t>(r)];
    const int end = topo_.ringOff[static_cast<std::size_t>(r) + 1];
    for (int t = begin; t < end; ++t) {
      bonds *= s_[static_cast<std::size_t>(topo_.ringEdges[static_cast<std::size_t>(t)])];
      if (bonds == 0.0) {
        return false;
      }
    }
    return true;
  };
  for (int r = 0; r < nR; ++r) {
    if (topo_.ringSize(r) != 6 || !bondsOpen(r)) {
      continue;
    }
    const int *ring = topo_.ringAtoms.data() + topo_.ringOff[static_cast<std::size_t>(r)];
    atoms[static_cast<std::size_t>(r)] = ring;
    hexes.push_back(r);
    for (int t = 0; t < 6; ++t) {
      const int atom = ring[t];
      if (atom >= 0 && atom < nA) {
        hexOf[static_cast<std::size_t>(atom)].push_back(r);
      }
    }
  }
  std::vector<std::vector<CageIndex::Contrib>> byRing(static_cast<std::size_t>(std::max(nR, 0)));
  for (int p = 0; p < static_cast<int>(topo_.hexPairs.size()); ++p) {
    const auto &pair = topo_.hexPairs[static_cast<std::size_t>(p)];
    const int ends[2] = {pair.a, pair.b};
    for (const int ring : ends) {
      if (ring >= 0 && ring < nR) {
        byRing[static_cast<std::size_t>(ring)].push_back(CageIndex::Contrib{p, 0, -1});
      }
    }
    for (int dir = 0; dir < 2; ++dir) {
      const int iring = dir == 0 ? pair.a : pair.b;
      const int jring = dir == 0 ? pair.b : pair.a;
      const int *ia = atoms[static_cast<std::size_t>(iring)];
      const int *ja = atoms[static_cast<std::size_t>(jring)];
      if (ia == nullptr || ja == nullptr) {
        continue;
      }
      std::vector<int> found;
      for (int s = 0; s < 6; ++s) {
        const int tri[3] = {ia[s], ia[(s + 1) % 6], ia[(s + 2) % 6]};
        if (tri[0] < 0 || tri[0] >= nA) {
          continue;
        }
        for (const int k : hexOf[static_cast<std::size_t>(tri[0])]) {
          if (k == iring || k == jring) {
            continue;
          }
          const int *ka = atoms[static_cast<std::size_t>(k)];
          if (!inRing(ka, 6, tri[1]) || !inRing(ka, 6, tri[2])) {
            continue;
          }
          int outside = 0;
          int inside = 0;
          for (int t = 0; t < 6; ++t) {
            if (ka[t] == tri[0] || ka[t] == tri[1] || ka[t] == tri[2]) {
              continue;
            }
            ++outside;
            inside += static_cast<int>(inRing(ja, 6, ka[t]));
          }
          if (outside == 3 && inside == 3) {
            found.push_back(k);
          }
        }
      }
      std::sort(found.begin(), found.end());
      found.erase(std::unique(found.begin(), found.end()), found.end());
      for (const int k : found) {
        byRing[static_cast<std::size_t>(k)].push_back(CageIndex::Contrib{p, dir, k});
      }
    }
  }
  flatten(byRing, cage_.contribOff, cage_.contribs);

  std::vector<std::vector<CageIndex::Chain>> byEq(static_cast<std::size_t>(std::max(nR, 0)));
  std::vector<std::vector<int>> touched(static_cast<std::size_t>(std::max(nR, 0)));
  for (const int equator : hexes) {
    const int *er = atoms[static_cast<std::size_t>(equator)];
    std::array<std::vector<int>, 6> cand;
    bool missing = false;
    for (int leg = 0; leg < 6; ++leg) {
      const int tri[3] = {er[leg], er[(leg + 1) % 6], er[(leg + 2) % 6]};
      if (tri[0] < 0 || tri[0] >= nA) {
        missing = true;
        break;
      }
      for (const int r : hexOf[static_cast<std::size_t>(tri[0])]) {
        if (r == equator) {
          continue;
        }
        const int *rr = atoms[static_cast<std::size_t>(r)];
        if (!inRing(rr, 6, tri[1]) || !inRing(rr, 6, tri[2])) {
          continue;
        }
        if (shareCount(er, rr, 6) != 3) {
          continue;
        }
        cand[static_cast<std::size_t>(leg)].push_back(r);
      }
      auto &legRings = cand[static_cast<std::size_t>(leg)];
      std::sort(legRings.begin(), legRings.end());
      legRings.erase(std::unique(legRings.begin(), legRings.end()), legRings.end());
      if (legRings.empty()) {
        missing = true;
        break;
      }
    }
    if (missing) {
      continue;
    }
    // Even legs and odd legs are separate three-ring chains. A chain is
    // kept only when the two halves are disjoint, their middles meet, and
    // the seven hexagons span 14 atoms. Halves that already pass 14 atoms
    // are dropped, so a wide page of private atoms never walks the product
    // of all six legs.
    struct Half {
      int ring[3];
      int idx[3];
      unsigned bits;
      int extra[8];
      int nExtra;
    };
    std::vector<char> onEq(static_cast<std::size_t>(std::max(nA, 0)), 0);
    for (int t = 0; t < 6; ++t) {
      const int atom = er[t];
      if (atom >= 0 && atom < nA) {
        onEq[static_cast<std::size_t>(atom)] = 1;
      }
    }
    auto collect = [&](const int legOf[3], std::vector<Half> &out) {
      const auto &a = cand[static_cast<std::size_t>(legOf[0])];
      const auto &b = cand[static_cast<std::size_t>(legOf[1])];
      const auto &c = cand[static_cast<std::size_t>(legOf[2])];
      for (int ia = 0; ia < static_cast<int>(a.size()); ++ia) {
        for (int ib = 0; ib < static_cast<int>(b.size()); ++ib) {
          if (a[static_cast<std::size_t>(ia)] == b[static_cast<std::size_t>(ib)]) {
            continue;
          }
          for (int ic = 0; ic < static_cast<int>(c.size()); ++ic) {
            const int ring[3] = {a[static_cast<std::size_t>(ia)], b[static_cast<std::size_t>(ib)],
                                 c[static_cast<std::size_t>(ic)]};
            if (ring[2] == ring[0] || ring[2] == ring[1]) {
              continue;
            }
            const unsigned bits = chainBits(atoms[static_cast<std::size_t>(ring[0])],
                                            atoms[static_cast<std::size_t>(ring[1])],
                                            atoms[static_cast<std::size_t>(ring[2])]);
            if (bits == 0U) {
              continue;
            }
            Half half{};
            half.ring[0] = ring[0];
            half.ring[1] = ring[1];
            half.ring[2] = ring[2];
            half.idx[0] = ia;
            half.idx[1] = ib;
            half.idx[2] = ic;
            half.bits = bits;
            half.nExtra = 0;
            bool fit = true;
            for (int k = 0; k < 3 && fit; ++k) {
              const int *rr = atoms[static_cast<std::size_t>(ring[k])];
              for (int t = 0; t < 6; ++t) {
                const int atom = rr[t];
                if (atom >= 0 && atom < nA && onEq[static_cast<std::size_t>(atom)] != 0) {
                  continue;
                }
                bool seen = false;
                for (int e = 0; e < half.nExtra; ++e) {
                  seen = seen || half.extra[e] == atom;
                }
                if (seen) {
                  continue;
                }
                if (half.nExtra == 8) {
                  fit = false;
                  break;
                }
                half.extra[half.nExtra++] = atom;
              }
            }
            if (fit) {
              out.push_back(half);
            }
          }
        }
      }
    };
    const int evenLegs[3] = {0, 2, 4};
    const int oddLegs[3] = {1, 3, 5};
    std::vector<Half> even;
    std::vector<Half> odd;
    collect(evenLegs, even);
    collect(oddLegs, odd);
    struct Accepted {
      int idx[6];
      int peri[6];
    };
    std::vector<Accepted> accepted;
    for (const Half &ev : even) {
      unsigned partners = 0U;
      for (unsigned t = 0; t < 3; ++t) {
        if ((ev.bits >> t) & 1U) {
          partners |= (1U << t) | (1U << ((t + 2U) % 3U));
        }
      }
      for (const Half &od : odd) {
        if ((partners & od.bits) == 0U) {
          continue;
        }
        bool distinct = true;
        for (int i = 0; i < 3 && distinct; ++i) {
          for (int j = 0; j < 3; ++j) {
            distinct = distinct && ev.ring[i] != od.ring[j];
          }
        }
        if (!distinct) {
          continue;
        }
        int span = ev.nExtra;
        for (int j = 0; j < od.nExtra; ++j) {
          bool seen = false;
          for (int i = 0; i < ev.nExtra; ++i) {
            seen = seen || ev.extra[i] == od.extra[j];
          }
          span += static_cast<int>(!seen);
        }
        if (span + 6 != 14) {
          continue;
        }
        Accepted one{};
        one.peri[0] = ev.ring[0];
        one.peri[2] = ev.ring[1];
        one.peri[4] = ev.ring[2];
        one.peri[1] = od.ring[0];
        one.peri[3] = od.ring[1];
        one.peri[5] = od.ring[2];
        one.idx[0] = ev.idx[0];
        one.idx[2] = ev.idx[1];
        one.idx[4] = ev.idx[2];
        one.idx[1] = od.idx[0];
        one.idx[3] = od.idx[1];
        one.idx[5] = od.idx[2];
        accepted.push_back(one);
      }
    }
    std::sort(accepted.begin(), accepted.end(), [](const Accepted &a, const Accepted &b) {
      for (int leg = 0; leg < 6; ++leg) {
        if (a.idx[leg] != b.idx[leg]) {
          return a.idx[leg] < b.idx[leg];
        }
      }
      return false;
    });
    for (const Accepted &one : accepted) {
      CageIndex::Chain chain;
      chain.equator = equator;
      for (int leg = 0; leg < 6; ++leg) {
        chain.peri[leg] = one.peri[leg];
      }
      byEq[static_cast<std::size_t>(equator)].push_back(chain);
    }
  }
  flatten(byEq, cage_.chainOff, cage_.chains);
  for (int c = 0; c < static_cast<int>(cage_.chains.size()); ++c) {
    const auto &chain = cage_.chains[static_cast<std::size_t>(c)];
    touched[static_cast<std::size_t>(chain.equator)].push_back(c);
    for (int leg = 0; leg < 6; ++leg) {
      touched[static_cast<std::size_t>(chain.peri[leg])].push_back(c);
    }
  }
  flatten(touched, cage_.touchOff, cage_.touch);
  cage_.atomOff.assign(static_cast<std::size_t>(std::max(nA, 0)) + 1, 0);
  for (int r = 0; r < nR; ++r) {
    for (int t = topo_.ringOff[static_cast<std::size_t>(r)];
         t < topo_.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      const int atom = topo_.ringAtoms[static_cast<std::size_t>(t)];
      if (atom >= 0 && atom < nA) {
        ++cage_.atomOff[static_cast<std::size_t>(atom) + 1];
      }
    }
  }
  for (int a = 0; a < nA; ++a) {
    cage_.atomOff[static_cast<std::size_t>(a) + 1] += cage_.atomOff[static_cast<std::size_t>(a)];
  }
  cage_.atomRings.assign(static_cast<std::size_t>(cage_.atomOff[static_cast<std::size_t>(std::max(nA, 0))]), 0);
  std::vector<int> at = cage_.atomOff;
  for (int r = 0; r < nR; ++r) {
    for (int t = topo_.ringOff[static_cast<std::size_t>(r)];
         t < topo_.ringOff[static_cast<std::size_t>(r) + 1]; ++t) {
      const int atom = topo_.ringAtoms[static_cast<std::size_t>(t)];
      if (atom >= 0 && atom < nA) {
        cage_.atomRings[static_cast<std::size_t>(at[static_cast<std::size_t>(atom)]++)] = r;
      }
    }
  }
  storeZeroPattern(cage_.chainsAt, s_);
  cage_.chainsReady = true;
}

double Workspace::cageValue(Kind kind, int arg, const std::vector<double> &w,
                            std::vector<double> *sbar, std::vector<double> *wbar) {
  if (kind == Kind::PrismStacks) {
    ensurePrisms();
    double total = 0.0;
    for (const auto &pair : cage_.prisms) {
      if (arg != 0 && pair.n != arg) {
        continue;
      }
      const double wa = w[static_cast<std::size_t>(pair.a)];
      const double wb = w[static_cast<std::size_t>(pair.b)];
      if (sbar == nullptr) {
        if (wa == 0.0 || wb == 0.0) {
          continue;
        }
        double fwd[100];
        double rev[100];
        for (int i = 0; i < pair.n; ++i) {
          for (int j = 0; j < pair.n; ++j) {
            const int e = pair.bond[static_cast<std::size_t>(i * pair.n + j)];
            const double weight = e < 0 ? 0.0 : s_[static_cast<std::size_t>(e)];
            fwd[i * pair.n + j] = weight;
            rev[j * pair.n + i] = weight;
          }
        }
        const double either =
            1.0 - (1.0 - prismDir(fwd, pair.n)) * (1.0 - prismDir(rev, pair.n));
        total += wa * wb * either;
        continue;
      }
      const int n2 = pair.n * pair.n;
      StackDual fwd[100];
      StackDual rev[100];
      for (int i = 0; i < pair.n; ++i) {
        for (int j = 0; j < pair.n; ++j) {
          const int slot = i * pair.n + j;
          const int e = pair.bond[static_cast<std::size_t>(slot)];
          const double weight = e < 0 ? 0.0 : s_[static_cast<std::size_t>(e)];
          const StackDual b = e < 0 ? StackDual(weight) : StackDual::seed(weight, slot);
          fwd[slot] = b;
          rev[j * pair.n + i] = b;
        }
      }
      const StackDual either = 1.0 - (1.0 - prismDir(fwd, pair.n)) * (1.0 - prismDir(rev, pair.n));
      const StackDual term = StackDual::seed(wa, n2) * StackDual::seed(wb, n2 + 1) * either;
      total += term.v;
      for (int slot = 0; slot < n2; ++slot) {
        const int e = pair.bond[static_cast<std::size_t>(slot)];
        if (e >= 0) {
          (*sbar)[static_cast<std::size_t>(e)] += term.g[static_cast<std::size_t>(slot)];
        }
      }
      (*wbar)[static_cast<std::size_t>(pair.a)] += term.g[static_cast<std::size_t>(n2)];
      (*wbar)[static_cast<std::size_t>(pair.b)] += term.g[static_cast<std::size_t>(n2 + 1)];
    }
    return total;
  }

  ensureChains();
  const int nR = topo_.ringCount();
  const int nA = topo_.nAtoms;
  if (!cage_.basalReady || cage_.basalAt != s_) {
    cage_.basal.resize(topo_.hexPairs.size());
    for (std::size_t p = 0; p < topo_.hexPairs.size(); ++p) {
      cage_.basal[p] = basalDirections(topo_.hexPairs[p], s_);
    }
    cage_.basalAt = s_;
    cage_.basalReady = true;
  }
  const std::vector<BasalDirs> &dirs = cage_.basal;
  auto polyOf = [&](int pair, int dir) {
    return dir == 0 ? dirs[static_cast<std::size_t>(pair)].fwd
                    : dirs[static_cast<std::size_t>(pair)].rev;
  };
  std::vector<double> factor(cage_.contribs.size(), 0.0);
  std::vector<double> hc(static_cast<std::size_t>(std::max(nR, 0)), 0.0);
  std::vector<double> scratch;
  std::vector<double> dropped;
  for (int r = 0; r < nR; ++r) {
    const int c0 = cage_.contribOff[static_cast<std::size_t>(r)];
    const int c1 = cage_.contribOff[static_cast<std::size_t>(r) + 1];
    double none = 1.0;
    for (int c = c0; c < c1; ++c) {
      const auto &contrib = cage_.contribs[static_cast<std::size_t>(c)];
      const auto &pair = topo_.hexPairs[static_cast<std::size_t>(contrib.pair)];
      const double wa = w[static_cast<std::size_t>(pair.a)];
      const double wb = w[static_cast<std::size_t>(pair.b)];
      double f = 0.0;
      if (contrib.prism < 0) {
        f = wa * wb * dirs[static_cast<std::size_t>(contrib.pair)].either;
      } else {
        f = wa * wb * polyOf(contrib.pair, contrib.dir) * w[static_cast<std::size_t>(contrib.prism)];
      }
      factor[static_cast<std::size_t>(c)] = f;
      none *= 1.0 - f;
    }
    hc[static_cast<std::size_t>(r)] = 1.0 - none;
  }

  const int nChains = static_cast<int>(cage_.chains.size());
  std::vector<double> raw(static_cast<std::size_t>(std::max(nChains, 0)), 0.0);
  std::vector<double> open(static_cast<std::size_t>(std::max(nR, 0)), 0.0);
  std::vector<double> eq(static_cast<std::size_t>(std::max(nR, 0)), 0.0);
  std::vector<double> active(static_cast<std::size_t>(std::max(nChains, 0)), 0.0);
  for (int e = 0; e < nR; ++e) {
    const int c0 = cage_.chainOff[static_cast<std::size_t>(e)];
    const int c1 = cage_.chainOff[static_cast<std::size_t>(e) + 1];
    if (c0 == c1) {
      continue;
    }
    double none = 1.0;
    for (int c = c0; c < c1; ++c) {
      const auto &chain = cage_.chains[static_cast<std::size_t>(c)];
      double prod = w[static_cast<std::size_t>(chain.equator)];
      for (int leg = 0; leg < 6; ++leg) {
        prod *= w[static_cast<std::size_t>(chain.peri[leg])];
      }
      raw[static_cast<std::size_t>(c)] = prod;
      none *= 1.0 - prod;
      active[static_cast<std::size_t>(c)] = prod * (1.0 - hc[static_cast<std::size_t>(e)]);
    }
    open[static_cast<std::size_t>(e)] = 1.0 - none;
    eq[static_cast<std::size_t>(e)] =
        (1.0 - hc[static_cast<std::size_t>(e)]) * open[static_cast<std::size_t>(e)];
  }

  if (kind == Kind::EquatorCount) {
    double total = 0.0;
    for (int e = 0; e < nR; ++e) {
      total += eq[static_cast<std::size_t>(e)];
    }
    if (sbar == nullptr) {
      return total;
    }
    std::vector<double> hcBar(static_cast<std::size_t>(nR), 0.0);
    std::vector<double> rawBar(static_cast<std::size_t>(std::max(nChains, 0)), 0.0);
    for (int e = 0; e < nR; ++e) {
      const double g = 1.0;
      hcBar[static_cast<std::size_t>(e)] -= g * open[static_cast<std::size_t>(e)];
      const int c0 = cage_.chainOff[static_cast<std::size_t>(e)];
      const int c1 = cage_.chainOff[static_cast<std::size_t>(e) + 1];
      if (c0 == c1 || g == 0.0) {
        continue;
      }
      const double openScale = g * (1.0 - hc[static_cast<std::size_t>(e)]);
      scratch.resize(static_cast<std::size_t>(c1 - c0));
      for (int c = c0; c < c1; ++c) {
        scratch[static_cast<std::size_t>(c - c0)] = 1.0 - raw[static_cast<std::size_t>(c)];
      }
      leaveOneOut(scratch, dropped);
      for (int c = c0; c < c1; ++c) {
        rawBar[static_cast<std::size_t>(c)] +=
            openScale * dropped[static_cast<std::size_t>(c - c0)];
      }
    }
    std::vector<double> wAdj(w.size(), 0.0);
    for (int c = 0; c < nChains; ++c) {
      const double g = rawBar[static_cast<std::size_t>(c)];
      if (g == 0.0) {
        continue;
      }
      const auto &chain = cage_.chains[static_cast<std::size_t>(c)];
      int ids[7] = {chain.equator, chain.peri[0], chain.peri[1], chain.peri[2],
                    chain.peri[3], chain.peri[4], chain.peri[5]};
      scratch.resize(7);
      for (int i = 0; i < 7; ++i) {
        scratch[static_cast<std::size_t>(i)] = w[static_cast<std::size_t>(ids[i])];
      }
      leaveOneOut(scratch, dropped);
      for (int i = 0; i < 7; ++i) {
        wAdj[static_cast<std::size_t>(ids[i])] += g * dropped[static_cast<std::size_t>(i)];
      }
    }
    for (std::size_t i = 0; i < wAdj.size(); ++i) {
      (*wbar)[i] += wAdj[i];
    }
    auto scatter = [&](int ring, double scale) {
      const int c0 = cage_.contribOff[static_cast<std::size_t>(ring)];
      const int c1 = cage_.contribOff[static_cast<std::size_t>(ring) + 1];
      if (scale == 0.0 || c0 == c1) {
        return;
      }
      scratch.resize(static_cast<std::size_t>(c1 - c0));
      for (int c = c0; c < c1; ++c) {
        scratch[static_cast<std::size_t>(c - c0)] = 1.0 - factor[static_cast<std::size_t>(c)];
      }
      leaveOneOut(scratch, dropped);
      for (int c = c0; c < c1; ++c) {
        const double fBar = scale * dropped[static_cast<std::size_t>(c - c0)];
        if (fBar == 0.0) {
          continue;
        }
        const auto &one = cage_.contribs[static_cast<std::size_t>(c)];
        const auto &pair = topo_.hexPairs[static_cast<std::size_t>(one.pair)];
        const double wa = w[static_cast<std::size_t>(pair.a)];
        const double wb = w[static_cast<std::size_t>(pair.b)];
        const auto &dir = dirs[static_cast<std::size_t>(one.pair)];
        if (one.prism < 0) {
          (*wbar)[static_cast<std::size_t>(pair.a)] += fBar * wb * dir.either;
          (*wbar)[static_cast<std::size_t>(pair.b)] += fBar * wa * dir.either;
          const double bond = fBar * wa * wb;
          for (int slot = 0; slot < 36; ++slot) {
            const int e = pair.bond[static_cast<std::size_t>(slot)];
            if (e >= 0) {
              (*sbar)[static_cast<std::size_t>(e)] += bond * dir.deither[static_cast<std::size_t>(slot)];
            }
          }
        } else {
          const double poly = one.dir == 0 ? dir.fwd : dir.rev;
          const auto &dpoly = one.dir == 0 ? dir.dfwd : dir.drev;
          const double wk = w[static_cast<std::size_t>(one.prism)];
          (*wbar)[static_cast<std::size_t>(one.prism)] += fBar * wa * wb * poly;
          (*wbar)[static_cast<std::size_t>(pair.a)] += fBar * wk * wb * poly;
          (*wbar)[static_cast<std::size_t>(pair.b)] += fBar * wk * wa * poly;
          const double bond = fBar * wk * wa * wb;
          for (int slot = 0; slot < 36; ++slot) {
            const int e = pair.bond[static_cast<std::size_t>(slot)];
            if (e >= 0) {
              (*sbar)[static_cast<std::size_t>(e)] += bond * dpoly[static_cast<std::size_t>(slot)];
            }
          }
        }
      }
    };
    for (int r = 0; r < nR; ++r) {
      scatter(r, hcBar[static_cast<std::size_t>(r)]);
    }
    return total;
  }

  std::vector<double> ddc(static_cast<std::size_t>(std::max(nR, 0)), 0.0);
  for (int r = 0; r < nR; ++r) {
    const int t0 = cage_.touchOff[static_cast<std::size_t>(r)];
    const int t1 = cage_.touchOff[static_cast<std::size_t>(r) + 1];
    double none = 1.0;
    for (int t = t0; t < t1; ++t) {
      none *= 1.0 - active[static_cast<std::size_t>(cage_.touch[static_cast<std::size_t>(t)])];
    }
    ddc[static_cast<std::size_t>(r)] = 1.0 - none;
  }
  std::vector<double> h(static_cast<std::size_t>(std::max(nA, 0)), 0.0);
  std::vector<double> d(static_cast<std::size_t>(std::max(nA, 0)), 0.0);
  for (int i = 0; i < nA; ++i) {
    double noneH = 1.0;
    double noneD = 1.0;
    const int a0 = cage_.atomOff[static_cast<std::size_t>(i)];
    const int a1 = cage_.atomOff[static_cast<std::size_t>(i) + 1];
    for (int t = a0; t < a1; ++t) {
      const int r = cage_.atomRings[static_cast<std::size_t>(t)];
      noneH *= 1.0 - hc[static_cast<std::size_t>(r)];
      noneD *= 1.0 - ddc[static_cast<std::size_t>(r)];
    }
    h[static_cast<std::size_t>(i)] = 1.0 - noneH;
    d[static_cast<std::size_t>(i)] = 1.0 - noneD;
  }
  double total = 0.0;
  std::vector<double> hBar(static_cast<std::size_t>(std::max(nA, 0)), 0.0);
  std::vector<double> dBar(static_cast<std::size_t>(std::max(nA, 0)), 0.0);
  for (const int i : selected_) {
    if (i < 0 || i >= nA) {
      continue;
    }
    const double hi = h[static_cast<std::size_t>(i)];
    const double di = d[static_cast<std::size_t>(i)];
    double term = 0.0;
    double dh = 0.0;
    double dd = 0.0;
    if (arg == 0) {
      term = (1.0 - hi) * (1.0 - di);
      dh = -(1.0 - di);
      dd = -(1.0 - hi);
    } else if (arg == 1) {
      term = hi * (1.0 - di);
      dh = 1.0 - di;
      dd = -hi;
    } else if (arg == 2) {
      term = (1.0 - hi) * di;
      dh = -di;
      dd = 1.0 - hi;
    } else {
      term = hi * di;
      dh = di;
      dd = hi;
    }
    total += term;
    hBar[static_cast<std::size_t>(i)] = dh;
    dBar[static_cast<std::size_t>(i)] = dd;
  }
  if (sbar == nullptr) {
    return total;
  }
  std::vector<double> hcBar(static_cast<std::size_t>(nR), 0.0);
  std::vector<double> ddcBar(static_cast<std::size_t>(nR), 0.0);
  for (int i = 0; i < nA; ++i) {
    const int a0 = cage_.atomOff[static_cast<std::size_t>(i)];
    const int a1 = cage_.atomOff[static_cast<std::size_t>(i) + 1];
    if (a0 == a1) {
      continue;
    }
    const int nHere = a1 - a0;
    if (hBar[static_cast<std::size_t>(i)] != 0.0) {
      scratch.resize(static_cast<std::size_t>(nHere));
      for (int t = a0; t < a1; ++t) {
        const int r = cage_.atomRings[static_cast<std::size_t>(t)];
        scratch[static_cast<std::size_t>(t - a0)] = 1.0 - hc[static_cast<std::size_t>(r)];
      }
      leaveOneOut(scratch, dropped);
      for (int t = a0; t < a1; ++t) {
        const int r = cage_.atomRings[static_cast<std::size_t>(t)];
        hcBar[static_cast<std::size_t>(r)] +=
            hBar[static_cast<std::size_t>(i)] * dropped[static_cast<std::size_t>(t - a0)];
      }
    }
    if (dBar[static_cast<std::size_t>(i)] != 0.0) {
      scratch.resize(static_cast<std::size_t>(nHere));
      for (int t = a0; t < a1; ++t) {
        const int r = cage_.atomRings[static_cast<std::size_t>(t)];
        scratch[static_cast<std::size_t>(t - a0)] = 1.0 - ddc[static_cast<std::size_t>(r)];
      }
      leaveOneOut(scratch, dropped);
      for (int t = a0; t < a1; ++t) {
        const int r = cage_.atomRings[static_cast<std::size_t>(t)];
        ddcBar[static_cast<std::size_t>(r)] +=
            dBar[static_cast<std::size_t>(i)] * dropped[static_cast<std::size_t>(t - a0)];
      }
    }
  }
  std::vector<double> activeBar(static_cast<std::size_t>(std::max(nChains, 0)), 0.0);
  for (int r = 0; r < nR; ++r) {
    const double g = ddcBar[static_cast<std::size_t>(r)];
    if (g == 0.0) {
      continue;
    }
    const int t0 = cage_.touchOff[static_cast<std::size_t>(r)];
    const int t1 = cage_.touchOff[static_cast<std::size_t>(r) + 1];
    scratch.resize(static_cast<std::size_t>(t1 - t0));
    for (int t = t0; t < t1; ++t) {
      scratch[static_cast<std::size_t>(t - t0)] =
          1.0 - active[static_cast<std::size_t>(cage_.touch[static_cast<std::size_t>(t)])];
    }
    leaveOneOut(scratch, dropped);
    for (int t = t0; t < t1; ++t) {
      const int c = cage_.touch[static_cast<std::size_t>(t)];
      activeBar[static_cast<std::size_t>(c)] += g * dropped[static_cast<std::size_t>(t - t0)];
    }
  }
  std::vector<double> rawBar(static_cast<std::size_t>(std::max(nChains, 0)), 0.0);
  for (int c = 0; c < nChains; ++c) {
    const double g = activeBar[static_cast<std::size_t>(c)];
    if (g == 0.0) {
      continue;
    }
    const int e = cage_.chains[static_cast<std::size_t>(c)].equator;
    rawBar[static_cast<std::size_t>(c)] += g * (1.0 - hc[static_cast<std::size_t>(e)]);
    hcBar[static_cast<std::size_t>(e)] -= g * raw[static_cast<std::size_t>(c)];
  }
  for (int c = 0; c < nChains; ++c) {
    const double g = rawBar[static_cast<std::size_t>(c)];
    if (g == 0.0) {
      continue;
    }
    const auto &chain = cage_.chains[static_cast<std::size_t>(c)];
    int ids[7] = {chain.equator, chain.peri[0], chain.peri[1], chain.peri[2],
                  chain.peri[3], chain.peri[4], chain.peri[5]};
    scratch.resize(7);
    for (int i = 0; i < 7; ++i) {
      scratch[static_cast<std::size_t>(i)] = w[static_cast<std::size_t>(ids[i])];
    }
    leaveOneOut(scratch, dropped);
    for (int i = 0; i < 7; ++i) {
      (*wbar)[static_cast<std::size_t>(ids[i])] += g * dropped[static_cast<std::size_t>(i)];
    }
  }
  for (int r = 0; r < nR; ++r) {
    const double scale = hcBar[static_cast<std::size_t>(r)];
    const int c0 = cage_.contribOff[static_cast<std::size_t>(r)];
    const int c1 = cage_.contribOff[static_cast<std::size_t>(r) + 1];
    if (scale == 0.0 || c0 == c1) {
      continue;
    }
    scratch.resize(static_cast<std::size_t>(c1 - c0));
    for (int c = c0; c < c1; ++c) {
      scratch[static_cast<std::size_t>(c - c0)] = 1.0 - factor[static_cast<std::size_t>(c)];
    }
    leaveOneOut(scratch, dropped);
    for (int c = c0; c < c1; ++c) {
      const double fBar = scale * dropped[static_cast<std::size_t>(c - c0)];
      if (fBar == 0.0) {
        continue;
      }
      const auto &one = cage_.contribs[static_cast<std::size_t>(c)];
      const auto &pair = topo_.hexPairs[static_cast<std::size_t>(one.pair)];
      const double wa = w[static_cast<std::size_t>(pair.a)];
      const double wb = w[static_cast<std::size_t>(pair.b)];
      const auto &dir = dirs[static_cast<std::size_t>(one.pair)];
      if (one.prism < 0) {
        (*wbar)[static_cast<std::size_t>(pair.a)] += fBar * wb * dir.either;
        (*wbar)[static_cast<std::size_t>(pair.b)] += fBar * wa * dir.either;
        const double bond = fBar * wa * wb;
        for (int slot = 0; slot < 36; ++slot) {
          const int e = pair.bond[static_cast<std::size_t>(slot)];
          if (e >= 0) {
            (*sbar)[static_cast<std::size_t>(e)] += bond * dir.deither[static_cast<std::size_t>(slot)];
          }
        }
      } else {
        const double poly = one.dir == 0 ? dir.fwd : dir.rev;
        const auto &dpoly = one.dir == 0 ? dir.dfwd : dir.drev;
        const double wk = w[static_cast<std::size_t>(one.prism)];
        (*wbar)[static_cast<std::size_t>(one.prism)] += fBar * wa * wb * poly;
        (*wbar)[static_cast<std::size_t>(pair.a)] += fBar * wk * wb * poly;
        (*wbar)[static_cast<std::size_t>(pair.b)] += fBar * wk * wa * poly;
        const double bond = fBar * wk * wa * wb;
        for (int slot = 0; slot < 36; ++slot) {
          const int e = pair.bond[static_cast<std::size_t>(slot)];
          if (e >= 0) {
            (*sbar)[static_cast<std::size_t>(e)] += bond * dpoly[static_cast<std::size_t>(slot)];
          }
        }
      }
    }
  }
  return total;
}

} // namespace smooth
