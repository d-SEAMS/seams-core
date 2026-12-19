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

#include <ring_count.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>


// Summed weight of each simple cycle of length 3 to 6. The weight is the
// product of the bond weights on the cycle, times (1 - s) on every chord at
// ring distance 2, times G on every chord at ring distance 3. Each cycle is
// accumulated once, at its lowest vertex, in the neighbourhood-walk order:
// triangles and squares from the neighbour pairs, pentagons from one double
// product per meeting of a 2-path and a 3-path, hexagons from the positive
// join of two 3-paths. Sources are added in index order as double-double
// pairs so the rounded double does not depend on the width of long double.
//
// G is the product over the neighbours of the higher index, on both orders,
// and 0 outside the unweighted distance-3 ball. The
// same joins run for every frame. A dense table is only storage: above
// 2048 atoms (64 MiB for the bond and gap tables) the gap fill and the
// pentagon and hexagon joins read bonds and gaps from open-addressed rows,
// and triangles and squares binary-search the neighbour list. A ring
// longer than 6 stays on the stored-cycle walk. No degree cut and no
// search-step cap is applied to a count.

namespace {

constexpr int kMatrixAtoms = 2048;

struct DD {
  double hi;
  double lo;
};

inline DD twoSum(double a, double b) {
  const double s = a + b;
  const double v = s - a;
  const double e = (a - (s - v)) + (b - v);
  return {s, e};
}

inline DD twoProd(double a, double b) {
  const double p = a * b;
  const double e = std::fma(a, b, -p);
  return {p, e};
}

inline DD ddAdd(DD a, DD b) {
  const DD s = twoSum(a.hi, b.hi);
  const DD t = twoSum(a.lo, b.lo);
  const DD c = twoSum(s.hi, s.lo + t.hi);
  return twoSum(c.hi, c.lo + t.lo);
}

inline DD ddMul(DD a, DD b) {
  const DD p = twoProd(a.hi, b.hi);
  return twoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}

inline DD ddMul(DD a, double b) {
  const DD p = twoProd(a.hi, b);
  return twoSum(p.hi, p.lo + a.lo * b);
}

struct Gap {
  int j = 0;
  double g = 0.0;
};

// Open-addressed id to weight. Empty slots hold key -1. Each row is at most
// half full, so a missing id stops at an empty slot. The stored weight is the
// first one inserted, which is the lower_bound hit when the row was sorted.
struct SparsePairs {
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
      if (cap >= (static_cast<std::size_t>(1) << 30)) {
        throw std::bad_alloc();
      }
      cap <<= 1;
    }
    return static_cast<int>(cap);
  }

  // Slots are addressed by int offsets, so a table past INT_MAX slots is
  // refused instead of wrapping.
  void reset(const std::vector<int> &counts) {
    const int n = static_cast<int>(counts.size());
    off.assign(static_cast<std::size_t>(n) + 1, 0);
    std::size_t total = 0;
    for (int i = 0; i < n; ++i) {
      total += static_cast<std::size_t>(capOf(counts[static_cast<std::size_t>(i)]));
      if (total > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::bad_alloc();
      }
      off[static_cast<std::size_t>(i) + 1] = static_cast<int>(total);
    }
    key.assign(total, -1);
    val.assign(total, 0.0);
  }

  void insertNew(int i, int id, double v) {
    const int begin = off[static_cast<std::size_t>(i)];
    const int cap = off[static_cast<std::size_t>(i) + 1] - begin;
    if (cap == 0) {
      return;
    }
    const int mask = cap - 1;
    const std::uint32_t mixed = static_cast<std::uint32_t>(id) * 2654435761u;
    int slot = static_cast<int>(mixed & static_cast<std::uint32_t>(mask));
    for (;;) {
      const int found = key[static_cast<std::size_t>(begin + slot)];
      if (found == id) {
        return;
      }
      if (found < 0) {
        key[static_cast<std::size_t>(begin + slot)] = id;
        val[static_cast<std::size_t>(begin + slot)] = v;
        return;
      }
      slot = (slot + 1) & mask;
    }
  }

  double find(int i, int id) const {
    const int begin = off[static_cast<std::size_t>(i)];
    const int cap = off[static_cast<std::size_t>(i) + 1] - begin;
    if (cap == 0) {
      return 0.0;
    }
    const int mask = cap - 1;
    const std::uint32_t mixed = static_cast<std::uint32_t>(id) * 2654435761u;
    int slot = static_cast<int>(mixed & static_cast<std::uint32_t>(mask));
    for (;;) {
      const int found = key[static_cast<std::size_t>(begin + slot)];
      if (found == id) {
        return val[static_cast<std::size_t>(begin + slot)];
      }
      if (found < 0) {
        return 0.0;
      }
      slot = (slot + 1) & mask;
    }
  }
};

void loadBonds(SparsePairs &dst, int n, const std::vector<int> &off, const std::vector<int> &col,
               const std::vector<double> &wcol) {
  std::vector<int> counts(static_cast<std::size_t>(n), 0);
  for (int i = 0; i < n; ++i) {
    counts[static_cast<std::size_t>(i)] =
        off[static_cast<std::size_t>(i) + 1] - off[static_cast<std::size_t>(i)];
  }
  dst.reset(counts);
  for (int i = 0; i < n; ++i) {
    const int b0 = off[static_cast<std::size_t>(i)];
    const int b1 = off[static_cast<std::size_t>(i) + 1];
    for (int e = b0; e < b1; ++e) {
      dst.insertNew(i, col[static_cast<std::size_t>(e)], wcol[static_cast<std::size_t>(e)]);
    }
  }
}

void loadGaps(SparsePairs &dst, const std::vector<std::vector<Gap>> &gaps) {
  std::vector<int> counts(gaps.size(), 0);
  for (std::size_t i = 0; i < gaps.size(); ++i) {
    counts[i] = static_cast<int>(gaps[i].size());
  }
  dst.reset(counts);
  for (std::size_t i = 0; i < gaps.size(); ++i) {
    for (const Gap &g : gaps[i]) {
      dst.insertNew(static_cast<int>(i), g.j, g.g);
    }
  }
}

double csrWeight(const std::vector<int> &off, const std::vector<int> &col,
                 const std::vector<double> &wcol, int i, int j) {
  const int b0 = off[static_cast<std::size_t>(i)];
  const int b1 = off[static_cast<std::size_t>(i) + 1];
  const auto begin = col.begin() + b0;
  const auto end = col.begin() + b1;
  const auto it = std::lower_bound(begin, end, j);
  if (it == end || *it != j) {
    return 0.0;
  }
  return wcol[static_cast<std::size_t>(it - col.begin())];
}

void fillGaps(int n, const std::vector<double> &bond, const std::vector<int> &off,
              const std::vector<int> &col, const std::vector<double> &wcol,
              const std::vector<std::vector<int>> &nbr, std::vector<std::vector<Gap>> &gaps,
              std::vector<double> &gapM) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  const bool dense = !bond.empty();
  SparsePairs fastBonds;
  if (!dense) {
    loadBonds(fastBonds, n, off, col, wcol);
  }
  auto at = [&](int i, int j) {
    if (dense) {
      return bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
    }
    return fastBonds.find(i, j);
  };
  std::vector<int> dist(nSz, -1);
  std::vector<int> bfs(nSz);
  std::vector<int> seen(nSz, 0);
  int mark = 0;
  if (!dense) {
    gaps.assign(nSz, {});
  }
  std::fill(gapM.begin(), gapM.end(), 0.0);
  for (int i = 0; i < n; ++i) {
    ++mark;
    if (mark == 0) {
      std::fill(seen.begin(), seen.end(), 0);
      mark = 1;
    }
    int head = 0;
    int tail = 0;
    seen[static_cast<std::size_t>(i)] = mark;
    dist[static_cast<std::size_t>(i)] = 0;
    bfs[static_cast<std::size_t>(tail++)] = i;
    while (head < tail) {
      const int u = bfs[static_cast<std::size_t>(head++)];
      if (dist[static_cast<std::size_t>(u)] == 3) {
        continue;
      }
      for (const int v : nbr[static_cast<std::size_t>(u)]) {
        if (seen[static_cast<std::size_t>(v)] == mark) {
          continue;
        }
        seen[static_cast<std::size_t>(v)] = mark;
        dist[static_cast<std::size_t>(v)] = dist[static_cast<std::size_t>(u)] + 1;
        bfs[static_cast<std::size_t>(tail++)] = v;
      }
    }
    for (int t = 0; t < tail; ++t) {
      const int j = bfs[static_cast<std::size_t>(t)];
      if (j <= i) {
        continue;
      }
      const int dij = dist[static_cast<std::size_t>(j)];
      if (dij <= 0 || dij > 3) {
        continue;
      }
      double open = 1.0 - at(i, j);
      if (open == 0.0) {
        continue;
      }
      for (const int k : nbr[static_cast<std::size_t>(j)]) {
        const double bik = at(i, k);
        if (bik == 0.0) {
          continue;
        }
        const double bjk = at(j, k);
        open *= 1.0 - bik * bjk;
        if (open == 0.0) {
          break;
        }
      }
      if (open == 0.0) {
        continue;
      }
      if (dense) {
        gapM[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)] = open;
        gapM[nSz * static_cast<std::size_t>(j) + static_cast<std::size_t>(i)] = open;
      } else {
        gaps[static_cast<std::size_t>(i)].push_back({j, open});
        gaps[static_cast<std::size_t>(j)].push_back({i, open});
      }
    }
    for (int t = 0; t < tail; ++t) {
      dist[static_cast<std::size_t>(bfs[static_cast<std::size_t>(t)])] = -1;
    }
  }
  if (!dense) {
    for (int i = 0; i < n; ++i) {
      auto &row = gaps[static_cast<std::size_t>(i)];
      std::sort(row.begin(), row.end(),
                [](const Gap &a, const Gap &b) { return a.j < b.j; });
    }
  }
}

void writeSums(int maxRing, DD tri, DD sq, DD pent, DD hex,
               std::vector<double> &out) {
  if (maxRing >= 3) {
    out[3] = tri.hi + tri.lo;
  }
  if (maxRing >= 4) {
    out[4] = sq.hi + sq.lo;
  }
  if (maxRing >= 5) {
    out[5] = pent.hi + pent.lo;
  }
  if (maxRing >= 6) {
    out[6] = hex.hi + hex.lo;
  }
  DD total{0.0, 0.0};
  if (maxRing >= 3) {
    total = ddAdd(total, tri);
  }
  if (maxRing >= 4) {
    total = ddAdd(total, sq);
  }
  if (maxRing >= 5) {
    total = ddAdd(total, pent);
  }
  if (maxRing >= 6) {
    total = ddAdd(total, hex);
  }
  out[0] = total.hi + total.lo;
}

struct SqPath {
  int u = 0;
  int c = 0;
  double w = 0.0;
};

template <bool Dense>
void addShort(int n, int maxRing, int s, const std::vector<int> &off, const std::vector<int> &col,
              const std::vector<double> &wcol, const std::vector<double> &bond, DD &tri,
              DD &sq, std::vector<SqPath> &paths, std::vector<int> &link,
              std::vector<int> &touched, std::vector<int> &idx, std::vector<int> &head) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  auto at = [&](int i, int j) {
    if constexpr (Dense) {
      return bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
    } else {
      return csrWeight(off, col, wcol, i, j);
    }
  };
  const int b0 = off[static_cast<std::size_t>(s)];
  const int b1 = off[static_cast<std::size_t>(s) + 1];
  DD triS{0.0, 0.0};
  DD sqS{0.0, 0.0};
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
        triS = ddAdd(triS, ddMul(twoProd(at(s, a), at(s, b)), sab));
      }
    }
  }
  tri = ddAdd(tri, triS);
  if (maxRing < 4) {
    return;
  }
  paths.clear();
  touched.clear();
  for (int ia = b0; ia < b1; ++ia) {
    const int u = col[static_cast<std::size_t>(ia)];
    const double su = at(s, u);
    if (u <= s || su == 0.0) {
      continue;
    }
    const int u0 = off[static_cast<std::size_t>(u)];
    const int u1 = off[static_cast<std::size_t>(u) + 1];
    for (int ib = u0; ib < u1; ++ib) {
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
    for (int i = head[static_cast<std::size_t>(c)]; i >= 0; i = link[static_cast<std::size_t>(i)]) {
      idx.push_back(i);
    }
    head[static_cast<std::size_t>(c)] = -1;
    const double fsc = 1.0 - at(s, c);
    if (fsc == 0.0) {
      continue;
    }
    for (std::size_t i = 0; i < idx.size(); ++i) {
      const SqPath &pi = paths[static_cast<std::size_t>(idx[i])];
      for (std::size_t j = 0; j < i; ++j) {
        const SqPath &pj = paths[static_cast<std::size_t>(idx[j])];
        if (pi.u == pj.u) {
          continue;
        }
        const double fuv = 1.0 - at(pi.u, pj.u);
        if (fuv == 0.0) {
          continue;
        }
        sqS = ddAdd(sqS, ddMul(ddMul(twoProd(pi.w, pj.w), fsc), fuv));
      }
    }
  }
  sq = ddAdd(sq, sqS);
}


template <bool Precise>
void addPentagonsImpl(int n, int maxRing, const std::vector<double> &bond, const std::vector<int> &off,
                      const std::vector<int> &col, const std::vector<double> &wcol,
                      DD &pent) {
  using Wt = std::conditional_t<Precise, DD, double>;
  if (maxRing < 5) {
    return;
  }
  const std::size_t nSz = static_cast<std::size_t>(n);
  const bool dense = !bond.empty();
  SparsePairs fastBonds;
  if (!dense) {
    loadBonds(fastBonds, n, off, col, wcol);
  }
  auto at = [&](int i, int j) {
    if (dense) {
      return bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
    }
    return fastBonds.find(i, j);
  };
  struct LongPath {
    int u = 0;
    int v = 0;
    Wt w{};
  };
  std::vector<std::vector<std::pair<int, Wt>>> shorts(nSz);
  std::vector<std::vector<LongPath>> longs(nSz);
  std::vector<int> shortTouch;
  std::vector<int> longTouch;
  for (int s = 0; s < n; ++s) {
    DD part{0.0, 0.0};
    shortTouch.clear();
    longTouch.clear();
    const int b0 = off[static_cast<std::size_t>(s)];
    const int b1 = off[static_cast<std::size_t>(s) + 1];
    for (int ia = b0; ia < b1; ++ia) {
      const int u = col[static_cast<std::size_t>(ia)];
      const double su = at(s, u);
      if (u <= s || su == 0.0) {
        continue;
      }
      for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
        const int c = col[static_cast<std::size_t>(ib)];
        if (c <= s || c == u || at(u, c) == 0.0 || 1.0 - at(s, c) == 0.0) {
          continue;
        }
        if (shorts[static_cast<std::size_t>(c)].empty()) {
          shortTouch.push_back(c);
        }
        if constexpr (Precise) {
          shorts[static_cast<std::size_t>(c)].push_back({u, twoProd(su, at(u, c))});
        } else {
          shorts[static_cast<std::size_t>(c)].push_back({u, su * at(u, c)});
        }
      }
    }
    for (int ia = b0; ia < b1; ++ia) {
      const int u = col[static_cast<std::size_t>(ia)];
      const double su = at(s, u);
      if (u <= s || su == 0.0) {
        continue;
      }
      for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1]; ++ib) {
        const int v = col[static_cast<std::size_t>(ib)];
        const double suv = at(u, v);
        const double fsv = 1.0 - at(s, v);
        if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
          continue;
        }
        const Wt left = [&]() -> Wt {
          if constexpr (Precise) {
            return ddMul(twoProd(su, suv), twoSum(1.0, -at(s, v)));
          } else {
            return su * suv * fsv;
          }
        }();
        for (int ic = off[static_cast<std::size_t>(v)]; ic < off[static_cast<std::size_t>(v) + 1];
             ++ic) {
          const int c = col[static_cast<std::size_t>(ic)];
          if (c <= s || c == u || c == v || shorts[static_cast<std::size_t>(c)].empty() ||
              at(v, c) == 0.0 || 1.0 - at(u, c) == 0.0) {
            continue;
          }
          if (longs[static_cast<std::size_t>(c)].empty()) {
            longTouch.push_back(c);
          }
          if constexpr (Precise) {
            longs[static_cast<std::size_t>(c)].push_back(
                {u, v, ddMul(ddMul(left, at(v, c)), twoSum(1.0, -at(u, c)))});
          } else {
            longs[static_cast<std::size_t>(c)].push_back(
                {u, v, left * at(v, c) * (1.0 - at(u, c))});
          }
        }
      }
    }
    std::sort(shortTouch.begin(), shortTouch.end());
    for (const int c : shortTouch) {
      const Wt fsc = [&]() -> Wt {
        if constexpr (Precise) {
          return twoSum(1.0, -at(s, c));
        } else {
          return 1.0 - at(s, c);
        }
      }();
      for (const auto &sh : shorts[static_cast<std::size_t>(c)]) {
        for (const auto &lg : longs[static_cast<std::size_t>(c)]) {
          if (sh.first >= lg.u || sh.first == lg.v) {
            continue;
          }
          const double fad = 1.0 - at(sh.first, lg.v);
          const double fab = 1.0 - at(sh.first, lg.u);
          if (fad == 0.0 || fab == 0.0) {
            continue;
          }
          if constexpr (Precise) {
            const DD prod =
                ddMul(ddMul(ddMul(ddMul(sh.second, lg.w), fsc),
                            twoSum(1.0, -at(sh.first, lg.v))),
                      twoSum(1.0, -at(sh.first, lg.u)));
            part = ddAdd(part, prod);
          } else {
            const DD prod = ddMul(ddMul(ddMul(twoProd(sh.second, lg.w), fsc), fad), fab);
            part = ddAdd(part, prod);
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
    pent = ddAdd(pent, part);
  }
}

void addPentagons(int n, int maxRing, const std::vector<double> &bond, const std::vector<int> &off,
                  const std::vector<int> &col, const std::vector<double> &wcol,
                  DD &pent) {
  // A short frame keeps every factor in double-double so the rounded double
  // matches an exact rational product. A long frame stores the same products
  // in double; on those frames the two roundings have matched.
  if (n <= 48) {
    addPentagonsImpl<true>(n, maxRing, bond, off, col, wcol, pent);
  } else {
    addPentagonsImpl<false>(n, maxRing, bond, off, col, wcol, pent);
  }
}


void addHexagonsWalk(int n, const std::vector<double> &bond, const std::vector<double> &gapM,
                     const std::vector<int> &off, const std::vector<int> &col,
                     const std::vector<double> &wcol,
                     const std::vector<std::vector<Gap>> &gaps, DD &hex) {
  const std::size_t nSz = static_cast<std::size_t>(n);
  const bool dense = !bond.empty();
  SparsePairs fastBonds;
  SparsePairs fastGaps;
  if (!dense) {
    loadBonds(fastBonds, n, off, col, wcol);
    loadGaps(fastGaps, gaps);
  }
  auto at = [&](int i, int j) {
    if (dense) {
      return bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
    }
    return fastBonds.find(i, j);
  };
  auto gAt = [&](int i, int j) {
    if (!gapM.empty()) {
      return gapM[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)];
    }
    return fastGaps.find(i, j);
  };
  struct LongPath {
    int u = 0;
    int v = 0;
    double w = 0.0;
  };
  std::vector<std::vector<LongPath>> longs(nSz);
  std::vector<int> hexTouch;
  std::vector<int> group;
  std::vector<int> stop;
  std::vector<int> ds;
  std::vector<double> gd;
  // A sparse chord test used to binary-search the neighbour row on every
  // candidate. One dense row, filled from that neighbour list and cleared
  // by the ids it wrote, is the same weight and an index.
  std::vector<double> brow;
  std::vector<int> browTouch;
  int browBuilt = -1;
  auto bondLine = [&](int b) -> const double * {
    if (brow.empty()) {
      brow.assign(nSz, 0.0);
    }
    if (browBuilt == b) {
      return brow.data();
    }
    for (const int nb : browTouch) {
      brow[static_cast<std::size_t>(nb)] = 0.0;
    }
    browTouch.clear();
    const int e0 = off[static_cast<std::size_t>(b)];
    const int e1 = off[static_cast<std::size_t>(b) + 1];
    for (int e = e0; e < e1; ++e) {
      const int nb = col[static_cast<std::size_t>(e)];
      if (brow[static_cast<std::size_t>(nb)] == 0.0) {
        brow[static_cast<std::size_t>(nb)] = wcol[static_cast<std::size_t>(e)];
        browTouch.push_back(nb);
      }
    }
    browBuilt = b;
    return brow.data();
  };
  for (int s = 0; s < n; ++s) {
    DD part{0.0, 0.0};
    hexTouch.clear();
    const int b0 = off[static_cast<std::size_t>(s)];
    const int b1 = off[static_cast<std::size_t>(s) + 1];
    for (int ia = b0; ia < b1; ++ia) {
      const int u = col[static_cast<std::size_t>(ia)];
      const double su = at(s, u);
      if (u <= s || su == 0.0) {
        continue;
      }
      for (int ib = off[static_cast<std::size_t>(u)]; ib < off[static_cast<std::size_t>(u) + 1];
           ++ib) {
        const int v = col[static_cast<std::size_t>(ib)];
        const double suv = at(u, v);
        const double fsv = 1.0 - at(s, v);
        if (v <= s || v == u || suv == 0.0 || fsv == 0.0) {
          continue;
        }
        const double left = su * suv * fsv;
        for (int ic = off[static_cast<std::size_t>(v)]; ic < off[static_cast<std::size_t>(v) + 1];
             ++ic) {
          const int c = col[static_cast<std::size_t>(ic)];
          if (c <= s || c == u || c == v || gAt(s, c) == 0.0 || at(v, c) == 0.0 ||
              1.0 - at(u, c) == 0.0) {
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
      const double gsc = gAt(s, c);
      if (gsc == 0.0) {
        ps.clear();
        continue;
      }
      std::sort(ps.begin(), ps.end(), [](const LongPath &a, const LongPath &b) {
        return a.u < b.u || (a.u == b.u && a.v < b.v);
      });
      group.clear();
      stop.clear();
      for (int i = 0; i < static_cast<int>(ps.size());) {
        const int u = ps[static_cast<std::size_t>(i)].u;
        int j = i + 1;
        while (j < static_cast<int>(ps.size()) && ps[static_cast<std::size_t>(j)].u == u) {
          ++j;
        }
        group.push_back(i);
        stop.push_back(j);
        i = j;
      }
      DD joined{0.0, 0.0};
      for (int ia = 0; ia < static_cast<int>(group.size()); ++ia) {
        const int a = ps[static_cast<std::size_t>(group[static_cast<std::size_t>(ia)])].u;
        for (int ie = ia + 1; ie < static_cast<int>(group.size()); ++ie) {
          const int e = ps[static_cast<std::size_t>(group[static_cast<std::size_t>(ie)])].u;
          const double chord = 1.0 - at(a, e);
          if (chord == 0.0) {
            continue;
          }
          ds.clear();
          gd.clear();
          for (int i = group[static_cast<std::size_t>(ie)]; i < stop[static_cast<std::size_t>(ie)];
               ++i) {
            const int d = ps[static_cast<std::size_t>(i)].v;
            if (d == a || d == e) {
              continue;
            }
            const double gad = gAt(a, d);
            if (gad == 0.0) {
              continue;
            }
            ds.push_back(d);
            gd.push_back(ps[static_cast<std::size_t>(i)].w * gad);
          }
          if (ds.empty()) {
            continue;
          }
          DD acc{0.0, 0.0};
          for (int i = group[static_cast<std::size_t>(ia)]; i < stop[static_cast<std::size_t>(ia)];
               ++i) {
            const int b = ps[static_cast<std::size_t>(i)].v;
            if (b == e) {
              continue;
            }
            const double gbe = gAt(b, e);
            if (gbe == 0.0) {
              continue;
            }
            DD compatible{0.0, 0.0};
            const double *row = dense ? bond.data() + nSz * static_cast<std::size_t>(b) : bondLine(b);
            for (int k = 0; k < static_cast<int>(ds.size()); ++k) {
              const int d = ds[static_cast<std::size_t>(k)];
              if (d != b) {
                const double abd = row[static_cast<std::size_t>(d)];
                compatible = ddAdd(compatible, twoProd(gd[static_cast<std::size_t>(k)], 1.0 - abd));
              }
            }
            acc = ddAdd(acc, ddMul(twoProd(ps[static_cast<std::size_t>(i)].w, gbe), compatible));
          }
          joined = ddAdd(joined, ddMul(acc, chord));
        }
      }
      part = ddAdd(part, ddMul(joined, gsc));
      ps.clear();
    }
    hex = ddAdd(hex, part);
  }
}



}  // namespace

bool ringCountJoin(int n, const std::vector<int> &off, const std::vector<int> &col,
                   const std::vector<double> &wcol, int maxRing, std::vector<double> &out) {
  if (n < 3 || maxRing < 3 || maxRing > 6) {
    return false;
  }
  if (static_cast<int>(out.size()) < maxRing + 1) {
    return false;
  }
  const std::size_t nSz = static_cast<std::size_t>(n);
  const bool dense = n <= kMatrixAtoms;
  std::vector<double> bond;
  if (dense) {
    bond.assign(nSz * nSz, 0.0);
  }
  std::vector<std::vector<int>> nbr(nSz);
  for (int i = 0; i < n; ++i) {
    const int b0 = off[static_cast<std::size_t>(i)];
    const int b1 = off[static_cast<std::size_t>(i) + 1];
    nbr[static_cast<std::size_t>(i)].reserve(static_cast<std::size_t>(b1 - b0));
    for (int e = b0; e < b1; ++e) {
      const int j = col[static_cast<std::size_t>(e)];
      nbr[static_cast<std::size_t>(i)].push_back(j);
      if (dense) {
        bond[nSz * static_cast<std::size_t>(i) + static_cast<std::size_t>(j)] =
            wcol[static_cast<std::size_t>(e)];
      }
    }
  }
  std::vector<std::vector<Gap>> gaps;
  std::vector<double> gapM;
  if (dense && maxRing >= 6) {
    gapM.assign(nSz * nSz, 0.0);
  }
  if (maxRing >= 6) {
    fillGaps(n, bond, off, col, wcol, nbr, gaps, gapM);
  }
  DD tri{0.0, 0.0};
  DD sq{0.0, 0.0};
  DD pent{0.0, 0.0};
  DD hex{0.0, 0.0};
  std::vector<SqPath> paths;
  std::vector<int> link;
  std::vector<int> touched;
  std::vector<int> idx;
  std::vector<int> head(nSz, -1);
  for (int s = 0; s < n; ++s) {
    if (dense) {
      addShort<true>(n, maxRing, s, off, col, wcol, bond, tri, sq, paths, link, touched, idx,
                     head);
    } else {
      addShort<false>(n, maxRing, s, off, col, wcol, bond, tri, sq, paths, link, touched, idx,
                      head);
    }
  }
  addPentagons(n, maxRing, bond, off, col, wcol, pent);
  if (maxRing >= 6) {
    addHexagonsWalk(n, bond, gapM, off, col, wcol, gaps, hex);
  }
  writeSums(maxRing, tri, sq, pent, hex, out);
  return true;
}

bool algebraicRingCounts(int n, const std::vector<int> &off, const std::vector<int> &col,
                         const std::vector<double> &wcol, int maxRing, std::vector<double> &out) {
  if (n > 128 && n <= kDenseCrystalMaxAtoms && maxRing == 6 && static_cast<int>(out.size()) >= 7) {
    int maxDegree = 0;
    for (int i = 0; i < n; ++i) {
      const int degree = off[static_cast<std::size_t>(i) + 1] - off[static_cast<std::size_t>(i)];
      if (degree > maxDegree) {
        maxDegree = degree;
      }
    }
    if (maxDegree >= 80 && denseCrystalRingCounts(n, off, col, wcol, maxRing, out)) {
      return true;
    }
  }
  return ringCountJoin(n, off, col, wcol, maxRing, out);
}
