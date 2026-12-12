// Copyright (c) d-SEAMS developers
// A chain of Petersen graphs joined by bridges is one conflict component.
// It is not a line graph of a bipartite graph. Two blocks have 20 vertices
// and stay on the branch-and-bound search. Three blocks have 30 vertices:
// the base search is method 2, and the bounded solver returns method 3 and
// the lexicographically least maximum set.
#include <catch2/catch_test_macros.hpp>

#include <topo_bulk.hpp>

#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

namespace {

void addPetersen(std::vector<std::pair<int, int>> &edges, int base) {
  for (int i = 0; i < 5; i++) {
    edges.push_back({base + i, base + (i + 1) % 5});
    edges.push_back({base + i, base + 5 + i});
    edges.push_back({base + 5 + i, base + 5 + (i + 2) % 5});
  }
}

std::vector<ring::EquatorChoice> conflictChoices(int n,
                                                const std::vector<std::pair<int, int>> &edges) {
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
  for (const auto &edge : edges) {
    adj[static_cast<std::size_t>(edge.first)].push_back(edge.second);
    adj[static_cast<std::size_t>(edge.second)].push_back(edge.first);
  }
  std::vector<ring::EquatorChoice> periph(static_cast<std::size_t>(n));
  for (int vertex = 0; vertex < n; vertex++) {
    auto &row = periph[static_cast<std::size_t>(vertex)];
    if (adj[static_cast<std::size_t>(vertex)].empty()) {
      // An isolate is still a candidate. A negative id is not a conflict.
      row.n = 1;
      row.put(0, -1);
      continue;
    }
    row.n = static_cast<int>(adj[static_cast<std::size_t>(vertex)].size());
    for (int slot = 0; slot < row.n; slot++) {
      row.put(slot, adj[static_cast<std::size_t>(vertex)][static_cast<std::size_t>(slot)]);
    }
  }
  return periph;
}

std::vector<std::vector<int>> adjFrom(int n, const std::vector<std::pair<int, int>> &edges) {
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
  for (const auto &edge : edges) {
    adj[static_cast<std::size_t>(edge.first)].push_back(edge.second);
    adj[static_cast<std::size_t>(edge.second)].push_back(edge.first);
  }
  return adj;
}

// At the first index where two maximum sets differ, the lex-least one
// contains that index. A numeric mask comparison goes the other way.
std::vector<int> bruteLex(int n, const std::vector<std::pair<int, int>> &edges) {
  std::vector<std::uint32_t> nbr(static_cast<std::size_t>(n), 0);
  for (const auto &edge : edges) {
    nbr[static_cast<std::size_t>(edge.first)] |= 1U << edge.second;
    nbr[static_cast<std::size_t>(edge.second)] |= 1U << edge.first;
  }
  const std::uint32_t limit = 1U << n;
  std::uint32_t bestMask = 0;
  int best = -1;
  for (std::uint32_t mask = 0; mask < limit; mask++) {
    bool ok = true;
    for (std::uint32_t left = mask; left != 0U;) {
      const int vertex = std::countr_zero(left);
      if ((nbr[static_cast<std::size_t>(vertex)] & mask) != 0U) {
        ok = false;
        break;
      }
      left &= left - 1U;
    }
    if (!ok) {
      continue;
    }
    const int size = std::popcount(mask);
    if (size > best) {
      best = size;
      bestMask = mask;
      continue;
    }
    if (size < best) {
      continue;
    }
    for (int vertex = 0; vertex < n; vertex++) {
      const unsigned left = (mask >> vertex) & 1U;
      const unsigned right = (bestMask >> vertex) & 1U;
      if (left != right) {
        if (left == 1U) {
          bestMask = mask;
        }
        break;
      }
    }
  }
  std::vector<int> picked;
  for (int vertex = 0; vertex < n; vertex++) {
    if (((bestMask >> vertex) & 1U) != 0U) {
      picked.push_back(vertex);
    }
  }
  return picked;
}

std::vector<int> identity(int n) {
  std::vector<int> order(static_cast<std::size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  return order;
}

} // namespace

TEST_CASE("two Petersen blocks stay on the search", "[eq9]") {
  std::vector<std::pair<int, int>> edges;
  addPetersen(edges, 0);
  addPetersen(edges, 10);
  edges.push_back({0, 10});
  constexpr int n = 20;
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  const std::vector<int> want{0, 2, 8, 9, 12, 14, 15, 16};
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 2);
  REQUIRE(kept == want);
}

TEST_CASE("three Petersen blocks keep the lex-smallest maximum cover", "[eq9]") {
  std::vector<std::pair<int, int>> edges;
  addPetersen(edges, 0);
  addPetersen(edges, 10);
  addPetersen(edges, 20);
  edges.push_back({0, 10});
  edges.push_back({10, 20});
  constexpr int n = 30;
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  const std::vector<int> want{0, 2, 8, 9, 11, 13, 15, 19, 20, 22, 28, 29};
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 3);
  REQUIRE(cert.tight);
  REQUIRE(kept == want);
}

int bruteIndependent(int n, const std::vector<std::pair<int, int>> &edges) {
  int best = 0;
  const int limit = 1 << n;
  for (int mask = 0; mask < limit; mask++) {
    bool ok = true;
    for (const auto &edge : edges) {
      if ((mask & (1 << edge.first)) != 0 && (mask & (1 << edge.second)) != 0) {
        ok = false;
        break;
      }
    }
    if (ok) {
      best = std::max(best, std::popcount(static_cast<unsigned>(mask)));
    }
  }
  return best;
}

// Graphs of at most 20 vertices stay on the branch-and-bound search, so the
// recorded method and the cardinality stay what they were.
TEST_CASE("small equatorial graphs keep the search certificate", "[eq9]") {
  for (int a = 0; a < 4; a++) {
    for (int b = a + 1; b < 4; b++) {
      std::vector<std::pair<int, int>> edges;
      for (int u = 0; u < 4; u++) {
        for (int v = u + 1; v < 4; v++) {
          if (u == a && v == b) {
            continue;
          }
          edges.push_back({u, v});
        }
      }
      const std::vector<int> order{0, 1, 2, 3};
      ring::PackingCertificate cert;
      const auto kept = ring::maximumEquators(conflictChoices(4, edges), order, &cert);
      REQUIRE(static_cast<int>(kept.size()) == 2);
      REQUIRE(cert.method == 2);
    }
  }
  std::mt19937 rng(20261102);
  std::uniform_real_distribution<double> coin(0.0, 1.0);
  int checked = 0;
  for (int n = 4; n <= 8; n++) {
    for (int sample = 0; sample < 20; sample++) {
      std::vector<std::pair<int, int>> edges;
      std::vector<int> deg(static_cast<std::size_t>(n), 0);
      for (int u = 0; u < n; u++) {
        for (int v = u + 1; v < n; v++) {
          if (coin(rng) < 0.45 && deg[static_cast<std::size_t>(u)] < 6 &&
              deg[static_cast<std::size_t>(v)] < 6) {
            edges.push_back({u, v});
            deg[static_cast<std::size_t>(u)]++;
            deg[static_cast<std::size_t>(v)]++;
          }
        }
      }
      std::vector<int> order(static_cast<std::size_t>(n));
      std::iota(order.begin(), order.end(), 0);
      const auto kept = ring::maximumEquators(conflictChoices(n, edges), order, nullptr);
      REQUIRE(static_cast<int>(kept.size()) == bruteIndependent(n, edges));
      checked++;
    }
  }
  REQUIRE(checked == 100);
}

TEST_CASE("random graphs of 13 to 20 vertices match brute lex", "[eq9]") {
  std::mt19937 rng(20261212);
  std::uniform_real_distribution<double> coin(0.0, 1.0);
  int bipartite = 0;
  int odd = 0;
  for (int n = 13; n <= 20; n++) {
    for (int sample = 0; sample < 4; sample++) {
      std::vector<std::pair<int, int>> edges;
      const int leftN = n / 2;
      for (int u = 0; u < leftN; u++) {
        for (int v = leftN; v < n; v++) {
          if (coin(rng) < 0.35) {
            edges.push_back({u, v});
          }
        }
      }
      std::vector<int> got;
      int width = -1;
      REQUIRE(ring::eq9BoundedMis(adjFrom(n, edges), got, width));
      REQUIRE(width == 0);
      REQUIRE(got == bruteLex(n, edges));
      bipartite++;
      std::vector<std::pair<int, int>> cycle;
      for (int i = 0; i < 5; i++) {
        cycle.push_back({i, (i + 1) % 5});
      }
      for (int vertex = 5; vertex < n; vertex++) {
        const int parent = static_cast<int>(rng() % static_cast<unsigned>(vertex));
        cycle.push_back({parent, vertex});
      }
      got.clear();
      width = -1;
      REQUIRE(ring::eq9BoundedMis(adjFrom(n, cycle), got, width));
      REQUIRE(width > 0);
      REQUIRE(got == bruteLex(n, cycle));
      odd++;
    }
  }
  REQUIRE(bipartite == 32);
  REQUIRE(odd == 32);
}

TEST_CASE("a 5 by 5 grid uses the one-scan König certificate", "[eq9]") {
  constexpr int side = 5;
  constexpr int n = side * side;
  std::vector<std::pair<int, int>> edges;
  for (int y = 0; y < side; y++) {
    for (int x = 0; x < side; x++) {
      const int id = y * side + x;
      if (x + 1 < side) {
        edges.push_back({id, id + 1});
      }
      if (y + 1 < side) {
        edges.push_back({id, id + side});
      }
    }
  }
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 3);
  REQUIRE(cert.tight);
  REQUIRE(kept == bruteLex(n, edges));
}

TEST_CASE("a K14 bridge chain falls back to the search", "[eq9]") {
  constexpr int span = 14;
  constexpr int blocks = 2;
  constexpr int n = span * blocks;
  std::vector<std::pair<int, int>> edges;
  for (int block = 0; block < blocks; block++) {
    const int base = span * block;
    for (int i = 0; i < span; i++) {
      for (int j = i + 1; j < span; j++) {
        edges.push_back({base + i, base + j});
      }
    }
    if (block + 1 < blocks) {
      edges.push_back({base, base + span});
    }
  }
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 2);
  REQUIRE(static_cast<int>(kept.size()) == blocks);
}

// Centre at index 0. The rank-greedy walk takes the centre and stops at
// size 1. The maximum set is the leaves, so one matching scan does not
// certify the greedy set and the repair walk has to run.
std::vector<std::pair<int, int>> starEdges(int n) {
  std::vector<std::pair<int, int>> edges;
  edges.reserve(static_cast<std::size_t>(n - 1));
  for (int leaf = 1; leaf < n; leaf++) {
    edges.push_back({0, leaf});
  }
  return edges;
}

std::vector<int> starLeaves(int n) {
  std::vector<int> leaves(static_cast<std::size_t>(n - 1));
  std::iota(leaves.begin(), leaves.end(), 1);
  return leaves;
}

TEST_CASE("a star of 21 vertices forces the König repair", "[eq9]") {
  constexpr int n = 21;
  const auto edges = starEdges(n);
  const auto leaves = starLeaves(n);
  std::vector<int> got;
  int width = -1;
  REQUIRE(ring::eq9BoundedMis(adjFrom(n, edges), got, width));
  REQUIRE(width == 0);
  REQUIRE(got == leaves);
  REQUIRE(got == bruteLex(n, edges));
  ring::releaseEquatorOverflow();
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 3);
  REQUIRE(cert.tight);
  REQUIRE(static_cast<int>(kept.size()) == n - 1);
  REQUIRE(kept == leaves);
}

TEST_CASE("a star past 512 vertices falls back to the search", "[eq9]") {
  constexpr int n = 513;
  const auto edges = starEdges(n);
  std::vector<int> got;
  int width = -1;
  REQUIRE(ring::eq9BoundedMis(adjFrom(n, edges), got, width) == false);
  ring::releaseEquatorOverflow();
  ring::PackingCertificate cert;
  const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
  REQUIRE(cert.components == 1);
  REQUIRE(cert.method == 2);
  REQUIRE(static_cast<int>(kept.size()) == n - 1);
  REQUIRE(kept.front() == 1);
  REQUIRE(kept.back() == n - 1);
}

namespace {

int searchAlpha(int n, const std::vector<std::pair<int, int>> &edges) {
  if (n == 0) {
    return 0;
  }
  const auto kept = ring::maximumEquatorsMode(conflictChoices(n, edges), identity(n), nullptr, 1);
  ring::releaseEquatorOverflow();
  return static_cast<int>(kept.size());
}

// Exact maximum independent set by branching on a bitmask, independent of
// the library solvers. The graphs here have at most 64 vertices.
int maskAlpha(std::uint64_t avail, const std::vector<std::uint64_t> &nbr) {
  int taken = 0;
  for (;;) {
    if (avail == 0U) {
      return taken;
    }
    int pick = -1;
    int lowDeg = 65;
    int high = -1;
    int highDeg = -1;
    for (std::uint64_t rest = avail; rest != 0U; rest &= rest - 1U) {
      const int vertex = std::countr_zero(rest);
      const int deg = std::popcount(nbr[static_cast<std::size_t>(vertex)] & avail);
      if (deg < lowDeg) {
        lowDeg = deg;
        pick = vertex;
      }
      if (deg > highDeg) {
        highDeg = deg;
        high = vertex;
      }
    }
    if (lowDeg <= 1) {
      taken++;
      avail &= ~(nbr[static_cast<std::size_t>(pick)] | (1ULL << pick));
      continue;
    }
    const std::uint64_t without = avail & ~(1ULL << high);
    const std::uint64_t with = avail & ~(nbr[static_cast<std::size_t>(high)] | (1ULL << high));
    return taken + std::max(maskAlpha(without, nbr), 1 + maskAlpha(with, nbr));
  }
}

// Lexicographically least maximum set in rank order: walk the ranks and keep
// a vertex when deleting its closed neighbourhood lowers the residual
// maximum by exactly one.
std::vector<int> exactLex(int n, const std::vector<std::pair<int, int>> &edges,
                          const std::vector<int> &order) {
  REQUIRE(n <= 64);
  std::vector<std::uint64_t> nbr(static_cast<std::size_t>(n), 0U);
  for (const auto &edge : edges) {
    nbr[static_cast<std::size_t>(edge.first)] |= 1ULL << edge.second;
    nbr[static_cast<std::size_t>(edge.second)] |= 1ULL << edge.first;
  }
  std::uint64_t alive = n == 64 ? ~0ULL : (1ULL << n) - 1U;
  int need = maskAlpha(alive, nbr);
  std::vector<int> picked;
  for (const int vertex : order) {
    if (((alive >> vertex) & 1U) == 0U) {
      continue;
    }
    const std::uint64_t trial = alive & ~(nbr[static_cast<std::size_t>(vertex)] | (1ULL << vertex));
    if (maskAlpha(trial, nbr) + 1 == need) {
      picked.push_back(vertex);
      alive = trial;
      need--;
    } else {
      alive &= ~(1ULL << vertex);
    }
  }
  REQUIRE(need == 0);
  return picked;
}

bool independentIn(int n, const std::vector<std::pair<int, int>> &edges,
                   const std::vector<int> &kept) {
  std::vector<char> in(static_cast<std::size_t>(n), 0);
  for (const int vertex : kept) {
    if (vertex < 0 || vertex >= n || in[static_cast<std::size_t>(vertex)] != 0) {
      return false;
    }
    in[static_cast<std::size_t>(vertex)] = 1;
  }
  for (const auto &edge : edges) {
    if (in[static_cast<std::size_t>(edge.first)] != 0 &&
        in[static_cast<std::size_t>(edge.second)] != 0) {
      return false;
    }
  }
  return true;
}

bool connectedGraph(int n, const std::vector<std::pair<int, int>> &edges) {
  const auto adj = adjFrom(n, edges);
  std::vector<char> seen(static_cast<std::size_t>(n), 0);
  std::vector<int> stack{0};
  seen[0] = 1;
  int reached = 0;
  while (!stack.empty()) {
    const int vertex = stack.back();
    stack.pop_back();
    reached++;
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      if (seen[static_cast<std::size_t>(next)] == 0) {
        seen[static_cast<std::size_t>(next)] = 1;
        stack.push_back(next);
      }
    }
  }
  return reached == n;
}

std::vector<std::pair<int, int>> randomGraph(int n, int family, std::mt19937 &rng) {
  std::uniform_real_distribution<double> coin(0.0, 1.0);
  std::vector<std::pair<int, int>> edges;
  auto addUnique = [&](int a, int b) {
    if (a == b) {
      return;
    }
    const std::pair<int, int> edge{std::min(a, b), std::max(a, b)};
    if (std::find(edges.begin(), edges.end(), edge) == edges.end()) {
      edges.push_back(edge);
    }
  };
  if (family == 0 || family == 1) {
    // Bipartite with an interleaved side assignment. Family 1 hangs the
    // low ranks off many vertices of the other side, so the rank-greedy
    // set is short and the König repair walk runs.
    std::vector<int> side(static_cast<std::size_t>(n));
    for (int vertex = 0; vertex < n; vertex++) {
      side[static_cast<std::size_t>(vertex)] = static_cast<int>(rng() & 1U);
    }
    const double p = family == 0 ? 0.06 + 0.2 * coin(rng) : 0.08;
    for (int u = 0; u < n; u++) {
      for (int v = u + 1; v < n; v++) {
        if (side[static_cast<std::size_t>(u)] == side[static_cast<std::size_t>(v)]) {
          continue;
        }
        const bool hub = family == 1 && u < 3;
        if (coin(rng) < (hub ? 0.8 : p)) {
          addUnique(u, v);
        }
      }
    }
  } else if (family == 2) {
    // Partial k-tree with k from 2 to 5, plus a triangle so it is not bipartite.
    const int k = 2 + static_cast<int>(rng() % 4U);
    std::vector<std::vector<int>> cliques;
    std::vector<int> base;
    for (int vertex = 0; vertex <= k && vertex < n; vertex++) {
      base.push_back(vertex);
    }
    cliques.push_back(base);
    std::vector<std::pair<int, int>> full;
    for (std::size_t a = 0; a < base.size(); a++) {
      for (std::size_t b = a + 1; b < base.size(); b++) {
        full.push_back({base[a], base[b]});
      }
    }
    std::vector<int> perm(static_cast<std::size_t>(n));
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng);
    for (int vertex = k + 1; vertex < n; vertex++) {
      const auto &host = cliques[rng() % cliques.size()];
      const int skip = static_cast<int>(rng() % host.size());
      std::vector<int> next{vertex};
      for (int slot = 0; slot < static_cast<int>(host.size()); slot++) {
        if (slot == skip) {
          continue;
        }
        next.push_back(host[static_cast<std::size_t>(slot)]);
        full.push_back({host[static_cast<std::size_t>(slot)], vertex});
      }
      cliques.push_back(next);
    }
    for (const auto &edge : full) {
      if (coin(rng) < 0.7) {
        addUnique(perm[static_cast<std::size_t>(edge.first)],
                  perm[static_cast<std::size_t>(edge.second)]);
      }
    }
    addUnique(perm[0], perm[1]);
    addUnique(perm[1], perm[2]);
    addUnique(perm[0], perm[2]);
  } else {
    // Sparse G(n, p), mean degree near three: some take the DP, some decline.
    const double p = 3.0 / static_cast<double>(n - 1);
    for (int u = 0; u < n; u++) {
      for (int v = u + 1; v < n; v++) {
        if (coin(rng) < p) {
          addUnique(u, v);
        }
      }
    }
  }
  return edges;
}

} // namespace

TEST_CASE("bounded covers match branch-and-bound on random graphs", "[eq9][diff]") {
  std::mt19937 rng(20261213);
  int bounded = 0;
  int dp = 0;
  int repair = 0;
  int declined = 0;
  int endToEnd = 0;
  for (int n = 21; n <= 36; n++) {
    for (int family = 0; family < 4; family++) {
      for (int sample = 0; sample < 3; sample++) {
        auto edges = randomGraph(n, family, rng);
        int total = n;
        if (sample == 2) {
          // A second component of 5 to 24 vertices and two isolates.
          const int extra = 5 + static_cast<int>(rng() % 20U);
          for (const auto &edge : randomGraph(extra, static_cast<int>(rng() % 4U), rng)) {
            edges.push_back({edge.first + n, edge.second + n});
          }
          total = n + extra + 2;
        }
        std::vector<int> order = identity(total);
        std::shuffle(order.begin(), order.end(), rng);

        ring::PackingCertificate fast;
        ring::PackingCertificate slow;
        const auto periph = conflictChoices(total, edges);
        const auto kept = ring::maximumEquatorsMode(periph, order, &fast, 0);
        const auto searched = ring::maximumEquatorsMode(periph, order, &slow, 1);
        ring::releaseEquatorOverflow();
        REQUIRE(independentIn(total, edges, kept));
        REQUIRE(independentIn(total, edges, searched));
        REQUIRE(kept.size() == searched.size());
        {
          std::vector<std::uint64_t> nbr(static_cast<std::size_t>(total), 0U);
          for (const auto &edge : edges) {
            nbr[static_cast<std::size_t>(edge.first)] |= 1ULL << edge.second;
            nbr[static_cast<std::size_t>(edge.second)] |= 1ULL << edge.first;
          }
          REQUIRE(static_cast<int>(kept.size()) == maskAlpha((1ULL << total) - 1U, nbr));
        }
        REQUIRE(fast.cages == slow.cages);
        REQUIRE(fast.components == slow.components);
        REQUIRE(fast.dropped == 0);
        REQUIRE((fast.method == 2 || slow.method != 2 || fast.method == 3));
        if (fast.method == 3) {
          bounded++;
          REQUIRE(fast.tight);
        }
        if (fast.method == 3 && sample != 2 && connectedGraph(total, edges)) {
          REQUIRE(kept == exactLex(total, edges, order));
          endToEnd++;
        }

        // The solver itself, relabelled so local index is rank.
        std::vector<int> rankOf(static_cast<std::size_t>(total));
        for (int r = 0; r < total; r++) {
          rankOf[static_cast<std::size_t>(order[static_cast<std::size_t>(r)])] = r;
        }
        std::vector<std::pair<int, int>> ranked;
        for (const auto &edge : edges) {
          ranked.push_back({rankOf[static_cast<std::size_t>(edge.first)],
                            rankOf[static_cast<std::size_t>(edge.second)]});
        }
        std::vector<int> got;
        int width = -1;
        if (ring::eq9BoundedMis(adjFrom(total, ranked), got, width)) {
          REQUIRE(width >= 0);
          REQUIRE(width <= 11);
          REQUIRE(got == exactLex(total, ranked, identity(total)));
          if (width > 0) {
            dp++;
          } else if (family == 1) {
            repair++;
          }
        } else {
          REQUIRE(got.empty());
          declined++;
        }
      }
    }
  }
  REQUIRE(bounded > 0);
  REQUIRE(dp > 0);
  REQUIRE(repair > 0);
  REQUIRE(endToEnd > 0);
  (void)declined;
}

TEST_CASE("eq9 size boundaries", "[eq9][diff]") {
  SECTION("21 vertices leave the search") {
    std::vector<std::pair<int, int>> edges;
    addPetersen(edges, 0);
    addPetersen(edges, 10);
    edges.push_back({0, 10});
    edges.push_back({19, 20});
    std::vector<int> order = identity(21);
    std::mt19937 rng(7);
    std::shuffle(order.begin(), order.end(), rng);
    ring::PackingCertificate cert;
    const auto kept = ring::maximumEquators(conflictChoices(21, edges), order, &cert);
    ring::releaseEquatorOverflow();
    REQUIRE(cert.method == 3);
    REQUIRE(kept == exactLex(21, edges, order));
  }
  SECTION("a 512-vertex star takes the repair walk") {
    const auto edges = starEdges(512);
    std::vector<int> got;
    int width = -1;
    REQUIRE(ring::eq9BoundedMis(adjFrom(512, edges), got, width));
    REQUIRE(width == 0);
    REQUIRE(got == starLeaves(512));
    ring::PackingCertificate cert;
    const auto kept = ring::maximumEquators(conflictChoices(512, edges), identity(512), &cert);
    ring::releaseEquatorOverflow();
    REQUIRE(cert.method == 3);
    REQUIRE(kept == starLeaves(512));
  }
  // Centre 0 with legs a_i - b_i and optional leaves. The claw keeps the
  // graph off the line-graph path. The rank-greedy set is maximum.
  auto spider = [](int legs, int leaves) {
    std::vector<std::pair<int, int>> edges;
    for (int leg = 1; leg <= legs; leg++) {
      edges.push_back({0, leg});
      edges.push_back({leg, legs + leg});
    }
    for (int leaf = 0; leaf < leaves; leaf++) {
      edges.push_back({0, 2 * legs + 1 + leaf});
    }
    return edges;
  };
  SECTION("513 and 4096 vertices with a maximum greedy set") {
    for (const auto &shape : {std::pair<int, int>{256, 0}, std::pair<int, int>{2047, 1}}) {
      const int n = 1 + 2 * shape.first + shape.second;
      const auto edges = spider(shape.first, shape.second);
      std::vector<int> got;
      int width = -1;
      REQUIRE(ring::eq9BoundedMis(adjFrom(n, edges), got, width));
      REQUIRE(width == 0);
      ring::PackingCertificate cert;
      const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
      ring::releaseEquatorOverflow();
      REQUIRE(cert.components == 1);
      REQUIRE(cert.method == 3);
      REQUIRE(kept == got);
      REQUIRE(static_cast<int>(kept.size()) == shape.first + 1);
      REQUIRE(kept.front() == 0);
      REQUIRE(independentIn(n, edges, kept));
    }
  }
  SECTION("4097 vertices decline") {
    const int n = 1 + 2 * 2047 + 2;
    std::vector<int> got;
    int width = -1;
    REQUIRE_FALSE(ring::eq9BoundedMis(adjFrom(n, spider(2047, 2)), got, width));
    REQUIRE(got.empty());
  }
  SECTION("a 512-vertex odd cycle with a pendant takes the DP, 513 declines") {
    std::vector<std::pair<int, int>> edges;
    for (int i = 0; i < 511; i++) {
      edges.push_back({i, (i + 1) % 511});
    }
    edges.push_back({0, 511});
    std::vector<int> got;
    int width = -1;
    REQUIRE(ring::eq9BoundedMis(adjFrom(512, edges), got, width));
    REQUIRE(width == 2);
    std::vector<int> want;
    for (int i = 1; i <= 509; i += 2) {
      want.push_back(i);
    }
    want.push_back(511);
    REQUIRE(got == want);
    std::vector<std::pair<int, int>> cycle;
    for (int i = 0; i < 513; i++) {
      cycle.push_back({i, (i + 1) % 513});
    }
    got.clear();
    REQUIRE_FALSE(ring::eq9BoundedMis(adjFrom(513, cycle), got, width));
    REQUIRE(got.empty());
  }
  SECTION("elimination width 11 takes the DP, 12 declines") {
    for (const int clique : {12, 13}) {
      std::vector<std::pair<int, int>> edges;
      for (int i = 0; i < clique; i++) {
        for (int j = i + 1; j < clique; j++) {
          edges.push_back({i, j});
        }
      }
      // A pendant path ending in a claw keeps it off the line-graph path.
      const int tail = clique + 13;
      for (int vertex = clique; vertex < tail; vertex++) {
        edges.push_back({vertex == clique ? 0 : vertex - 1, vertex});
      }
      edges.push_back({tail - 1, tail});
      edges.push_back({tail - 1, tail + 1});
      const int n = tail + 2;
      std::vector<int> got;
      int width = -1;
      const bool took = ring::eq9BoundedMis(adjFrom(n, edges), got, width);
      ring::PackingCertificate cert;
      const auto kept = ring::maximumEquators(conflictChoices(n, edges), identity(n), &cert);
      ring::releaseEquatorOverflow();
      if (clique == 12) {
        REQUIRE(took);
        REQUIRE(width == 11);
        REQUIRE(got == exactLex(n, edges, identity(n)));
        REQUIRE(cert.method == 3);
        REQUIRE(kept == got);
      } else {
        REQUIRE_FALSE(took);
        REQUIRE(cert.method == 2);
        REQUIRE(static_cast<int>(kept.size()) == searchAlpha(n, edges));
      }
    }
  }
}
