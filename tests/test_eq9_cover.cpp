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
