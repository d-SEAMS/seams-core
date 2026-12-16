// Copyright (c) d-SEAMS developers
// Time the branch-and-bound cover against the bounded cover.
//
//   bench_eq9_cover [new] [petersen|grid|wide|copies] KLO KHI REPEATS
// A leading integer selects petersen, so `4 4 6` still times both paths.
// `new` times only the default path and does not run the search first.
// petersen: k copies, elimination width 5. grid: a k by k lattice, bipartite
// and not a line graph, so it takes the König path once k*k exceeds 20.
// wide: copies of K_14, width 13, so the default path falls back to the
// search. copies: k disjoint 5 by 5 grids, each a declined component, so the
// local-index map is touched once per component. Each family stops after a
// call slower than 10 s, or at KHI.

#include <topo_bulk.hpp>

#include <algorithm>
#include <chrono>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {

void addPetersen(std::vector<std::pair<int, int>> &edges, int base) {
  for (int i = 0; i < 5; i++) {
    edges.push_back({base + i, base + (i + 1) % 5});
    edges.push_back({base + i, base + 5 + i});
    edges.push_back({base + 5 + i, base + 5 + (i + 2) % 5});
  }
}

void addClique(std::vector<std::pair<int, int>> &edges, int base, int width) {
  for (int i = 0; i < width; i++) {
    for (int j = i + 1; j < width; j++) {
      edges.push_back({base + i, base + j});
    }
  }
}

void addGrid(std::vector<std::pair<int, int>> &edges, int side) {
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
}

void addGridBlock(std::vector<std::pair<int, int>> &edges, int base, int side) {
  for (int y = 0; y < side; y++) {
    for (int x = 0; x < side; x++) {
      const int id = base + y * side + x;
      if (x + 1 < side) {
        edges.push_back({id, id + 1});
      }
      if (y + 1 < side) {
        edges.push_back({id, id + side});
      }
    }
  }
}

std::vector<ring::EquatorChoice> choices(const std::string &family, int blocks) {
  std::vector<std::pair<int, int>> edges;
  int n = 0;
  if (family == "wide") {
    constexpr int span = 14;
    n = span * blocks;
    for (int block = 0; block < blocks; block++) {
      addClique(edges, span * block, span);
      if (block + 1 < blocks) {
        edges.push_back({span * block, span * (block + 1)});
      }
    }
  } else if (family == "grid") {
    n = blocks * blocks;
    addGrid(edges, blocks);
  } else if (family == "copies") {
    constexpr int side = 5;
    n = side * side * blocks;
    for (int block = 0; block < blocks; block++) {
      addGridBlock(edges, side * side * block, side);
    }
  } else {
    n = 10 * blocks;
    for (int block = 0; block < blocks; block++) {
      addPetersen(edges, 10 * block);
      if (block + 1 < blocks) {
        edges.push_back({10 * block, 10 * (block + 1)});
      }
    }
  }
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
  for (const auto &edge : edges) {
    adj[static_cast<std::size_t>(edge.first)].push_back(edge.second);
    adj[static_cast<std::size_t>(edge.second)].push_back(edge.first);
  }
  std::vector<ring::EquatorChoice> rows(static_cast<std::size_t>(n));
  for (int vertex = 0; vertex < n; vertex++) {
    auto &row = rows[static_cast<std::size_t>(vertex)];
    const int degree = static_cast<int>(adj[static_cast<std::size_t>(vertex)].size());
    if (degree == 0) {
      row.n = 1;
      row.put(0, -1);
      continue;
    }
    row.n = degree;
    for (int slot = 0; slot < degree; slot++) {
      row.put(slot, adj[static_cast<std::size_t>(vertex)][static_cast<std::size_t>(slot)]);
    }
  }
  return rows;
}

double timeMode(const std::vector<ring::EquatorChoice> &rows, const std::vector<int> &order,
                int mode, std::vector<int> &kept, int &method) {
  const auto start = std::chrono::steady_clock::now();
  ring::PackingCertificate cert;
  kept = ring::maximumEquatorsMode(rows, order, &cert, mode);
  method = cert.method;
  const auto stop = std::chrono::steady_clock::now();
  return std::chrono::duration<double, std::milli>(stop - start).count();
}

} // namespace

int main(int argc, char **argv) {
  int arg = 1;
  bool onlyNew = false;
  if (arg < argc && std::string(argv[arg]) == "new") {
    onlyNew = true;
    arg++;
  }
  std::string family = "petersen";
  if (arg < argc) {
    const std::string token(argv[arg]);
    if (token == "petersen" || token == "grid" || token == "wide" || token == "copies") {
      family = token;
      arg++;
    }
  }
  if (argc < arg + 3) {
    std::cerr << "usage: bench_eq9_cover [new] [petersen|grid|wide|copies] KLO KHI REPEATS\n";
    return 2;
  }
  const int klo = std::stoi(argv[arg]);
  const int khi = std::stoi(argv[arg + 1]);
  const int repeats = std::stoi(argv[arg + 2]);
  const int kloMin = (family == "wide" || family == "copies") ? 1 : 2;
  if (klo < kloMin || khi < klo || repeats < 1) {
    std::cerr << "need KLO <= KHI and REPEATS >= 1\n";
    return 2;
  }
  for (int blocks = klo; blocks <= khi; blocks++) {
    const auto rows = choices(family, blocks);
    const int n = static_cast<int>(rows.size());
    std::vector<int> order(static_cast<std::size_t>(n));
    for (int vertex = 0; vertex < n; vertex++) {
      order[static_cast<std::size_t>(vertex)] = vertex;
    }
    double slowest = 0;
    for (int sample = 0; sample < repeats; sample++) {
      std::vector<int> oldKept;
      std::vector<int> newKept;
      int oldMethod = -1;
      int newMethod = -1;
      double oldMs = 0;
      if (!onlyNew) {
        oldMs = timeMode(rows, order, 1, oldKept, oldMethod);
        slowest = std::max(slowest, oldMs);
      }
      const double newMs = timeMode(rows, order, 0, newKept, newMethod);
      slowest = std::max(slowest, newMs);
      std::cout << "family " << family << " k " << blocks << " n " << n << " sample " << sample
                << " timed_old " << (onlyNew ? 0 : 1);
      if (!onlyNew) {
        std::cout << " old_ms " << oldMs << " old_n " << oldKept.size() << " old_method "
                  << oldMethod << " same " << (oldKept == newKept ? 1 : 0);
      }
      std::cout << " new_ms " << newMs << " new_n " << newKept.size() << " new_method "
                << newMethod << "\n"
                << std::flush;
    }
    if (slowest > 10000.0) {
      break;
    }
  }
  return 0;
}
