//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <algorithm>
#include <bit>
#include <cstdint>
#include <utility>
#include <vector>

namespace ring {

namespace {

constexpr int kBagCap = 12;

// Eight words cover the 512-vertex treewidth cap. Copies stay off the heap.
struct Sol {
  int sz = -1;
  std::uint64_t bits[8]{};
};

void setBit(Sol &sol, int vertex) {
  sol.bits[static_cast<std::size_t>(vertex >> 6)] |= 1ULL << (vertex & 63);
}

bool bitOn(const Sol &sol, int vertex) {
  return ((sol.bits[static_cast<std::size_t>(vertex >> 6)] >> (vertex & 63)) & 1ULL) != 0ULL;
}

// Prefer the larger set. A tie takes the lexicographically least tuple of
// vertex indices, which is the set that owns the smallest index where the
// two sets differ.
bool betterSol(const Sol &left, const Sol &right, int n) {
  if (left.sz < 0) {
    return false;
  }
  if (right.sz < 0) {
    return true;
  }
  if (left.sz != right.sz) {
    return left.sz > right.sz;
  }
  const int words = (n + 63) >> 6;
  for (int word = 0; word < words; word++) {
    const std::uint64_t diff = left.bits[word] ^ right.bits[word];
    if (diff == 0ULL) {
      continue;
    }
    const int bit = std::countr_zero(diff);
    return ((left.bits[word] >> bit) & 1ULL) != 0ULL;
  }
  return false;
}

// König runs for bipartite components of at most this many vertices.
// One Hopcroft–Karp maximum matching is O(E sqrt(V)). The rank-greedy
// maximal set is then O(E); when it has size n - matching it is the
// lexicographically least maximum set. Otherwise each vertex is tested by
// deleting its closed neighbourhood and repairing the matching with an
// iterative alternating-path search, which is O(E) per augmentation and
// is used only up to kDpCap vertices. Past kKonigCap the caller uses the
// branch-and-bound search. The matching searches keep an explicit stack,
// so a long alternating path does not recurse. The nice-tree walk runs
// only for a non-bipartite component of at most kDpCap vertices.
constexpr int kKonigCap = 4096;
constexpr int kDpCap = 512;
constexpr int kInf = 0x3fffffff;

struct Frame {
  int left = -1;
  int next = 0;
  int right = -1;
};

int countMatched(const std::vector<int> &mate, const std::vector<int> &color) {
  int matched = 0;
  const int n = static_cast<int>(mate.size());
  for (int vertex = 0; vertex < n; vertex++) {
    if (color[static_cast<std::size_t>(vertex)] == 0 &&
        mate[static_cast<std::size_t>(vertex)] >= 0) {
      matched++;
    }
  }
  return matched;
}

// Hopcroft–Karp. mate[v] is the partner or -1. Dead vertices are absent.
int hopcroftKarp(const std::vector<std::vector<int>> &adj, const std::vector<int> &color,
                 const std::vector<char> &dead, std::vector<int> &mate) {
  const int n = static_cast<int>(adj.size());
  mate.assign(static_cast<std::size_t>(n), -1);
  std::vector<int> dist(static_cast<std::size_t>(n), kInf);
  std::vector<int> queue(static_cast<std::size_t>(n));
  int distNil = kInf;
  auto augment = [&](int start) -> bool {
    std::vector<Frame> stack;
    stack.push_back(Frame{start, 0, -1});
    bool found = false;
    while (!stack.empty()) {
      const int at = static_cast<int>(stack.size()) - 1;
      const int left = stack[static_cast<std::size_t>(at)].left;
      const std::vector<int> &nbrs = adj[static_cast<std::size_t>(left)];
      if (stack[static_cast<std::size_t>(at)].next >= static_cast<int>(nbrs.size())) {
        dist[static_cast<std::size_t>(left)] = kInf;
        stack.pop_back();
        continue;
      }
      const int slot = stack[static_cast<std::size_t>(at)].next++;
      const int right = nbrs[static_cast<std::size_t>(slot)];
      if (dead[static_cast<std::size_t>(right)] != 0) {
        continue;
      }
      int owner = mate[static_cast<std::size_t>(right)];
      if (owner >= 0 && dead[static_cast<std::size_t>(owner)] != 0) {
        mate[static_cast<std::size_t>(right)] = -1;
        owner = -1;
      }
      const int ownerDist = owner < 0 ? distNil : dist[static_cast<std::size_t>(owner)];
      if (ownerDist != dist[static_cast<std::size_t>(left)] + 1) {
        continue;
      }
      stack[static_cast<std::size_t>(at)].right = right;
      if (owner < 0) {
        found = true;
        break;
      }
      stack.push_back(Frame{owner, 0, -1});
    }
    if (!found) {
      return false;
    }
    while (!stack.empty()) {
      const Frame frame = stack.back();
      stack.pop_back();
      mate[static_cast<std::size_t>(frame.right)] = frame.left;
      mate[static_cast<std::size_t>(frame.left)] = frame.right;
    }
    return true;
  };
  for (;;) {
    std::fill(dist.begin(), dist.end(), kInf);
    distNil = kInf;
    int head = 0;
    int tail = 0;
    for (int left = 0; left < n; left++) {
      if (dead[static_cast<std::size_t>(left)] != 0 || color[static_cast<std::size_t>(left)] != 0 ||
          mate[static_cast<std::size_t>(left)] >= 0) {
        continue;
      }
      dist[static_cast<std::size_t>(left)] = 0;
      queue[static_cast<std::size_t>(tail++)] = left;
    }
    while (head < tail) {
      const int left = queue[static_cast<std::size_t>(head++)];
      if (dist[static_cast<std::size_t>(left)] >= distNil) {
        continue;
      }
      for (const int right : adj[static_cast<std::size_t>(left)]) {
        if (dead[static_cast<std::size_t>(right)] != 0) {
          continue;
        }
        const int owner = mate[static_cast<std::size_t>(right)];
        if (owner < 0) {
          if (distNil == kInf) {
            distNil = dist[static_cast<std::size_t>(left)] + 1;
          }
        } else if (dead[static_cast<std::size_t>(owner)] == 0 &&
                   dist[static_cast<std::size_t>(owner)] == kInf) {
          dist[static_cast<std::size_t>(owner)] = dist[static_cast<std::size_t>(left)] + 1;
          queue[static_cast<std::size_t>(tail++)] = owner;
        }
      }
    }
    if (distNil == kInf) {
      break;
    }
    for (int left = 0; left < n; left++) {
      if (dead[static_cast<std::size_t>(left)] != 0 || color[static_cast<std::size_t>(left)] != 0 ||
          mate[static_cast<std::size_t>(left)] >= 0 ||
          dist[static_cast<std::size_t>(left)] != 0) {
        continue;
      }
      augment(left);
    }
  }
  return countMatched(mate, color);
}

// One iterative Kuhn pass from the free left vertices of the surviving graph.
void kuhnRepair(const std::vector<std::vector<int>> &adj, const std::vector<int> &color,
                const std::vector<char> &dead, std::vector<int> &mate) {
  const int n = static_cast<int>(adj.size());
  std::vector<int> seen(static_cast<std::size_t>(n), 0);
  int stamp = 0;
  for (int start = 0; start < n; start++) {
    if (dead[static_cast<std::size_t>(start)] != 0 || color[static_cast<std::size_t>(start)] != 0 ||
        mate[static_cast<std::size_t>(start)] >= 0) {
      continue;
    }
    stamp++;
    std::vector<Frame> stack;
    stack.push_back(Frame{start, 0, -1});
    bool found = false;
    while (!stack.empty()) {
      const int at = static_cast<int>(stack.size()) - 1;
      const int left = stack[static_cast<std::size_t>(at)].left;
      const std::vector<int> &nbrs = adj[static_cast<std::size_t>(left)];
      if (stack[static_cast<std::size_t>(at)].next >= static_cast<int>(nbrs.size())) {
        stack.pop_back();
        continue;
      }
      const int slot = stack[static_cast<std::size_t>(at)].next++;
      const int right = nbrs[static_cast<std::size_t>(slot)];
      if (dead[static_cast<std::size_t>(right)] != 0 ||
          seen[static_cast<std::size_t>(right)] == stamp) {
        continue;
      }
      seen[static_cast<std::size_t>(right)] = stamp;
      int owner = mate[static_cast<std::size_t>(right)];
      if (owner >= 0 && dead[static_cast<std::size_t>(owner)] != 0) {
        mate[static_cast<std::size_t>(right)] = -1;
        owner = -1;
      }
      stack[static_cast<std::size_t>(at)].right = right;
      if (owner < 0) {
        found = true;
        break;
      }
      stack.push_back(Frame{owner, 0, -1});
    }
    if (!found) {
      continue;
    }
    while (!stack.empty()) {
      const Frame frame = stack.back();
      stack.pop_back();
      mate[static_cast<std::size_t>(frame.right)] = frame.left;
      mate[static_cast<std::size_t>(frame.left)] = frame.right;
    }
  }
}

// König: a bipartite conflict graph has independence number n - matching.
// Walking vertices in rank order and keeping one only when some maximum set
// still contains it yields the lexicographically least maximum set.
bool bipartiteLex(const std::vector<std::vector<int>> &adj, std::vector<int> &picked) {
  const int n = static_cast<int>(adj.size());
  std::vector<int> color(static_cast<std::size_t>(n), -1);
  std::vector<int> queue(static_cast<std::size_t>(n));
  for (int source = 0; source < n; source++) {
    if (color[static_cast<std::size_t>(source)] >= 0) {
      continue;
    }
    color[static_cast<std::size_t>(source)] = 0;
    int head = 0;
    int tail = 0;
    queue[static_cast<std::size_t>(tail++)] = source;
    while (head < tail) {
      const int vertex = queue[static_cast<std::size_t>(head++)];
      for (const int next : adj[static_cast<std::size_t>(vertex)]) {
        if (color[static_cast<std::size_t>(next)] < 0) {
          color[static_cast<std::size_t>(next)] = 1 - color[static_cast<std::size_t>(vertex)];
          queue[static_cast<std::size_t>(tail++)] = next;
        } else if (color[static_cast<std::size_t>(next)] == color[static_cast<std::size_t>(vertex)]) {
          return false;
        }
      }
    }
  }
  if (n > kKonigCap) {
    return false;
  }
  // The lowest-index greedy maximal set is the lex-least maximum set when
  // it already has size alpha: an earlier disagreement would put a neighbour
  // of the missing vertex into both sets. On a bipartite graph a matching of
  // size n - |greedy| is that certificate, and a single scan often finds it
  // (grids do). Hopcroft–Karp runs only when the scan falls short.
  std::vector<char> blocked(static_cast<std::size_t>(n), 0);
  picked.clear();
  for (int vertex = 0; vertex < n; vertex++) {
    if (blocked[static_cast<std::size_t>(vertex)] != 0) {
      continue;
    }
    picked.push_back(vertex);
    blocked[static_cast<std::size_t>(vertex)] = 1;
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      blocked[static_cast<std::size_t>(next)] = 1;
    }
  }
  const int greedySize = static_cast<int>(picked.size());
  std::vector<char> used(static_cast<std::size_t>(n), 0);
  int scanned = 0;
  for (int vertex = 0; vertex < n; vertex++) {
    if (used[static_cast<std::size_t>(vertex)] != 0) {
      continue;
    }
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      if (used[static_cast<std::size_t>(next)] != 0) {
        continue;
      }
      used[static_cast<std::size_t>(vertex)] = 1;
      used[static_cast<std::size_t>(next)] = 1;
      scanned++;
      break;
    }
  }
  if (greedySize + scanned == n) {
    return true;
  }
  std::vector<char> dead(static_cast<std::size_t>(n), 0);
  std::vector<int> mate;
  const int matched = hopcroftKarp(adj, color, dead, mate);
  const int alpha = n - matched;
  if (greedySize == alpha) {
    return true;
  }
  // The repair walks one vertex at a time. Above the treewidth cap that
  // walk is not the path we time; the search is the fallback.
  if (n > kDpCap) {
    picked.clear();
    return false;
  }
  picked.clear();
  int alive = n;
  int need = alpha;
  for (int vertex = 0; vertex < n; vertex++) {
    if (dead[static_cast<std::size_t>(vertex)] != 0) {
      continue;
    }
    const std::vector<int> savedMate = mate;
    const int savedAlive = alive;
    std::vector<int> touched;
    auto kill = [&](int other) {
      if (dead[static_cast<std::size_t>(other)] != 0) {
        return;
      }
      dead[static_cast<std::size_t>(other)] = 1;
      touched.push_back(other);
      alive--;
      const int partner = mate[static_cast<std::size_t>(other)];
      if (partner >= 0) {
        mate[static_cast<std::size_t>(other)] = -1;
        mate[static_cast<std::size_t>(partner)] = -1;
      }
    };
    kill(vertex);
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      kill(next);
    }
    kuhnRepair(adj, color, dead, mate);
    const int rest = alive - countMatched(mate, color);
    if (rest + 1 == need) {
      picked.push_back(vertex);
      need--;
      continue;
    }
    mate = savedMate;
    alive = savedAlive;
    for (const int other : touched) {
      dead[static_cast<std::size_t>(other)] = 0;
    }
    kill(vertex);
    kuhnRepair(adj, color, dead, mate);
  }
  if (static_cast<int>(picked.size()) != alpha) {
    picked.clear();
    return false;
  }
  for (const int vertex : picked) {
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      if (next > vertex && std::binary_search(picked.begin(), picked.end(), next)) {
        picked.clear();
        return false;
      }
    }
  }
  return true;
}

enum class NiceKind { Leaf, Introduce, Forget, Join };

struct Nice {
  NiceKind kind = NiceKind::Leaf;
  int vertex = -1;
  int left = -1;
  int right = -1;
  std::vector<int> bag;
};

int addNice(std::vector<Nice> &nodes, Nice node) {
  nodes.push_back(std::move(node));
  return static_cast<int>(nodes.size()) - 1;
}

bool treeLex(const std::vector<std::vector<int>> &adj, const std::vector<std::vector<char>> &edge,
             std::vector<int> &picked, int &elimWidth) {
  const int n = static_cast<int>(adj.size());
  if (n > kDpCap) {
    return false;
  }
  std::vector<std::vector<int>> filled = adj;
  std::vector<std::vector<char>> link = edge;
  std::vector<char> alive(static_cast<std::size_t>(n), 1);
  std::vector<std::vector<int>> bagOf(static_cast<std::size_t>(n + 1));
  std::vector<std::vector<int>> elimNbr(static_cast<std::size_t>(n));
  std::vector<int> when(static_cast<std::size_t>(n), -1);
  elimWidth = 0;
  for (int step = 0; step < n; step++) {
    int chosen = -1;
    int bestDegree = n + 1;
    for (int vertex = 0; vertex < n; vertex++) {
      if (alive[static_cast<std::size_t>(vertex)] == 0) {
        continue;
      }
      int degree = 0;
      for (const int next : filled[static_cast<std::size_t>(vertex)]) {
        degree += alive[static_cast<std::size_t>(next)] != 0 ? 1 : 0;
      }
      if (degree < bestDegree) {
        bestDegree = degree;
        chosen = vertex;
      }
    }
    std::vector<int> nbrs;
    nbrs.reserve(static_cast<std::size_t>(bestDegree));
    for (const int next : filled[static_cast<std::size_t>(chosen)]) {
      if (alive[static_cast<std::size_t>(next)] != 0) {
        nbrs.push_back(next);
      }
    }
    if (static_cast<int>(nbrs.size()) + 1 > kBagCap) {
      return false;
    }
    elimWidth = std::max(elimWidth, static_cast<int>(nbrs.size()));
    for (std::size_t a = 0; a < nbrs.size(); a++) {
      for (std::size_t b = a + 1; b < nbrs.size(); b++) {
        const int left = nbrs[a];
        const int right = nbrs[b];
        if (link[static_cast<std::size_t>(left)][static_cast<std::size_t>(right)] != 0) {
          continue;
        }
        link[static_cast<std::size_t>(left)][static_cast<std::size_t>(right)] = 1;
        link[static_cast<std::size_t>(right)][static_cast<std::size_t>(left)] = 1;
        filled[static_cast<std::size_t>(left)].push_back(right);
        filled[static_cast<std::size_t>(right)].push_back(left);
      }
    }
    alive[static_cast<std::size_t>(chosen)] = 0;
    when[static_cast<std::size_t>(chosen)] = step;
    elimNbr[static_cast<std::size_t>(chosen)] = nbrs;
    bagOf[static_cast<std::size_t>(chosen)] = nbrs;
    bagOf[static_cast<std::size_t>(chosen)].push_back(chosen);
    std::sort(bagOf[static_cast<std::size_t>(chosen)].begin(),
              bagOf[static_cast<std::size_t>(chosen)].end());
  }

  std::vector<int> parent(static_cast<std::size_t>(n), -1);
  std::vector<std::vector<int>> kids(static_cast<std::size_t>(n + 1));
  std::vector<int> roots;
  for (int vertex = 0; vertex < n; vertex++) {
    int parentVertex = -1;
    int parentWhen = n + 1;
    for (const int next : elimNbr[static_cast<std::size_t>(vertex)]) {
      const int at = when[static_cast<std::size_t>(next)];
      if (at < parentWhen) {
        parentWhen = at;
        parentVertex = next;
      }
    }
    parent[static_cast<std::size_t>(vertex)] = parentVertex;
    if (parentVertex < 0) {
      roots.push_back(vertex);
    } else {
      kids[static_cast<std::size_t>(parentVertex)].push_back(vertex);
    }
  }
  const int dummy = n;
  kids[static_cast<std::size_t>(dummy)] = roots;

  std::vector<Nice> nodes;
  nodes.reserve(static_cast<std::size_t>(n * kBagCap));
  auto convert = [&](auto &&self, int vertex) -> int {
    const std::vector<int> &target = bagOf[static_cast<std::size_t>(vertex)];
    if (kids[static_cast<std::size_t>(vertex)].empty()) {
      int nodeId = addNice(nodes, Nice{NiceKind::Leaf, -1, -1, -1, {}});
      std::vector<int> bag;
      for (const int introduced : target) {
        bag.push_back(introduced);
        nodeId = addNice(nodes, Nice{NiceKind::Introduce, introduced, nodeId, -1, bag});
      }
      return nodeId;
    }
    std::vector<int> tops;
    for (const int child : kids[static_cast<std::size_t>(vertex)]) {
      int nodeId = self(self, child);
      std::vector<int> bag = nodes[static_cast<std::size_t>(nodeId)].bag;
      for (const int forgotten : bagOf[static_cast<std::size_t>(child)]) {
        if (std::binary_search(target.begin(), target.end(), forgotten)) {
          continue;
        }
        std::vector<int> nextBag;
        nextBag.reserve(bag.size());
        for (const int kept : bag) {
          if (kept != forgotten) {
            nextBag.push_back(kept);
          }
        }
        nodeId = addNice(nodes, Nice{NiceKind::Forget, forgotten, nodeId, -1, nextBag});
        bag.swap(nextBag);
      }
      for (const int introduced : target) {
        if (std::binary_search(bag.begin(), bag.end(), introduced)) {
          continue;
        }
        std::vector<int> nextBag = bag;
        nextBag.push_back(introduced);
        std::sort(nextBag.begin(), nextBag.end());
        nodeId = addNice(nodes, Nice{NiceKind::Introduce, introduced, nodeId, -1, nextBag});
        bag.swap(nextBag);
      }
      if (bag != target) {
        return -1;
      }
      tops.push_back(nodeId);
    }
    if (tops.empty()) {
      return -1;
    }
    int nodeId = tops[0];
    for (std::size_t extra = 1; extra < tops.size(); extra++) {
      nodeId = addNice(nodes, Nice{NiceKind::Join, -1, nodeId, tops[extra], target});
    }
    return nodeId;
  };
  const int root = convert(convert, dummy);
  if (root < 0 || nodes[static_cast<std::size_t>(root)].bag.empty() == false) {
    return false;
  }

  const int words = (n + 63) >> 6;
  std::vector<std::vector<Sol>> tables(nodes.size());
  for (int id = 0; id < static_cast<int>(nodes.size()); id++) {
    const Nice &node = nodes[static_cast<std::size_t>(id)];
    const int bagN = static_cast<int>(node.bag.size());
    if (bagN > kBagCap) {
      return false;
    }
    std::vector<Sol> table(static_cast<std::size_t>(1U << bagN));
    if (node.kind == NiceKind::Leaf) {
      table[0].sz = 0;
    } else if (node.kind == NiceKind::Introduce) {
      const std::vector<Sol> &child = tables[static_cast<std::size_t>(node.left)];
      const std::vector<int> &childBag = nodes[static_cast<std::size_t>(node.left)].bag;
      std::vector<int> pos(static_cast<std::size_t>(n), -1);
      for (int bit = 0; bit < bagN; bit++) {
        pos[static_cast<std::size_t>(node.bag[static_cast<std::size_t>(bit)])] = bit;
      }
      const int childN = static_cast<int>(childBag.size());
      for (std::uint32_t childMask = 0; childMask < (1U << childN); childMask++) {
        const Sol &from = child[childMask];
        if (from.sz < 0) {
          continue;
        }
        std::uint32_t parentMask = 0;
        bool clash = false;
        for (int bit = 0; bit < childN; bit++) {
          if ((childMask & (1U << bit)) == 0U) {
            continue;
          }
          const int other = childBag[static_cast<std::size_t>(bit)];
          parentMask |= 1U << pos[static_cast<std::size_t>(other)];
          if (edge[static_cast<std::size_t>(node.vertex)][static_cast<std::size_t>(other)] != 0) {
            clash = true;
          }
        }
        if (table[parentMask].sz < 0 || betterSol(from, table[parentMask], n)) {
          table[parentMask] = from;
        }
        if (clash) {
          continue;
        }
        const std::uint32_t with = parentMask | (1U << pos[static_cast<std::size_t>(node.vertex)]);
        Sol taken = from;
        taken.sz = from.sz + 1;
        setBit(taken, node.vertex);
        if (betterSol(taken, table[with], n)) {
          table[with] = std::move(taken);
        }
      }
    } else if (node.kind == NiceKind::Forget) {
      const std::vector<Sol> &child = tables[static_cast<std::size_t>(node.left)];
      const std::vector<int> &childBag = nodes[static_cast<std::size_t>(node.left)].bag;
      const int childN = static_cast<int>(childBag.size());
      int drop = -1;
      for (int bit = 0; bit < childN; bit++) {
        if (childBag[static_cast<std::size_t>(bit)] == node.vertex) {
          drop = bit;
        }
      }
      if (drop < 0) {
        return false;
      }
      for (std::uint32_t childMask = 0; childMask < (1U << childN); childMask++) {
        const Sol &from = child[childMask];
        if (from.sz < 0) {
          continue;
        }
        std::uint32_t parentMask = 0;
        int outBit = 0;
        for (int bit = 0; bit < childN; bit++) {
          if (bit == drop) {
            continue;
          }
          if ((childMask & (1U << bit)) != 0U) {
            parentMask |= 1U << outBit;
          }
          outBit++;
        }
        if (betterSol(from, table[parentMask], n)) {
          table[parentMask] = from;
        }
      }
    } else {
      const std::vector<Sol> &left = tables[static_cast<std::size_t>(node.left)];
      const std::vector<Sol> &right = tables[static_cast<std::size_t>(node.right)];
      for (std::uint32_t mask = 0; mask < (1U << bagN); mask++) {
        if (left[mask].sz < 0 || right[mask].sz < 0) {
          continue;
        }
        Sol joined;
        joined.sz = left[mask].sz + right[mask].sz - std::popcount(mask);
        for (int word = 0; word < words; word++) {
          joined.bits[word] = left[mask].bits[word] | right[mask].bits[word];
        }
        table[mask] = joined;
      }
    }
    tables[static_cast<std::size_t>(id)].swap(table);
    if (node.left >= 0 && node.kind != NiceKind::Join) {
      std::vector<Sol>().swap(tables[static_cast<std::size_t>(node.left)]);
    }
    if (node.kind == NiceKind::Join) {
      std::vector<Sol>().swap(tables[static_cast<std::size_t>(node.left)]);
      std::vector<Sol>().swap(tables[static_cast<std::size_t>(node.right)]);
    }
  }
  const Sol &answer = tables[static_cast<std::size_t>(root)][0];
  if (answer.sz < 0) {
    return false;
  }
  picked.clear();
  for (int vertex = 0; vertex < n; vertex++) {
    if (bitOn(answer, vertex)) {
      picked.push_back(vertex);
    }
  }
  if (static_cast<int>(picked.size()) != answer.sz) {
    return false;
  }
  for (const int vertex : picked) {
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      if (next > vertex &&
          std::binary_search(picked.begin(), picked.end(), next)) {
        return false;
      }
    }
  }
  return true;
}

} // namespace

bool eq9BoundedMis(const std::vector<std::vector<int>> &adjIn, std::vector<int> &picked,
                   int &elimWidth) {
  const int n = static_cast<int>(adjIn.size());
  elimWidth = -1;
  picked.clear();
  if (n == 0) {
    elimWidth = 0;
    return true;
  }
  // The König cap and the treewidth cap both sit in front of the dense
  // matrix. A component the line-graph matching declines, and that is
  // larger than kKonigCap, falls back without allocating n*n bytes.
  if (n > kKonigCap) {
    return false;
  }
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
  for (int vertex = 0; vertex < n; vertex++) {
    for (const int next : adjIn[static_cast<std::size_t>(vertex)]) {
      if (next == vertex || next < 0 || next >= n) {
        continue;
      }
      adj[static_cast<std::size_t>(vertex)].push_back(next);
      adj[static_cast<std::size_t>(next)].push_back(vertex);
    }
  }
  for (int vertex = 0; vertex < n; vertex++) {
    std::vector<int> &row = adj[static_cast<std::size_t>(vertex)];
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
  }
  if (bipartiteLex(adj, picked)) {
    elimWidth = 0;
    return true;
  }
  picked.clear();
  if (n > kDpCap) {
    return false;
  }
  std::vector<std::vector<char>> edge(static_cast<std::size_t>(n),
                                      std::vector<char>(static_cast<std::size_t>(n), 0));
  for (int vertex = 0; vertex < n; vertex++) {
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      edge[static_cast<std::size_t>(vertex)][static_cast<std::size_t>(next)] = 1;
    }
  }
  return treeLex(adj, edge, picked, elimWidth);
}

} // namespace ring

#ifdef EQ9_SELFTEST
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

namespace {

std::vector<int> bruteLex(const std::vector<std::vector<int>> &adj) {
  const int n = static_cast<int>(adj.size());
  std::vector<int> nb(static_cast<std::size_t>(n), 0);
  for (int vertex = 0; vertex < n; vertex++) {
    for (const int next : adj[static_cast<std::size_t>(vertex)]) {
      nb[static_cast<std::size_t>(vertex)] |= 1 << next;
    }
  }
  int best = -1;
  int bestMask = 0;
  const int limit = 1 << n;
  for (int mask = 0; mask < limit; mask++) {
    bool ok = true;
    for (int vertex = 0; vertex < n; vertex++) {
      if (((mask >> vertex) & 1) == 0) {
        continue;
      }
      if ((nb[static_cast<std::size_t>(vertex)] & mask) != 0) {
        ok = false;
        break;
      }
    }
    if (!ok) {
      continue;
    }
    const int count = std::popcount(static_cast<unsigned>(mask));
    if (count > best) {
      best = count;
      bestMask = mask;
      continue;
    }
    if (count < best) {
      continue;
    }
    for (int vertex = 0; vertex < n; vertex++) {
      const int left = (mask >> vertex) & 1;
      const int right = (bestMask >> vertex) & 1;
      if (left != right) {
        if (left == 1) {
          bestMask = mask;
        }
        break;
      }
    }
  }
  std::vector<int> out;
  for (int vertex = 0; vertex < n; vertex++) {
    if ((bestMask >> vertex) & 1) {
      out.push_back(vertex);
    }
  }
  return out;
}

std::vector<std::vector<int>> fromEdges(int n, const std::vector<std::pair<int, int>> &edges) {
  std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
  for (const auto &edge : edges) {
    adj[static_cast<std::size_t>(edge.first)].push_back(edge.second);
    adj[static_cast<std::size_t>(edge.second)].push_back(edge.first);
  }
  return adj;
}

void petersen(std::vector<std::pair<int, int>> &edges, int base) {
  for (int i = 0; i < 5; i++) {
    edges.push_back({base + i, base + (i + 1) % 5});
    edges.push_back({base + i, base + i + 5});
    edges.push_back({base + 5 + i, base + 5 + (i + 2) % 5});
  }
}

bool expect(const char *name, const std::vector<std::vector<int>> &adj,
            const std::vector<int> *want) {
  std::vector<int> got;
  int width = -1;
  if (!ring::eq9BoundedMis(adj, got, width)) {
    std::fprintf(stderr, "FAIL %s solver declined\n", name);
    return false;
  }
  const std::vector<int> lex = bruteLex(adj);
  if (got != lex || (want != nullptr && got != *want)) {
    std::fprintf(stderr, "FAIL %s width %d got", name, width);
    for (const int vertex : got) {
      std::fprintf(stderr, " %d", vertex);
    }
    std::fprintf(stderr, " lex");
    for (const int vertex : lex) {
      std::fprintf(stderr, " %d", vertex);
    }
    std::fprintf(stderr, "\n");
    return false;
  }
  std::printf("ok %s n %zu alpha %zu width %d\n", name, adj.size(), got.size(), width);
  return true;
}

} // namespace

int main() {
  int failed = 0;
  failed += expect("empty", {}, nullptr) ? 0 : 1;
  failed += expect("one", fromEdges(1, {}), nullptr) ? 0 : 1;
  failed += expect("edge", fromEdges(2, {{0, 1}}), nullptr) ? 0 : 1;
  failed += expect("triangle", fromEdges(3, {{0, 1}, {1, 2}, {2, 0}}), nullptr) ? 0 : 1;
  failed += expect("path4", fromEdges(4, {{0, 1}, {1, 2}, {2, 3}}), nullptr) ? 0 : 1;
  failed += expect("c5", fromEdges(5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}), nullptr) ? 0 : 1;
  failed += expect("k4e", fromEdges(4, {{0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}), nullptr) ? 0 : 1;
  failed += expect("bowtie",
                   fromEdges(5, {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {3, 4}, {4, 0}}), nullptr)
               ? 0
               : 1;
  failed += expect("two-edges", fromEdges(4, {{0, 1}, {2, 3}}), nullptr) ? 0 : 1;
  std::vector<std::pair<int, int>> pet;
  petersen(pet, 0);
  failed += expect("petersen", fromEdges(10, pet), nullptr) ? 0 : 1;
  std::vector<std::pair<int, int>> chain;
  petersen(chain, 0);
  petersen(chain, 10);
  chain.push_back({0, 10});
  const std::vector<int> wantChain{0, 2, 8, 9, 11, 13, 15, 19};
  failed += expect("chain2", fromEdges(20, chain), &wantChain) ? 0 : 1;
  std::vector<std::pair<int, int>> grid;
  for (int y = 0; y < 3; y++) {
    for (int x = 0; x < 4; x++) {
      const int id = y * 4 + x;
      if (x + 1 < 4) {
        grid.push_back({id, id + 1});
      }
      if (y + 1 < 3) {
        grid.push_back({id, id + 4});
      }
    }
  }
  failed += expect("grid", fromEdges(12, grid), nullptr) ? 0 : 1;
  std::mt19937 rng(20261212);
  std::uniform_real_distribution<double> coin(0.0, 1.0);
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
      const std::string bipName = "bip-" + std::to_string(n) + "-" + std::to_string(sample);
      failed += expect(bipName.c_str(), fromEdges(n, edges), nullptr) ? 0 : 1;
      std::vector<std::pair<int, int>> odd;
      for (int i = 0; i < 5; i++) {
        odd.push_back({i, (i + 1) % 5});
      }
      for (int vertex = 5; vertex < n; vertex++) {
        const int parent = static_cast<int>(rng() % static_cast<unsigned>(vertex));
        odd.push_back({parent, vertex});
      }
      const std::string oddName = "odd-" + std::to_string(n) + "-" + std::to_string(sample);
      failed += expect(oddName.c_str(), fromEdges(n, odd), nullptr) ? 0 : 1;
    }
  }
  if (failed != 0) {
    std::fprintf(stderr, "%d failed\n", failed);
    return 1;
  }
  std::printf("selftest ok\n");
  return 0;
}
#endif
