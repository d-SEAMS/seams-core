// SPDX-License-Identifier: MIT
#pragma once

#include <generic.hpp>
#include <harmonic_arithmetic.hpp>
#include <mol_sys.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

// Which calls stay on the calling thread (CallerOnly, FairWidth). A function
// here is true for a frame on which a team of two, four or eight gains nothing
// over one thread: the team has to be placed and woken, and it waits for every
// worker that shares its cpu with another process. One thread takes 0.03 to
// 0.3 ms at these sizes with the first shell of ice, for which they were
// measured by the least time of many calls. No answer depends on them. A call
// of several steps stays on the calling thread where each of its searches and
// sums does.
namespace seams::solo {

// The atoms a call works on.
struct Atoms {
  const molSys::PointCloud<molSys::Point<double>, double> &cloud;
  // Their types. None names every atom.
  std::span<const int> types = {};
  // Their number, for a call that takes them out of the cloud first.
  int counted = -1;

  // Their number, read no further than `most`.
  int upTo(int most) const {
    if (counted >= 0) return std::min(counted, most);
    if (types.empty()) return std::min(cloud.nop, most);
    int found = 0;
    for (int i = 0; i < cloud.nop && found < most; ++i) {
      const int type = cloud.pts[static_cast<std::size_t>(i)].type;
      found += std::find(types.begin(), types.end(), type) != types.end() ? 1 : 0;
    }
    return found;
  }

  // These atoms as the subset of a cutoff list, in `found`. Null when the frame
  // has no other: its list takes less time without a subset.
  const std::vector<int> *subset(std::vector<int> &found) const {
    const auto named = [this](const auto &point) {
      return std::find(types.begin(), types.end(), point.type) != types.end();
    };
    const auto end = cloud.pts.begin() + std::max(cloud.nop, 0);
    found.clear();
    if (types.empty() || std::all_of(cloud.pts.begin(), end, named)) return nullptr;
    for (auto point = cloud.pts.begin(); point != end; ++point) {
      if (named(*point)) found.push_back(static_cast<int>(point - cloud.pts.begin()));
    }
    return &found;
  }

  // Whether the call sees no atom beside these `found`.
  bool alone(int found) const {
    return counted >= 0 || types.empty() || found == cloud.nop;
  }

  // Neighbours within the cutoff that this many atoms have together when they
  // are spread evenly over the cell. No atom has more than the others, also in
  // a cell without a volume and with a cutoff whose cube no double holds.
  double pairs(int found, double cutoff) const {
    const gen::FracBox box = gen::makeFracBox(cloud);
    const double others = std::max(0, found - 1);
    const double around =
        4.18879 * cutoff * cutoff * cutoff * found / (box.lx * box.ly * box.lz);
    return found * (around < others ? around : others);
  }
};

// The atoms of one type, which has to outlive the answer. Zero or less names
// every atom.
inline Atoms ofType(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                    const int &type) {
  return {cloud, {&type, type > 0 ? 1U : 0U}};
}

// Whether the caller's team has stalled lately. The runs of a call then go to
// linkcell's pool (seams::team::pooled), whose workers have to wake up, and one
// thread does a call of up to about 1 ms in less time.
inline bool crowded() { return seams::teamWidth() > 1 && seams::stalled(); }

// A share of a call takes one thread about 5 us. A team pays from so many shares on
// an idle machine, and its replacement from 128.
inline int shares(int idle) { return crowded() ? 128 : idle; }

// The threads of the caller's team, for a call that needs a share for each of them:
// its part of the start and of every stage takes about as long, and its worker can
// take a core from the caller. Measured for two to eight.
inline int counted() { return std::clamp(seams::teamWidth(), 2, 8); }

// k nearest neighbours. Twelve take one thread five to nine times as long as
// four.
inline int nearestAtoms(int k) { return (k > 8 ? 64 : 768) * (crowded() ? 8 : 1); }

inline bool nearest(const Atoms &atoms, int k) {
  const int most = nearestAtoms(k);
  return atoms.upTo(most) < most;
}

// Rows of a cutoff list from linkcell. An atom costs as much as 20 pairs, so
// the size goes from 627 atoms at 3.5 Angstrom to 141 at 9.
inline bool cutoffList(const Atoms &atoms, double cutoff) {
  const int work = 16000 * (crowded() ? 8 : 1);
  const int most = work / 20;
  const int found = atoms.upTo(most);
  return found < most && 20.0 * found + atoms.pairs(found, cutoff) < work;
}

// CSR of a cutoff list (orthoFullCsr). One thread finds each pair once, a team
// finds it from both ends. Tilted cells have a walk of their own.
inline bool cutoffCsr(const Atoms &atoms) {
  const int most = atoms.cloud.box.size() >= 6 ? 1024 : 2048;
  return atoms.upTo(most) < most;
}

// Filter of the candidates that a list with a skin keeps from frame to frame
// (nneigh::CutoffSkin), for so many of them.
constexpr bool candidates(std::size_t pairs) { return pairs < 8192; }

// Radical Voronoi cells of so many sites. One takes a thread about 10 us and
// waits for no other.
constexpr bool cells(std::size_t sites) { return sites < 16; }

// Bonds whose q_l is one share in the arithmetic in use. A bond takes up to twice
// as long in dot2 and repro as in FP64, and up to three times as long in ozaki-i
// and ozaki-ii. The degree counts for less.
inline int bondShare() {
  switch (product::mode()) {
  case product::Mode::OzakiI:
  case product::Mode::OzakiII:
    return 128;
  case product::Mode::Dot2:
  case product::Mode::Repro:
    return 256;
  case product::Mode::Fp64:
    break;
  }
  return 512;
}

// Atoms whose l = 3 bonds are one share. Per atom dot2 and repro take twice as long
// as FP64, ozaki-ii six times and ozaki-i eleven times. Another sum than left
// takes about 1.6 times as long in FP64.
inline int bondAtoms(product::Mode mode, product::Reduction sum) {
  switch (mode) {
  case product::Mode::OzakiI:
    return 12;
  case product::Mode::OzakiII:
    return 20;
  case product::Mode::Dot2:
  case product::Mode::Repro:
    return 64;
  case product::Mode::Fp64:
    break;
  }
  return sum == product::Reduction::Left ? 128 : 80;
}

// q_l over given rows, each with its atom first. As many rows as that go to a
// team however few bonds they have.
inline bool orderRows(const std::vector<std::vector<int>> &rows) {
  const auto most = static_cast<std::size_t>(bondShare() * shares(counted()));
  if (rows.size() >= most) return false;
  std::size_t bonds = 0;
  for (const auto &row : rows) {
    bonds += row.empty() ? 0 : row.size() - 1;
  }
  return bonds < most;
}

// q_l over the k nearest neighbours: the search and the sum. The search takes most
// of the time, and a team of any width pays from about the same size.
inline bool orderNearest(const Atoms &atoms, int k) {
  const int search = nearestAtoms(k);
  const int most = crowded() ? search : std::min(search, 2 * bondShare() / std::max(k, 1));
  return atoms.upTo(most) < most;
}

// Fewer than `most` atoms with fewer than `most` pairs.
inline bool fewPairs(const Atoms &atoms, double cutoff, int most) {
  const int found = atoms.upTo(most);
  return found < most && atoms.pairs(found, cutoff) < most;
}

// q_l within a cutoff: the list and the sum. Ice has four bonds an atom at
// 3.5 Angstrom where evenly spread atoms have 5.5. With `local`, the call
// takes neither the average over the neighbours nor w_l, and an atom then takes
// less time. The list takes most of the time.
inline bool orderCutoff(const Atoms &atoms, double cutoff, int orderL, bool local) {
  const seams::harmonics::Arithmetic math;
  if (local && math.plain() && (orderL == 4 || orderL == 6)) {
    constexpr int most = 640;
    const int found = atoms.upTo(most);
    if (found < most && atoms.alone(found)) return true;
  }
  return fewPairs(atoms, cutoff, bondShare() / 2 * shares(6));
}

// q4, q6 and CHILL+ in one pass over the list (chill::q4q6ChillPlus), which
// takes twice as long as one degree.
inline bool orderChillCutoff(const Atoms &atoms, double cutoff) {
  return fewPairs(atoms, cutoff, bondShare() / 8 * 3 * shares(2 * counted()));
}

// CHILL and CHILL+ within a cutoff: the list, and four bonds for each atom.
inline bool chillCutoff(const Atoms &atoms) {
  const int most = 32 * shares(8);
  return atoms.upTo(most) < most;
}

// Rings. The search gives each thread of its team ringShare vertices, so a
// graph with fewer than two shares is searched on one. Atoms without a
// neighbour, such as the hydrogens of water, are vertices that take no time.
// The rings of a graph with a row of more than ringCrowd are counted by the
// whole team.
inline constexpr int ringShare = 80;
inline constexpr int ringCrowd = 16;

// For so many atoms with neighbours, none with more than `most`.
constexpr bool rings(int atoms, double most) {
  return atoms < 2 * ringShare && most <= ringCrowd;
}

// The graph as a CSR.
inline bool rings(std::span<const int> offsets) {
  int atoms = 0;
  long long longest = 0;
  for (std::size_t i = 1; i < offsets.size() && atoms < 2 * ringShare; ++i) {
    const long long row = static_cast<long long>(offsets[i]) - offsets[i - 1];
    atoms += row > 0 ? 1 : 0;
    longest = std::max(longest, row);
  }
  return rings(atoms, static_cast<double>(longest));
}

// The graph of a cutoff list.
inline bool ringCutoff(const Atoms &atoms, double cutoff) {
  const int found = atoms.upTo(2 * ringShare);
  return rings(found, atoms.pairs(found, cutoff) / std::max(found, 1));
}

// The graph of the k nearest neighbours.
inline bool ringNearest(const Atoms &atoms, int k) {
  return rings(atoms.upTo(2 * ringShare), k);
}

} // namespace seams::solo
