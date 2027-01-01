// Copyright (c) d-SEAMS developers
#include "../../tests/fresh_temp.hpp"
#include "../../tests/open_files.hpp"
#include "../../tests/settled_files.hpp"
#include "seams_lang.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace {

int check(bool ok, const char *message) {
  if (!ok) {
    std::cerr << message << "\n";
    return 1;
  }
  return 0;
}

// A diamond lattice of type 1 with a type 2 atom beside each site. The type 2
// atoms make the same lattice. Each has 64 sites with bonds of 2.75.
struct TwoLattices {
  std::vector<double> xyz;
  std::vector<int> types;
  std::vector<int> ids;
  double box[9] = {};

  TwoLattices() {
    const double a = 2.75 * 4.0 / std::sqrt(3.0);
    const double fcc[4][3] = {{0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
    for (int i = 0; i < 2; ++i) {
      for (int j = 0; j < 2; ++j) {
        for (int k = 0; k < 2; ++k) {
          for (const auto &shift : fcc) {
            for (double site : {0.0, 0.25}) {
              const double x = (i + shift[0] + site) * a;
              const double y = (j + shift[1] + site) * a;
              const double z = (k + shift[2] + site) * a;
              xyz.insert(xyz.end(), {x, y, z, x + 0.6, y + 0.6, z});
              types.insert(types.end(), {1, 2});
            }
          }
        }
      }
    }
    for (int i = 0; i < atoms(); ++i) {
      ids.push_back(i + 1);
    }
    std::fill(box + 3, box + 6, 2 * a);
  }

  int atoms() const { return static_cast<int>(types.size()); }

  seams_frame *frame() const {
    return seams_frame_from_arrays(xyz.data(), atoms(), box, types.data(), ids.data());
  }
};

// Selecting type 1 must give the rows a type 1 graph gives, with the
// type 2 atoms on no cycle.
int chordless_selection() {
  const TwoLattices lattice;
  const std::vector<int> &types = lattice.types;
  const int n = lattice.atoms();
  seams_frame *typed = lattice.frame();
  seams_frame *picked = lattice.frame();
  int bad = check(typed != nullptr && picked != nullptr, "chordless frames");
  if (bad != 0) {
    return bad;
  }
  bad += check(seams_frame_select(picked, 1, nullptr, 0) == 0, "select type 1");
  int want_n = 0;
  int got_n = 0;
  std::vector<int> want_per(static_cast<std::size_t>(n), -1);
  std::vector<int> got_per(static_cast<std::size_t>(n), -1);
  bad += check(seams_frame_chordless(typed, 3.5, 1, "cutoff", 6, nullptr, 0, &want_n,
                                     want_per.data()) == 0,
               "typed count");
  bad += check(seams_frame_chordless(picked, 3.5, 0, "cutoff", 6, nullptr, 0, &got_n,
                                     got_per.data()) == 0,
               "selected count");
  bad += check(want_n == 64 * 12 / 6 && got_n == want_n, "twelve six-cycles per site");
  std::vector<int> want(static_cast<std::size_t>(want_n) * 6);
  std::vector<int> got(want.size());
  bad += check(seams_frame_chordless(typed, 3.5, 1, nullptr, 6, want.data(),
                                     static_cast<int>(want.size()), &want_n, nullptr) == 0,
               "typed rows");
  bad += check(seams_frame_chordless(picked, 3.5, 0, "", 6, got.data(),
                                     static_cast<int>(got.size()), &got_n, nullptr) == 0,
               "selected rows");
  bad += check(want == got && want_per == got_per, "selection matches the type 1 graph");
  for (int i = 0; i < n; ++i) {
    bad += check(got_per[static_cast<std::size_t>(i)] == (types[static_cast<std::size_t>(i)] == 1 ? 12 : 0),
                 "per-atom counts");
  }
  bad += check(seams_frame_chordless(typed, 3.5, 1, "cutoff", 6, got.data(),
                                     static_cast<int>(got.size()) - 1, &got_n, nullptr) == 1 &&
                   got_n == want_n,
               "short buffer still counts");
  bad += check(seams_frame_chordless(typed, 3.5, 1, "seeded", 6, nullptr, 0, &got_n, nullptr) == 1,
               "seeded is not a chordless graph");
  bad += check(seams_frame_chordless(typed, 3.5, 1, "cutoff", 13, nullptr, 0, &got_n, nullptr) == 1,
               "size 13");
  bad += check(seams_frame_chordless(typed, 1.0, 1, "mutual", 6, nullptr, 0, &got_n, nullptr) == 0 &&
                   got_n == 0,
               "mutual chordless inside cutoff + 1.5");
  int hex_cages = -1;
  int cubic_cages = -1;
  int water_cages = -1;
  bad += check(seams_frame_cages(typed, 1.0, 1, 4, "seeded", 0, nullptr, &hex_cages,
                                 &cubic_cages, &water_cages, nullptr) == 0 &&
                   hex_cages == 0 && cubic_cages == 0 && water_cages == 64,
               "seeded cages inside cutoff + 1.5");
  std::vector<double> far_q6(static_cast<std::size_t>(n), 1.0);
  bad += check(seams_frame_steinhardt_graph(typed, 1.0, 1, 6, "mutual", far_q6.data(), nullptr) == 0 &&
                   far_q6[0] == 0.0,
               "mutual steinhardt inside cutoff + 1.5");
  seams_frame *empty = seams_frame_read("traj/ice1h.lammpstrj", 1, 9);
  if (empty == nullptr) {
    const auto empty_dump = dseams_test::freshDir() / "empty.lammpstrj";
    {
      std::ofstream out(empty_dump);
      out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
             "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
             "ITEM: ATOMS id type x y z\n";
    }
    empty = seams_frame_read(empty_dump.string().c_str(), 1, 0);
    std::filesystem::remove_all(empty_dump.parent_path());
  }
  double empty_q4 = 0.0;
  double empty_q6 = 0.0;
  int empty_counts[9] = {9, 9, 9, 9, 9, 9, 9, 9, 9};
  bad += check(empty != nullptr &&
                   seams_frame_q4_q6_chill(empty, 3.5, 0, &empty_q4, &empty_q6, nullptr, nullptr,
                                           nullptr, empty_counts) == 0 &&
                   empty_counts[0] == 0 && empty_counts[6] == 0,
               "empty q4 q6 chill zeros counts");
  std::fill_n(empty_counts, 9, 9);
  bad += check(empty != nullptr &&
                   seams_frame_chill_plus(empty, 3.5, 0, "cutoff", nullptr, empty_counts) == 0 &&
                   std::count(empty_counts, empty_counts + 9, 0) == 9,
               "empty cutoff chill plus zeros counts");
  seams_frame_free(empty);
  seams_frame_free(typed);
  seams_frame_free(picked);
  return bad;
}

// Three atoms that bond each other make one triangle, whether the bonds come
// from a fresh list, a new skin list or a skin list kept from the last call.
int skin_list_triangle(const std::vector<double> &xyz, const double *box, double cutoff,
                       const std::string &name) {
  const int types[3] = {1, 1, 1};
  const int ids[3] = {1, 2, 3};
  seams_frame *frame = seams_frame_from_arrays(xyz.data(), 3, box, types, ids);
  int bad = check(frame != nullptr, (name + " frame").c_str());
  if (bad != 0) {
    return bad;
  }
  const auto one_triangle = [&](double extra, int want_reused, const char *what) {
    int labels[3] = {};
    int counts[9] = {};
    int rings[4] = {};
    seams_phase_times times = {};
    const int rc = seams_frame_chill_rings(frame, cutoff, 1, "cutoff", 3, extra, labels, counts,
                                           rings, 4, &times);
    return check(rc == 0 && rings[3] == 1 && times.reused == want_reused,
                 (name + ": " + what).c_str());
  };
  const auto shifted = [&](double dy) {
    std::vector<double> moved = xyz;
    for (std::size_t i = 1; i < moved.size(); i += 3) {
      moved[i] += dy;
    }
    return seams_frame_set_positions(frame, moved.data(), 3, box) == 0;
  };
  const double skin = 0.5;
  bad += one_triangle(0.0, 0, "fresh list");
  bad += one_triangle(skin, 0, "new skin list");
  bad += one_triangle(skin, 1, "same frame again");
  bad += check(shifted(0.125), "shift by a quarter of the skin");
  bad += one_triangle(skin, 1, "atoms moved by less than half the skin");
  bad += check(shifted(0.5), "shift by the skin");
  bad += one_triangle(skin, 0, "atoms moved by more than half the skin");
  seams_frame_free(frame);
  return bad;
}

int skin_list_matches_fresh_list() {
  // 0.3 and 9.8 are 7e-16 closer than 0.5 across the face, while 0.3 - 9.8 + 10
  // is 0.5 in binary64.
  const double cube[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  int bad = skin_list_triangle({0.3, 0, 0, 9.8, 0, 0, 0.05, 0.25, 0}, cube, 0.5,
                               "pair within rounding of the cutoff");
  // The nearest image of the second atom is at (-1.06, 1.96, 0), 2.23 away. The
  // wrap in cell coordinates leaves it at (2.94, 1.96, 0), 3.53 away.
  const double leaning[9] = {0, 0, 0, 4, 4, 4, 2, 0, 0};
  bad += skin_list_triangle({0, 0, 0, 2.94, 1.96, 0, 3.5, 1, 0}, leaning, 2.5,
                            "pair whose wrap is not the nearest image");
  return bad;
}

// CHILL+ labels and rings of up to six atoms on the cutoff graph, type 0.
struct ChillRings {
  int rc = 1;
  int reused = -1;
  std::vector<int> labels;
  std::array<int, 9> counts{};
  std::array<int, 7> rings{};

  bool matches(const ChillRings &other) const {
    return rc == 0 && other.rc == 0 && labels == other.labels && counts == other.counts &&
           rings == other.rings;
  }
};

ChillRings chill_rings(seams_frame *frame, double cutoff, double skin) {
  ChillRings out;
  out.labels.assign(static_cast<std::size_t>(seams_frame_nop(frame)), -1);
  seams_phase_times times = {};
  out.rc = seams_frame_chill_rings(frame, cutoff, 0, "cutoff", 6, skin, out.labels.data(),
                                   out.counts.data(), out.rings.data(),
                                   static_cast<int>(out.rings.size()), &times);
  out.reused = times.reused;
  return out;
}

// Six atoms on a hexagon, each bonded to the next one. Their types alternate
// and the first is 0, so a call with type 0 bonds every atom.
int skin_list_hexagon() {
  std::vector<double> xyz;
  std::vector<int> types;
  std::vector<int> ids;
  for (int k = 0; k < 6; ++k) {
    const double angle = k * std::numbers::pi / 3.0;
    xyz.insert(xyz.end(), {10.0 + 2.75 * std::cos(angle), 10.0 + 2.75 * std::sin(angle), 10.0});
    types.push_back(k % 2);
    ids.push_back(k + 1);
  }
  const double cube[9] = {0, 0, 0, 20, 20, 20, 0, 0, 0};
  const double wider[9] = {0, 0, 0, 20.01, 20.01, 20.01, 0, 0, 0};
  seams_frame *frame = seams_frame_from_arrays(xyz.data(), 6, cube, types.data(), ids.data());
  int bad = check(frame != nullptr, "hexagon frame");
  if (bad != 0) {
    return bad;
  }
  const ChillRings fresh = chill_rings(frame, 3.5, 0.0);
  bad += check(fresh.rc == 0 && fresh.rings[6] == 1, "one ring through both types");
  const ChillRings built = chill_rings(frame, 3.5, 0.5);
  bad += check(built.matches(fresh) && built.reused == 0, "new skin list on both types");
  bad += check(seams_frame_set_positions(frame, xyz.data(), 6, wider) == 0, "wider cell");
  const ChillRings kept = chill_rings(frame, 3.5, 0.5);
  bad += check(kept.matches(fresh) && kept.reused == 1, "skin list in a wider cell");
  // An atom without a place has no bonds, with a skin list as without one.
  xyz[0] = std::numeric_limits<double>::quiet_NaN();
  bad += check(seams_frame_set_positions(frame, xyz.data(), 6, wider) == 0, "atom without a place");
  const ChillRings open = chill_rings(frame, 3.5, 0.0);
  bad += check(open.rc == 0 && open.rings[6] == 0, "no ring through an atom without a place");
  bad += check(chill_rings(frame, 3.5, 0.5).matches(open), "skin list with an atom without a place");
  seams_frame_free(frame);
  return bad;
}

// The bonds join the selected atoms, whatever keeps the list.
int chill_rings_selection() {
  const TwoLattices lattice;
  seams_frame *frame = lattice.frame();
  int bad = check(frame != nullptr, "frame with a selection");
  if (bad != 0) {
    return bad;
  }
  bad += check(seams_frame_select(frame, 2, nullptr, 0) == 0, "select type 2");
  std::vector<int> cubic(lattice.types.size());
  std::transform(lattice.types.begin(), lattice.types.end(), cubic.begin(),
                 [](int type) { return type == 2 ? 0 : 6; });
  std::vector<int> labels(cubic.size(), -1);
  std::array<int, 9> counts{};
  bad += check(seams_frame_chill_plus(frame, 3.5, 0, "cutoff", labels.data(), counts.data()) == 0 &&
                   labels == cubic && counts[0] == 64,
               "the selected atoms are cubic ice");
  const std::pair<double, int> calls[] = {{0.0, 0}, {0.5, 0}, {0.5, 1}};
  for (const auto &[skin, reused] : calls) {
    const ChillRings got = chill_rings(frame, 3.5, skin);
    bad += check(got.rc == 0 && got.labels == cubic && got.counts == counts,
                 "labels of the selected atoms");
    bad += check(got.rings[6] == 64 * 12 / 6, "rings of the selected atoms");
    bad += check(got.reused == reused, "skin list of the selected atoms");
  }
  seams_frame_free(frame);
  return bad;
}

// The neighbour count and the order parameters are those of the selected atoms,
// as on a frame where the call names their type. Every other atom gets zero.
int order_selection() {
  const TwoLattices lattice;
  seams_frame *typed = lattice.frame();
  seams_frame *picked = lattice.frame();
  int bad = check(typed != nullptr && picked != nullptr, "order parameter frames");
  if (bad != 0) {
    return bad;
  }
  bad += check(seams_frame_select(picked, 2, nullptr, 0) == 0, "select type 2");
  for (const std::string graph : {"cutoff", "mutual"}) {
    const auto pairs = [&](seams_frame *frame, int type) {
      return seams_frame_neighbours(frame, 3.5, type, graph.c_str()) == 0
                 ? seams_frame_neighbour_pairs(frame)
                 : -1;
    };
    bad += check(pairs(typed, 2) == 64 * 4, (graph + " pairs of type 2").c_str());
    bad += check(pairs(picked, 0) == 64 * 4, (graph + " pairs of the selected atoms").c_str());
    bad += check(pairs(picked, 1) == 0, (graph + " pairs of a type left out").c_str());
  }

  const std::size_t n = lattice.types.size();
  using Column = std::vector<double>;
  const Column unset(n, -1.0);
  const auto matches = [&](const Column &got, const Column &want) {
    for (std::size_t i = 0; i < n; ++i) {
      if ((got[i] != 0.0) != (lattice.types[i] == 2) || !(std::abs(got[i] - want[i]) < 1e-12)) {
        return false;
      }
    }
    return true;
  };
  for (const int l : {4, 6}) {
    Column want = unset;
    Column got = unset;
    bad += check(seams_frame_wl(typed, 3.5, 2, l, want.data()) == 0 &&
                     seams_frame_wl(picked, 3.5, 0, l, got.data()) == 0 && matches(got, want),
                 ("w" + std::to_string(l) + " of the selected atoms").c_str());
  }
  std::array<Column, 4> want = {unset, unset, unset, unset};
  bad += check(seams_frame_q4_q6(typed, 3.5, 2, want[0].data(), want[1].data(), want[2].data(),
                                 want[3].data()) == 0,
               "q4 and q6 of type 2");
  for (const bool average : {false, true}) {
    std::array<Column, 4> got = {unset, unset, unset, unset};
    bad += check(seams_frame_q4_q6(picked, 3.5, 0, got[0].data(), got[1].data(),
                                   average ? got[2].data() : nullptr,
                                   average ? got[3].data() : nullptr) == 0,
                 "q4 and q6 with a selection");
    for (std::size_t c = 0; c < got.size(); ++c) {
      bad += check(c < 2 || average ? matches(got[c], want[c]) : got[c] == unset,
                   "q4 and q6 of the selected atoms");
    }
  }
  std::vector<int> cubic(n);
  std::transform(lattice.types.begin(), lattice.types.end(), cubic.begin(),
                 [](int type) { return type == 2 ? 0 : 6; });
  std::vector<int> labels(n, -1);
  std::array<int, 9> counts{};
  std::array<Column, 4> got = {unset, unset, unset, unset};
  bad += check(seams_frame_q4_q6_chill(picked, 3.5, 0, got[0].data(), got[1].data(),
                                       got[2].data(), got[3].data(), labels.data(),
                                       counts.data()) == 0,
               "q4, q6 and CHILL+ with a selection");
  for (std::size_t c = 0; c < got.size(); ++c) {
    bad += check(matches(got[c], want[c]), "q4 and q6 beside CHILL+");
  }
  bad += check(labels == cubic && counts[0] == 64, "CHILL+ labels beside q4 and q6");
  seams_frame_free(typed);
  seams_frame_free(picked);
  return bad;
}

int rdf2d_elongated_triclinic() {
  const double lx = 1.0e4;
  const double ly = 12.0;
  const double lz = 12.0;
  const double xy = 3.0;
  const double xz = 3.0;
  const double yz = 0.0;
  const int n = 40;
  unsigned s = 12345;
  auto u = [&]() {
    s = s * 1103515245u + 12345u;
    return static_cast<double>(s >> 8) / static_cast<double>(1 << 24);
  };
  std::vector<double> xyz;
  std::vector<int> types(static_cast<std::size_t>(n), 1);
  std::vector<int> ids;
  for (int i = 0; i < n; ++i) {
    const double fa = u();
    const double fb = u();
    const double fc = u();
    xyz.push_back(fa * lx + fb * xy + fc * xz);
    xyz.push_back(fb * ly + fc * yz);
    xyz.push_back(fc * lz);
    ids.push_back(i + 1);
  }
  const double box[9] = {0.0, 0.0, 0.0, lx, ly, lz, xy, xz, yz};
  seams_frame *frame = seams_frame_from_arrays(xyz.data(), n, box, types.data(), ids.data());
  int bad = check(frame != nullptr, "rdf2d elongated frame");
  if (bad != 0) {
    return bad;
  }
  const double cutoff = 0.5 * lx;
  const double bw = 0.5;
  const int nbin = seams_frame_rdf2d_nbin(cutoff, bw);
  bad += check(nbin > 0, "rdf2d nbin > 0");
  std::vector<double> r(static_cast<std::size_t>(nbin), 0.0);
  std::vector<double> g(static_cast<std::size_t>(nbin), 0.0);
  bad += check(seams_frame_rdf2d(frame, cutoff, bw, nullptr, r.data(), g.data()) == 0,
               "seams_frame_rdf2d elongated");
  seams_frame_free(frame);

  auto exactMin = [&](double dx, double dy, double dz) {
    const double kw = std::round(-dz / lz);
    const double zw = dz + kw * lz;
    const double y0w = dy + kw * yz;
    const double jw = std::round(-y0w / ly);
    const double yw = y0w + jw * ly;
    const double x0w = dx + jw * xy + kw * xz;
    const double xw = x0w + std::round(-x0w / lx) * lx;
    double best = xw * xw + yw * yw + zw * zw;
    const double R = std::sqrt(best);
    const long k0 = static_cast<long>(std::floor((-dz - R) / lz)) - 1;
    const long k1 = static_cast<long>(std::ceil((-dz + R) / lz)) + 1;
    for (long k = k0; k <= k1; ++k) {
      const double z = dz + static_cast<double>(k) * lz;
      if (z * z > best) {
        continue;
      }
      const double rem = std::sqrt(best - z * z);
      const double y0 = dy + static_cast<double>(k) * yz;
      const long j0 = static_cast<long>(std::floor((-y0 - rem) / ly)) - 1;
      const long j1 = static_cast<long>(std::ceil((-y0 + rem) / ly)) + 1;
      for (long j = j0; j <= j1; ++j) {
        const double y = y0 + static_cast<double>(j) * ly;
        const double x0 = dx + static_cast<double>(j) * xy + static_cast<double>(k) * xz;
        const double ic = std::round(-x0 / lx);
        for (double i = ic - 1.0; i <= ic + 1.0; i += 1.0) {
          const double x = x0 + i * lx;
          best = std::min(best, x * x + y * y + z * z);
        }
      }
    }
    return std::sqrt(best);
  };

  std::vector<int> hist(static_cast<std::size_t>(nbin), 0);
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const double dist = exactMin(
          xyz[3 * static_cast<std::size_t>(j)] - xyz[3 * static_cast<std::size_t>(i)],
          xyz[3 * static_cast<std::size_t>(j) + 1] - xyz[3 * static_cast<std::size_t>(i) + 1],
          xyz[3 * static_cast<std::size_t>(j) + 2] - xyz[3 * static_cast<std::size_t>(i) + 2]);
      if (dist <= cutoff) {
        hist[static_cast<std::size_t>(std::min(static_cast<int>(dist / bw), nbin - 1))] += 2;
      }
    }
  }
  const double volume = lx * ly * lz;
  const double density = static_cast<double>(n) / volume;
  int mismatches = 0;
  for (int b = 0; b < nbin; ++b) {
    const double rb = bw * (static_cast<double>(b) + 0.5);
    const double factor = rb > lz ? lz / (2.0 * rb) : 1.0 - rb / (2.0 * lz);
    const double binVol = 4.0 * std::numbers::pi * std::pow(bw, 3.0) *
                          (std::pow(b + 1, 3.0) - std::pow(b, 3.0)) / 3.0;
    const double refG = static_cast<double>(hist[static_cast<std::size_t>(b)]) /
                        (binVol * static_cast<double>(n) * density * factor);
    if (std::abs(g[static_cast<std::size_t>(b)] - refG) > 1e-10 * (1.0 + std::abs(refG))) {
      ++mismatches;
    }
  }
  bad += check(mismatches == 0, "seams_frame_rdf2d matches exact brute force");
  return bad;
}

// Without a bin width the bins are 0.05 wide in the count, in the distances
// and in the values.
int rdf2d_without_width(const std::string &folder) {
  const TwoLattices lattice;
  const double cutoff = 3.5;
  int bad = 0;
  auto sampled = [&](double width, const char *output) {
    const auto bins = static_cast<std::size_t>(seams_frame_rdf2d_nbin(cutoff, width));
    std::vector<double> r(bins);
    std::vector<double> g(bins);
    seams_frame *frame = lattice.frame();
    bad += check(seams_frame_rdf2d(frame, cutoff, width, output, r.data(), g.data()) == 0,
                 "seams_frame_rdf2d with and without a width");
    seams_frame_free(frame);
    return std::pair(r, g);
  };
  const auto [r, g] = sampled(0.05, nullptr);
  bad += check(r.size() == 70 && std::abs(r.back() - 3.475) < 1e-12, "seventy bins to 3.5");
  // The bonds of 2.75 stand on the edge of bin 55, the pairs of 0.6 sqrt(2) in bin 16.
  bad += check(g[16] > 0.0 && g[54] + g[55] > 0.0 && g[0] == 0.0, "pairs in their bins");
  for (const double width : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
    for (const char *output : {static_cast<const char *>(nullptr), folder.c_str()}) {
      bad += check(sampled(width, output) == std::pair(r, g), "a width that is not positive");
    }
  }
  return bad;
}

// A call that writes files returns 1 when one of them does not reach its
// place, and the message names the place and the reason.
int results_without_a_place(const std::string &plainFile) {
  namespace fs = std::filesystem;
  struct Call {
    std::string firstFile;
    std::function<int(seams_frame *, const char *)> write;
  };
  const std::vector<Call> calls = {
      {"topoMonolayer/rdf.dat",
       [](seams_frame *frame, const char *directory) {
         std::vector<double> r(70);
         std::vector<double> g(70);
         return seams_frame_rdf2d(frame, 3.5, 0.05, directory, r.data(), g.data());
       }},
      {"topoINT/nPrisms.dat",
       [](seams_frame *frame, const char *directory) {
         std::array<seams_prism_row, 4> rows{};
         int count = 4;
         return seams_frame_prisms(frame, 3.5, 1, 6, directory, rows.data(), &count);
       }},
      {"topoMonolayer/coverageAreaXY.dat",
       [](seams_frame *frame, const char *directory) {
         std::array<int, 7> counts{};
         return seams_frame_monolayer(frame, 3.5, 1, 6, 1.0, directory, counts.data(), 7);
       }},
  };
  const TwoLattices lattice;
  int bad = 0;
  for (const Call &call : calls) {
    auto outcome = [&](const fs::path &directory) {
      seams_frame *frame = lattice.frame();
      const int status = call.write(frame, directory.string().c_str());
      const std::string said = seams_lang_last_error();
      seams_frame_free(frame);
      return std::pair(status, said);
    };
    const auto usable = dseams_test::freshDir();
    bad += check(outcome(usable) == std::pair(0, std::string()) &&
                     fs::exists(usable / call.firstFile),
                 ("no " + call.firstFile).c_str());

    const auto [unmade, why] = outcome(fs::path(plainFile) / "results");
    bad += check(unmade == 1 && why.starts_with("cannot make directory " + plainFile + "/results") &&
                     why.ends_with(std::make_error_code(std::errc::not_a_directory).message()),
                 ("a directory that cannot be made for " + call.firstFile + ": " + why).c_str());

    if (fs::exists("/dev/full")) {
      const auto file = dseams_test::freshDir() / call.firstFile;
      fs::create_directories(file.parent_path());
      fs::create_symlink("/dev/full", file);
      const auto [cut, reason] = outcome(file.parent_path().parent_path());
      bad += check(cut == 1 && reason == "cannot write " + file.string() + ": " +
                                             std::make_error_code(std::errc::no_space_on_device).message(),
                   ("a full disk under " + call.firstFile + ": " + reason).c_str());
    }
  }
  return bad;
}

// A dump read without a type gives the atoms named oxygen, whether its IDs count
// from 1 or have gaps. The oxygens of its second frame have two types, which are
// no one species.
int oxygens_by_name(const std::filesystem::path &folder) {
  int bad = 0;
  for (const int step : {1, 2}) {
    const std::string path = (folder / ("names" + std::to_string(step) + ".lammpstrj")).string();
    {
      std::ofstream out(path);
      for (const int second : {1, 4}) {
        out << "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n"
               "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
               "ITEM: ATOMS id type element x y z\n"
            << "1 1 O 1 5 4\n"
            << 1 + step << " 2 H 2 5 4\n"
            << 1 + 2 * step << " " << second << " O 3 5 4\n";
      }
    }
    seams_frame *frame = seams_frame_read(path.c_str(), 1, 0);
    const bool both = frame != nullptr && seams_frame_nop(frame) == 2;
    bad += check(both, "both atoms named oxygen stay");
    if (both) {
      const int *ids = seams_frame_ids(frame);
      const int *types = seams_frame_types(frame);
      bad += check(ids[0] == 1 && ids[1] == 1 + 2 * step, "the IDs of the named oxygens");
      bad += check(types[0] == 1 && types[1] == 1, "the types of the named oxygens");
    }
    seams_frame_free(frame);
    frame = seams_frame_read(path.c_str(), 2, 0);
    bad += check(frame == nullptr, "named oxygens of two types");
    bad += check(std::string(seams_lang_last_error()) ==
                     "cannot read frame 2 of " + path +
                         ": the atoms named oxygen have the types 1, 4; ask for one type",
                 "the message names both types");
    seams_frame_free(frame);
  }
  return bad;
}

#if defined(SEAMS_HAS_READCON) || defined(SEAMS_HAS_CHEMFILES)
// The atoms of one frame of a file, or -1 when it cannot be read.
int atoms_of(const std::string &path, int index) {
  seams_frame *frame = seams_frame_read(path.c_str(), index, -1);
  const int count = frame != nullptr ? seams_frame_nop(frame) : -1;
  seams_frame_free(frame);
  return count;
}

// The second of three frames has a coordinate that is no number. The frames
// around it are read, and the message tells it from a frame past the end.
int broken_second_frame(const std::string &path) {
  int bad = check(atoms_of(path, 1) == 1, "the frame before a broken one");
  bad += check(atoms_of(path, 2) == -1, "a broken frame");
  const std::string broken = seams_lang_last_error();
  bad += check(broken.starts_with("cannot read frame 2 of " + path + ": "),
               "the message names the broken frame");
  bad += check(atoms_of(path, 3) == 2, "the frame behind a broken one");
  bad += check(atoms_of(path, 4) == -1, "a frame past the end");
  const std::string past = seams_lang_last_error();
  bad += check(past.find(" is past the ") != std::string::npos, "the message names the end");
  bad += check(seams_lang_path_nframes(path.c_str()) == 3, "a broken frame counts");
  return bad;
}
#endif

#ifdef SEAMS_HAS_CHEMFILES
// Fifty frames by number, each after a count of the frames, read less than the
// file has. Every frame has an atom more than the one before it.
int frames_by_number(const std::filesystem::path &file) {
  const int frames = 400;
  {
    std::ofstream out(file);
    for (int index = 1; index <= frames; ++index) {
      const int atoms = 500 + index;
      out << atoms << "\nProperties=species:S:1:pos:R:3 Lattice=\"50 0 0 0 50 0 0 0 50\"\n";
      for (int atom = 0; atom < atoms; ++atom) {
        out << "O 10.000000 20.000000 30.000000\n";
      }
    }
  }
  const std::string path = file.string();
  const auto whole = static_cast<long long>(std::filesystem::file_size(file));
  int bad = check(whole > 8000000, "a trajectory of 8 MB");
  dseams_test::settledFiles({path});
  bad += check(atoms_of(path, 1) == 501, "the first frame");
  const long long before = dseams_test::bytesRead();
  for (int k = 0; k < 50; ++k) {
    const int index = 1 + (97 + 173 * k) % frames;
    bad += check(seams_lang_path_nframes(path.c_str()) == frames, "the count before a frame");
    bad += check(atoms_of(path, index) == 500 + index, "a frame by number");
  }
  bad += check(before < 0 || dseams_test::bytesRead() - before < whole,
               "fifty frames cost less than the file");
  return bad;
}
#endif

} // namespace

int main() {
  const auto root = dseams_test::freshDir();
  auto write = [&](const char *name, const std::string &body) {
    const auto path = root / name;
    std::ofstream out(path);
    out << body;
    return path.string();
  };
  const auto noBox = write("nobox.gro", "title\n1\nonly\n");
  const auto badGro = write("bad.gro", "title\nabc\n");
  const auto shortGro = write("short.gro", "title\n2\none\n");
  const auto blank = write("blank.xyz", "\n1\ncomment\nO 0 0 0\n");
  const auto half = write("half.xyz", "2\ncomment\nO 0 0 0\n");
  const auto one = write("one.xyz", "1\ncomment\nO 0 0 0\n");
  const auto pdb = write("one.pdb", "ATOM bare\nEND\n");
  int bad = 0;
  bad += check(seams_lang_path_nframes(badGro.c_str()) == -1, "bad gro");
  bad += check(seams_lang_path_nframes(shortGro.c_str()) == -1, "short gro");
  bad += check(seams_lang_path_nframes("missing-file.gro") == -1, "missing gro");
  bad += check(seams_lang_path_nframes(one.c_str()) == 1, "one xyz");
  bad += check(seams_lang_path_nframes(pdb.c_str()) >= 0, "one pdb");
  const int noBoxFrames = seams_lang_path_nframes(noBox.c_str());
  if (noBoxFrames == 1) {
    bad += check(seams_lang_path_nframes(blank.c_str()) == 0, "blank xyz");
    bad += check(seams_lang_path_nframes(half.c_str()) == 1, "half xyz");
  } else {
    bad += check(noBoxFrames == -1, "gro without a box");
    bad += check(seams_lang_path_nframes(blank.c_str()) == 1, "blank xyz");
    bad += check(seams_lang_path_nframes(half.c_str()) == -1, "half xyz");
  }
#ifdef SEAMS_HAS_CHEMFILES
  bad += broken_second_frame(
      write("broken.xyz", "1\n\nO 0 0 0\n1\n\nO one 0 0\n2\n\nO 1 0 0\nO 2 0 0\n"));
  bad += frames_by_number(root / "many.xyz");
#endif
#ifdef SEAMS_HAS_READCON
  const auto con = [](int n, const std::string &atoms) {
    return "seed\n{\"con_spec_version\":2}\n10.0 10.0 10.0\n90.0 90.0 90.0\n0 0\n218 0 1\n1\n" +
           std::to_string(n) + "\n63.546\nCu\nCoordinates of Component 1\n" + atoms;
  };
  bad += broken_second_frame(write("broken.con", con(1, "1.0 2.0 3.0 1 0\n") +
                                                     con(1, "1.0 two 3.0 1 0\n") +
                                                     con(2, "1.0 2.0 3.0 1 0\n4.0 5.0 6.0 1 1\n")));
  // A header that cannot be read hides where the next frame begins.
  const std::string whole = con(1, "1.0 2.0 3.0 1 0\n");
  const auto damaged = write("damaged.con", whole + con(-1, "") + whole);
  bad += check(seams_lang_path_nframes(damaged.c_str()) == -1, "a con that cannot be counted");
  bad += check(
      std::string(seams_lang_last_error()).starts_with("cannot read frame 2 of " + damaged),
      "the message names the damaged frame");
#endif
  bad += chordless_selection();
  bad += skin_list_matches_fresh_list();
  bad += skin_list_hexagon();
  bad += chill_rings_selection();
  bad += order_selection();
  bad += rdf2d_elongated_triclinic();
  bad += rdf2d_without_width(root.string());
  bad += results_without_a_place(one);
  bad += oxygens_by_name(root);
  std::filesystem::remove_all(root);
  return bad == 0 ? 0 : 1;
}
