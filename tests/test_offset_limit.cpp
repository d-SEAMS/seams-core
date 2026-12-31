// Copyright (c) d-SEAMS developers
// Cutoff lists at the number of pairs that a 32-bit offset counts.

#include <catch2/catch_test_macros.hpp>

#include <cutoff_rows.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>

#include <sys/resource.h>

namespace {

using seams::rows::Cloud;
using seams::rows::Outcome;

double draw(std::mt19937_64 &source) {
  return static_cast<double>(source() >> 11) * 0x1p-53;
}

struct Place {
  double x;
  double y;
  double z;
};

// A cube, or with a lean the cell whose tilts are this share of the edge.
struct Cell {
  double edge;
  double lean;

  // The point with these shares of the edges.
  Place at(double a, double b, double c) const {
    const double tilt = lean * edge;
    return {edge * a + tilt * b - tilt * c, edge * b + tilt * c, edge * c};
  }

  // A point in the box that has this share of every edge.
  Place anywhere(std::mt19937_64 &source, double share = 1.0) const {
    const double a = share * draw(source);
    const double b = share * draw(source);
    const double c = share * draw(source);
    return at(a, b, c);
  }
};

// The atoms take the places in turns.
Cloud cloudOf(const Cell &cell, const std::vector<Place> &places, int atoms) {
  Cloud cloud;
  const double tilt = cell.lean * cell.edge;
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, cell.edge,
                                        cell.edge, cell.edge, tilt, -tilt,
                                        tilt));
  cloud.nop = atoms;
  cloud.pts.resize(static_cast<std::size_t>(atoms));
  for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
    const Place &place = places[i % places.size()];
    auto &point = cloud.pts[i];
    point.type = 1;
    point.atomID = static_cast<int>(i) + 1;
    point.molID = point.atomID;
    point.x = place.x;
    point.y = place.y;
    point.z = place.z;
  }
  return cloud;
}

// The pairs of the atoms that the mask keeps, both ways round, for each cutoff.
// They are counted place by place, so that none has to be stored.
std::vector<double> pairsWithin(const std::vector<double> &cutoffs,
                                const Cloud &cloud,
                                const std::vector<Place> &places,
                                const std::vector<int> &mask) {
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::vector<double> atoms(places.size());
  for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
    atoms[i % places.size()] += mask.empty() || mask[i] != 0 ? 1.0 : 0.0;
  }
  std::vector<double> pairs(cutoffs.size());
  for (std::size_t a = 0; a < places.size(); ++a) {
    for (std::size_t b = 0; b < places.size(); ++b) {
      const double sum = places[a].x + places[a].y + places[a].z + places[b].x +
                         places[b].y + places[b].z;
      if (!std::isfinite(sum)) {
        continue;
      }
      const double apart = std::sqrt(gen::periodicDistSq(
          box, cloud, static_cast<int>(a), static_cast<int>(b)));
      const double both = atoms[a] * (atoms[b] - (a == b ? 1.0 : 0.0));
      for (std::size_t k = 0; k < cutoffs.size(); ++k) {
        pairs[k] += apart < cutoffs[k] ? both : 0.0;
      }
    }
  }
  return pairs;
}

struct Csr {
  Outcome outcome = Outcome::Unfinished;
  std::vector<int> offsets;
  std::vector<int> cols;
};

Csr walked(const Cloud &cloud, double rcutoff, bool half = false,
           int most = std::numeric_limits<int>::max()) {
  Csr out;
  out.outcome = seams::rows::walked(cloud, nullptr, rcutoff, out.offsets,
                                    out.cols, half, false, true, most);
  return out;
}

Csr searched(const Cloud &cloud, double rcutoff, bool half = false) {
  Csr out;
  out.outcome = seams::rows::searched(cloud, nullptr, rcutoff, out.offsets,
                                      out.cols, half);
  return out;
}

// The most memory that the process has held, in bytes.
double peakMemory() {
  rusage use{};
  REQUIRE(getrusage(RUSAGE_SELF, &use) == 0);
#if defined(__APPLE__)
  constexpr double unit = 1.0;
#else
  constexpr double unit = 1024.0;
#endif
  return unit * static_cast<double>(use.ru_maxrss);
}

} // namespace

TEST_CASE("a complete cutoff list past 32-bit offsets is refused",
          "[neighbours]") {
  // n*(n-1) is past INT_MAX. The cutoff is past the longest minimum image
  // of a 10 A cube, so every pair would be stored.
  const Cloud cloud = cloudOf({10.0, 0.0}, {{0.0, 0.0, 0.0}}, 46342);
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE_FALSE(
      nneigh::orthoFullCsr(cloud, nullptr, 20.0, offsets, cols, false));
  CHECK(walked(cloud, 20.0).outcome == Outcome::Refused);
  CHECK(searched(cloud, 20.0).outcome == Outcome::Unfinished);
  CHECK_THROWS_AS(nneigh::getNewNeighbourListByIndex(cloud, 20.0),
                  linkcell::Error);
}

TEST_CASE("a walk refuses more pairs than it may list", "[neighbours]") {
  std::mt19937_64 source(7);
  for (const double lean : {0.0, 0.4}) {
    const Cell cell{12.0, lean};
    std::vector<Place> places;
    for (int i = 0; i < 150; ++i) {
      places.push_back(cell.anywhere(source));
    }
    const Cloud cloud = cloudOf(cell, places, 150);
    // Four cells along an edge, two with rows that do not fit one walk, one
    // cell, and every pair.
    for (const double rcutoff : {2.4, 4.9, 7.0, 40.0}) {
      for (const bool half : {false, true}) {
        INFO("lean " << lean << " cutoff " << rcutoff << " half " << half);
        const Csr all = walked(cloud, rcutoff, half);
        REQUIRE(all.outcome == Outcome::Listed);
        const int pairs = all.offsets.back();
        REQUIRE(pairs > 0);
        CHECK(walked(cloud, rcutoff, half, pairs - 1).outcome ==
              Outcome::Refused);
        const Csr full = walked(cloud, rcutoff, half, pairs);
        CHECK(full.outcome == Outcome::Listed);
        CHECK((full.offsets == all.offsets && full.cols == all.cols));
      }
    }
  }
}

TEST_CASE("the atoms in a coarse grid bound the pairs of a cutoff list",
          "[neighbours]") {
  constexpr int atoms = 80000;
  constexpr double inf = std::numeric_limits<double>::infinity();
  const std::vector<double> cutoffs{1e-300, 0.5, 3.0, 8.0, 14.0, 60.0};
  std::vector<int> some(atoms, 1);
  for (std::size_t i = 0; i < some.size(); i += 7) {
    some[i] = 0;
  }
  std::mt19937_64 source(11);
  for (const double lean : {0.0, 0.4}) {
    const Cell cell{100.0, lean};
    // All over the cell, or together in a corner of it.
    for (const double share : {1.0, 0.05}) {
      for (const int many : {1, 2, 9, 120}) {
        std::vector<Place> places;
        for (int k = 0; k < many; ++k) {
          Place place = cell.anywhere(source, share);
          // Some places lie outside the cell, and one very far out.
          const double out = k == 8 ? 0x1p40 : (k % 5 == 3 ? -3.0 : 0.0);
          const Place away = cell.at(out, out, -out);
          place.x += away.x;
          place.y += away.y;
          place.z += away.z;
          if (k == 50) {
            place.x = inf;
          }
          if (k == 51) {
            place.z = -inf;
          }
          places.push_back(place);
        }
        const Cloud cloud = cloudOf(cell, places, atoms);
        const gen::FracBox box = gen::makeFracBox(cloud);
        for (const auto &mask : {std::vector<int>{}, some}) {
          const auto pairs = pairsWithin(cutoffs, cloud, places, mask);
          for (std::size_t k = 0; k < cutoffs.size(); ++k) {
            INFO("lean " << lean << " share " << share << " places " << many
                         << " mask " << !mask.empty() << " cutoff "
                         << cutoffs[k]);
            const auto most = [&](bool half) {
              return seams::rows::mostPairs(cloud, box, cutoffs[k], mask, half);
            };
            CHECK(most(false) >= pairs[k]);
            CHECK(most(true) >= 0.5 * pairs[k]);
          }
        }
      }
    }
  }
}

TEST_CASE("the bound counts atoms many periods away where they lie",
          "[neighbours]") {
  // One place, and three of its images so far out that a share of the edge
  // loses its last digits. All the atoms are neighbours of each other. Only one
  // edge has room for several cells.
  constexpr int atoms = 48000;
  constexpr double edge = 100.0;
  std::vector<Place> places;
  for (const double periods : {0.0, 0x1p50, 0x1p51, 0x1p52}) {
    places.push_back({64.0 + edge * periods, 1.0, 2.0});
  }
  Cloud cloud = cloudOf({edge, 0.0}, places, atoms);
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, edge, 3.0, 3.0,
                                        0.0, 0.0, 0.0));
  const gen::FracBox box = gen::makeFracBox(cloud);
  for (int i = 1; i < 4; ++i) {
    REQUIRE(gen::periodicDistSq(box, cloud, 0, i) == 0.0);
  }
  CHECK(seams::rows::mostPairs(cloud, box, 3.5, {}, false) >=
        atoms * (atoms - 1.0));
}

TEST_CASE("a large frame of even density stays with linkcell", "[neighbours]") {
  constexpr int atoms = 50000;
  constexpr double rcutoff = 3.5;
  const Cell cell{120.0, 0.0};
  std::mt19937_64 source(13);
  std::vector<Place> places;
  for (int i = 0; i < atoms; ++i) {
    places.push_back(cell.anywhere(source));
  }
  const Cloud cloud = cloudOf(cell, places, atoms);
  const Csr want = walked(cloud, rcutoff);
  REQUIRE(want.outcome == Outcome::Listed);
  const Csr got = searched(cloud, rcutoff);
  CHECK(got.outcome == Outcome::Listed);
  CHECK((got.offsets == want.offsets && got.cols == want.cols));

  const double pairs = want.offsets.back();
  const double most = seams::rows::mostPairs(cloud, gen::makeFracBox(cloud),
                                             rcutoff, {}, false);
  CHECK(most >= pairs);
  CHECK(most < 20.0 * pairs);
}

TEST_CASE("a crowded frame is not handed to linkcell", "[neighbours]") {
  // One place in a large cell, and just more pairs than a 32-bit offset counts.
  // linkcell would keep them all in memory before it adds them up.
  const double before = peakMemory();
  for (const double lean : {0.0, 0.4}) {
    for (const bool half : {false, true}) {
      INFO("lean " << lean << " half " << half);
      const Cloud cloud =
          cloudOf({100.0, lean}, {{1.0, 2.0, 3.0}}, half ? 65537 : 46342);
      CHECK(searched(cloud, 3.5, half).outcome == Outcome::Unfinished);
    }
  }
  CHECK(peakMemory() - before < 0x1p28);
}

TEST_CASE("a crowded frame has the lists of any other", "[neighbours]") {
  // Twenty small clumps. The coarse grid allows their atoms more pairs than a
  // 32-bit offset counts, though each has only a few neighbours.
  constexpr int atoms = 48000;
  constexpr double rcutoff = 0.02;
  std::mt19937_64 source(17);
  for (const double lean : {0.0, 0.4}) {
    INFO("lean " << lean);
    const Cell cell{100.0, lean};
    std::vector<Place> clumps;
    for (int k = 0; k < 20; ++k) {
      clumps.push_back(cell.anywhere(source));
    }
    std::vector<Place> places;
    for (std::size_t i = 0; i < atoms; ++i) {
      const Place &clump = clumps[i % clumps.size()];
      const Place part = cell.anywhere(source, 0.003);
      places.push_back({clump.x + part.x, clump.y + part.y, clump.z + part.z});
    }
    const Cloud cloud = cloudOf(cell, places, atoms);
    REQUIRE(searched(cloud, rcutoff).outcome == Outcome::Unfinished);

    linkcell::PairCsr want;
    nneigh::linkcellCutoffCsr(cloud, rcutoff, false, {true, true, true}, {}, 1,
                              want);
    REQUIRE(want.cols.size() > static_cast<std::size_t>(atoms));
    std::vector<int> offsets;
    std::vector<int> cols;
    REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, rcutoff, offsets, cols));
    CHECK((offsets == want.offsets && cols == want.cols));

    const auto rows = nneigh::getNewNeighbourListByIndex(cloud, rcutoff);
    REQUIRE(rows.size() == static_cast<std::size_t>(atoms));
    int other = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
      std::vector<int> row{static_cast<int>(i)};
      row.insert(row.end(), want.cols.begin() + want.offsets[i],
                 want.cols.begin() + want.offsets[i + 1]);
      other += rows[i] == row ? 0 : 1;
    }
    CHECK(other == 0);
  }
}
