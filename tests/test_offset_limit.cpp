// Copyright (c) d-SEAMS developers
// Cutoff lists at the number of pairs that a 32-bit offset counts.

#include <catch2/catch_test_macros.hpp>

#include <cutoff_rows.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>

#include <algorithm>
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

// All pairs of so many atoms, both ways round.
constexpr double allOf(double atoms) { return atoms * (atoms - 1.0); }

double estimate(const Cloud &cloud, double rcutoff,
                const std::vector<int> &mask = {}, bool half = false) {
  return seams::rows::pairEstimate(cloud, gen::makeFracBox(cloud), rcutoff,
                                   mask, half);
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

TEST_CASE("the estimate of the pairs is not far below their number",
          "[neighbours]") {
  constexpr int atoms = 80000;
  constexpr double inf = std::numeric_limits<double>::infinity();
  const std::vector<double> cutoffs{1e-300, 0.5, 3.0, 8.0, 14.0, 35.0, 60.0};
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
        for (const auto &mask : {std::vector<int>{}, some}) {
          const auto pairs = pairsWithin(cutoffs, cloud, places, mask);
          for (std::size_t k = 0; k < cutoffs.size(); ++k) {
            INFO("lean " << lean << " share " << share << " places " << many
                         << " mask " << !mask.empty() << " cutoff "
                         << cutoffs[k]);
            const double full = estimate(cloud, cutoffs[k], mask);
            const double half = estimate(cloud, cutoffs[k], mask, true);
            CHECK(full >= 0.9 * pairs[k]);
            CHECK(half >= 0.45 * pairs[k]);
            if (many == 1) {
              CHECK(full == pairs[k]);
              CHECK(half == 0.5 * pairs[k]);
            }
          }
        }
      }
    }
  }
}

TEST_CASE("the estimate takes atoms many periods away where they lie",
          "[neighbours]") {
  // One place, and three of its images so far out that a share of the edge
  // loses its last digits. All the atoms are neighbours of each other. Only one
  // edge has room for several cells.
  constexpr int atoms = 48000;
  constexpr double edge = 100.0;
  std::vector<Place> places;
  for (const double periods : {0.0, 0x1p49, 0x1p50, 0x1p51}) {
    places.push_back({32.0 + edge * periods, 1.0, 2.0});
  }
  Cloud cloud = cloudOf({edge, 0.0}, places, atoms);
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, edge, 3.0, 3.0,
                                        0.0, 0.0, 0.0));
  const gen::FracBox box = gen::makeFracBox(cloud);
  for (int i = 1; i < 4; ++i) {
    REQUIRE(gen::periodicDistSq(box, cloud, 0, i) == 0.0);
  }
  CHECK(estimate(cloud, 3.5) == allOf(atoms));
}

TEST_CASE("the estimate finds neighbours that stand together in a file",
          "[neighbours]") {
  // Programs write their atoms cell by cell. Here a hundred at one place come
  // one after the other, so atoms at equal steps of 500 share no place.
  constexpr int atoms = 100000;
  constexpr int together = 100;
  for (const double lean : {0.0, 0.4}) {
    INFO("lean " << lean);
    const Cell cell{100.0, lean};
    std::vector<Place> places;
    for (int i = 0; i < atoms; ++i) {
      const int site = i / together;
      places.push_back(cell.at((site / 100 + 0.5) / 10.0,
                               (site / 10 % 10 + 0.5) / 10.0,
                               (site % 10 + 0.5) / 10.0));
    }
    const double most = estimate(cloudOf(cell, places, atoms), 3.5);
    CHECK(most >= atoms * (together - 1.0));
    CHECK(most < 0.1 * allOf(atoms));
  }
}

TEST_CASE("the estimate counts each atom of the list once", "[neighbours]") {
  // Sites with a cell of its own for each. Every second atom may lie at one
  // place instead.
  constexpr int side = 48;
  const auto frame = [](const Cell &cell, int atoms, bool crowd) {
    std::vector<Place> places;
    for (int i = 0; i < atoms; ++i) {
      const int site = crowd && i % 2 == 1 ? 0 : i;
      places.push_back(cell.at((site / (side * side) + 0.5) / side,
                               (site / side % side + 0.5) / side,
                               (site % side + 0.5) / side));
    }
    return cloudOf(cell, places, atoms);
  };
  for (const double lean : {0.0, 0.4}) {
    INFO("lean " << lean);
    const Cell cell{100.0, lean};
    // The sample of so many atoms draws one of them twice.
    CHECK(estimate(frame(cell, 56000, false), 1.0) == 0.0);

    constexpr int atoms = 100000;
    const Cloud cloud = frame(cell, atoms, true);
    std::vector<int> crowd(atoms);
    std::vector<int> others(atoms);
    for (std::size_t i = 0; i < crowd.size(); ++i) {
      crowd[i] = i % 2 == 1 ? 1 : 0;
      others[i] = 1 - crowd[i];
    }
    CHECK(estimate(cloud, 1.0, crowd) == allOf(atoms / 2));
    CHECK(estimate(cloud, 1.0, others) == 0.0);
  }
}

TEST_CASE("evenly spread atoms have several times fewer pairs than estimated",
          "[neighbours]") {
  constexpr int atoms = 200000;
  constexpr double edge = 100.0;
  constexpr double pi = 3.14159265358979323846;
  std::mt19937_64 source(13);
  for (const double lean : {0.0, 0.4}) {
    const Cell cell{edge, lean};
    std::vector<Place> places;
    for (int i = 0; i < atoms; ++i) {
      places.push_back(cell.anywhere(source));
    }
    const Cloud cloud = cloudOf(cell, places, atoms);
    // The estimates go from a third of the number that a 32-bit offset counts
    // to nearly twenty times as many.
    for (const double rcutoff : {9.0, 12.4, 16.0, 30.0}) {
      INFO("lean " << lean << " cutoff " << rcutoff);
      const double pairs =
          4.0 / 3.0 * pi * std::pow(rcutoff / edge, 3) * allOf(atoms);
      const double times = estimate(cloud, rcutoff) / pairs;
      CHECK(times > 4.0);
      CHECK(times < 14.0);
    }
  }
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
  // Two dozen of the cells that the estimate counts in hold all the atoms, so
  // they seem to have more pairs than a 32-bit offset counts. Their places lie
  // in the corners of these cells, farther apart than the cutoff. The
  // neighbours of an atom are the others at its place.
  constexpr int atoms = 48000;
  constexpr double rcutoff = 3.0;
  for (const double lean : {0.0, 0.4}) {
    INFO("lean " << lean);
    const Cell cell{100.0, lean};
    const gen::FracBox box =
        gen::makeFracBox(cloudOf(cell, {{0.0, 0.0, 0.0}}, 1));
    const double across[3] = {std::floor(box.wx / (1.001 * rcutoff)),
                              std::floor(box.wy / (1.001 * rcutoff)),
                              std::floor(box.wz / (1.001 * rcutoff))};
    std::vector<Place> places;
    for (int k = 0; k < 24; ++k) {
      const int full[3] = {8 * (k / 9) + 1, 8 * (k / 3 % 3) + 1,
                           8 * (k % 3) + 1};
      for (int corner = 0; corner < 8; ++corner) {
        const auto share = [&](int d) {
          return (full[d] + ((corner >> d & 1) != 0 ? 0.999 : 0.001)) /
                 across[d];
        };
        places.push_back(cell.at(share(0), share(1), share(2)));
      }
    }
    const auto apart = static_cast<int>(places.size());
    constexpr int together = atoms / 192;
    REQUIRE(apart * together == atoms);
    const Cloud cloud = cloudOf(cell, places, atoms);
    REQUIRE(pairsWithin({rcutoff}, cloud, places, {})[0] ==
            atoms * (together - 1.0));
    REQUIRE(searched(cloud, rcutoff).outcome == Outcome::Unfinished);

    // One list for each cell, the leaning one by a call whose rows begin with
    // the atom itself.
    int other = 0;
    const auto check = [&](int atom, const int *row, std::size_t size) {
      std::vector<int> want;
      if (lean != 0.0) {
        want.push_back(atom);
      }
      for (int j = atom % apart; j < atoms; j += apart) {
        if (j != atom) {
          want.push_back(j);
        }
      }
      other += std::equal(want.begin(), want.end(), row, row + size) ? 0 : 1;
    };
    if (lean == 0.0) {
      std::vector<int> offsets;
      std::vector<int> cols;
      REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, rcutoff, offsets, cols));
      for (int i = 0; i < atoms; ++i) {
        const auto k = static_cast<std::size_t>(i);
        check(i, cols.data() + offsets[k],
              static_cast<std::size_t>(offsets[k + 1] - offsets[k]));
      }
    } else {
      const auto rows = nneigh::getNewNeighbourListByIndex(cloud, rcutoff);
      REQUIRE(rows.size() == static_cast<std::size_t>(atoms));
      for (int i = 0; i < atoms; ++i) {
        const auto &row = rows[static_cast<std::size_t>(i)];
        check(i, row.data(), row.size());
      }
    }
    CHECK(other == 0);
  }
}
