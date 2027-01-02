// Copyright (c) d-SEAMS developers
// Calls that look at the nearest few partners of each centre take them from a cutoff
// list or from a pass over every partner, and the row of every partner where these
// do not settle the answer.
#include "ice_ic.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <generic.hpp>
#include <image_row.hpp>
#include <near_rows.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <ozaki.hpp>
#include <phase.hpp>
#include <pore.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

struct Frame {
  std::string name;
  Cloud cloud;
};

Cloud empty(double edge) {
  Cloud cloud;
  cloud.box = {edge, edge, edge};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

void add(Cloud &cloud, double x, double y, double z, int type = 1) {
  molSys::Point<double> p;
  p.x = x;
  p.y = y;
  p.z = z;
  p.type = type;
  p.atomID = p.molID = static_cast<int>(cloud.pts.size()) + 1;
  cloud.idIndexMap[p.atomID] = static_cast<int>(cloud.pts.size());
  cloud.pts.push_back(p);
  cloud.nop = static_cast<int>(cloud.pts.size());
}

// `atoms` places without order in the lower `filled` part of the box.
Cloud scattered(int atoms, double edge, double filled, unsigned seed) {
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> part(0.0, 1.0);
  Cloud cloud = empty(edge);
  for (int i = 0; i < atoms; ++i) {
    const double x = part(gen), y = part(gen), z = part(gen);
    add(cloud, x * edge, y * edge, z * filled * edge, i % 5 == 0 ? 2 : 1);
  }
  return cloud;
}

// Ice with noise, a quarter of it of type 2.
Cloud shaken(int atoms) {
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> noise(-0.2, 0.2);
  Cloud cloud = iceIc(atoms);
  for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
    auto &p = cloud.pts[i];
    p.x += noise(gen);
    p.y += noise(gen);
    p.z += noise(gen);
    p.type = i % 4 == 0 ? 2 : 1;
  }
  return cloud;
}

void lean(Cloud &cloud) {
  const double edge = cloud.box[0];
  nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, edge, edge, edge, 0.3 * edge, 0.1 * edge,
                                -0.2 * edge);
}

// Few enough atoms for whole rows, and enough for a cutoff list.
constexpr int kFew = 1000, kMany = 4096;

std::vector<Frame> frames(int atoms) {
  std::vector<Frame> all;
  std::mt19937 gen(12);
  std::uniform_int_distribution<int> cells(-2, 2);

  // Every shell of the lattice has ties.
  all.push_back({"perfect ice", iceIc(atoms)});
  const Cloud warm = shaken(atoms);
  all.push_back({"shaken ice", warm});
  Cloud spread = warm;
  for (auto &p : spread.pts) {
    p.x += cells(gen) * spread.box[0];
    p.y += cells(gen) * spread.box[1];
    p.z += cells(gen) * spread.box[2];
  }
  all.push_back({"ice several cells away", spread});
  Cloud leaning = warm;
  lean(leaning);
  all.push_back({"leaning cell", leaning});
  const double size = std::cbrt(atoms / 2000.0);
  all.push_back({"gas", scattered(atoms, 70.0 * size, 1.0, 3)});
  Cloud slab = scattered(atoms, 48.0 * size, 0.25, 5);
  // Atoms in the vacuum have no near partner.
  add(slab, 5.0 * size, 5.0 * size, 30.0 * size);
  add(slab, 36.0 * size, 14.0 * size, 29.0 * size, 2);
  all.push_back({"slab and two atoms alone", slab});
  return all;
}

std::uint64_t bits(double x) { return std::bit_cast<std::uint64_t>(x); }

// How many answers differ in a bit.
int changed(const std::vector<double> &got, const std::vector<double> &want) {
  if (got.size() != want.size()) return -1;
  int count = 0;
  for (std::size_t i = 0; i < got.size(); ++i) count += bits(got[i]) != bits(want[i]) ? 1 : 0;
  return count;
}

std::vector<int> every(const Cloud &cloud) {
  std::vector<int> all(cloud.pts.size());
  std::iota(all.begin(), all.end(), 0);
  return all;
}

std::vector<int> ofType(const Cloud &cloud, int type) {
  std::vector<int> some;
  for (int i = 0; i < cloud.nop; ++i) {
    if (cloud.pts[static_cast<std::size_t>(i)].type == type) some.push_back(i);
  }
  return some;
}

void onThreads(const std::function<void()> &check) {
#ifdef SEAMS_HAS_OPENMP
  const int saved = omp_get_max_threads();
  for (const int threads : {1, 4}) {
    INFO("threads " << threads);
    omp_set_num_threads(threads);
    check();
  }
  omp_set_num_threads(saved);
#else
  check();
#endif
}

// Whether the near rows come from a cutoff list when one thread does the call.
bool listedAlone(const Cloud &cloud, const std::vector<int> &centres,
                 const std::vector<int> &partners, double reach) {
#ifdef SEAMS_HAS_OPENMP
  const int saved = omp_get_max_threads();
  omp_set_num_threads(1);
  const bool listed = nneigh::NearRows(cloud, centres, partners, reach, 0.0).listed();
  omp_set_num_threads(saved);
  return listed;
#else
  return nneigh::NearRows(cloud, centres, partners, reach, 0.0).listed();
#endif
}

using Order = std::function<std::vector<double>(const Cloud &, const std::vector<int> &,
                                                const std::vector<int> &)>;

// The answers for all centres against those for one centre at a time, for every
// seventh of them.
void sameAsAlone(const Cloud &cloud, const std::vector<int> &centres,
                 const std::vector<int> &partners, const Order &order) {
  constexpr std::size_t step = 7;
  std::vector<double> want;
  for (std::size_t k = 0; k < centres.size(); k += step) {
    const auto one = order(cloud, {centres[k]}, partners);
    REQUIRE(one.size() == 1);
    want.push_back(one[0]);
  }
  onThreads([&] {
    const auto all = order(cloud, centres, partners);
    REQUIRE(all.size() == centres.size());
    std::vector<double> got;
    for (std::size_t k = 0; k < all.size(); k += step) got.push_back(all[k]);
    CHECK(changed(got, want) == 0);
  });
}

// The squared distance of atom i from every site at xyz.
std::vector<double> wholeRow(const gen::ImageRow &images, const Cloud &cloud, int i,
                             const std::vector<double> &xyz) {
  const auto &p = cloud.pts[static_cast<std::size_t>(i)];
  const double at[3] = {p.x, p.y, p.z};
  std::vector<double> row(xyz.size() / 3);
  REQUIRE(images.squared(at, xyz.data(), row.size(), row.data()));
  return row;
}

// The nearest site of one type for each of another, and its contacts.
void sameNearest(const Cloud &cloud, int type, int siteType) {
  INFO("type " << type << " to " << siteType);
  const gen::ImageRow images(cloud);
  const auto sites = ofType(cloud, siteType);
  if (sites.empty()) {
    CHECK(nneigh::nearestUnlike(cloud, type, siteType).empty());
    return;
  }
  const auto xyz = gen::ImageRow::pack(cloud, sites);
  const double cutoff = 4.5;
  std::vector<std::tuple<int, int, double>> pairs;
  std::vector<int> nearest, contacts;
  std::vector<double> distance;
  for (const int i : ofType(cloud, type)) {
    auto row = wholeRow(images, cloud, i, xyz);
    for (std::size_t k = 0; k < row.size(); ++k) {
      if (sites[k] == i) row[k] = std::numeric_limits<double>::infinity();
    }
    const auto best = std::min_element(row.begin(), row.end());
    const int j = sites[static_cast<std::size_t>(best - row.begin())];
    pairs.emplace_back(i, j, std::sqrt(*best));
    nearest.push_back(j);
    distance.push_back(std::sqrt(*best));
    contacts.push_back(static_cast<int>(
        std::count_if(row.begin(), row.end(), [&](double d2) { return d2 <= cutoff * cutoff; })));
  }
  onThreads([&] {
    CHECK(nneigh::nearestUnlike(cloud, type, siteType) == pairs);
    if (type == siteType) return;
    const auto host = pore::hostGuest(cloud, type, siteType, cutoff);
    CHECK(host.nearest == nearest);
    CHECK(changed(host.distance, distance) == 0);
    CHECK(std::equal(host.contacts.begin(), host.contacts.end(), contacts.begin(), contacts.end()));
  });
}

void sameUnlike(const Cloud &cloud) {
  sameNearest(cloud, 2, 1);
  sameNearest(cloud, 1, 2);
}

using Long = long double;
using Vector = std::array<Long, 3>;

// From atom i to the nearest image of atom j, by a search over the cells around the
// one that the fractions round to.
Vector nearestImage(const gen::FracBox &box, const Cloud &cloud, int i, int j) {
  const auto &p = cloud.pts[static_cast<std::size_t>(i)];
  const auto &q = cloud.pts[static_cast<std::size_t>(j)];
  Vector d = {Long(q.x) - p.x, Long(q.y) - p.y, Long(q.z) - p.z};
  const std::array<Vector, 3> edge = {
      {{box.lx, 0, 0}, {box.xy, box.ly, 0}, {box.xz, box.yz, box.lz}}};
  for (int axis = 2; axis >= 0; --axis) {
    const auto a = static_cast<std::size_t>(axis);
    const Long cells = std::round(d[a] / edge[a][a]);
    for (std::size_t c = 0; c < 3; ++c) d[c] -= cells * edge[a][c];
  }
  Vector best = d;
  const auto square = [](const Vector &v) { return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; };
  const int around = box.triclinic ? 2 : 0;
  for (int a = -around; a <= around; ++a) {
    for (int b = -around; b <= around; ++b) {
      for (int c = -around; c <= around; ++c) {
        Vector v = d;
        for (std::size_t x = 0; x < 3; ++x) {
          v[x] += a * edge[0][x] + b * edge[1][x] + c * edge[2][x];
        }
        if (square(v) < square(best)) best = v;
      }
    }
  }
  return best;
}

// Distance and direction of every partner of an atom, the nearest first.
std::vector<std::pair<Long, Vector>> sortedPartners(const Cloud &cloud, int i,
                                                    const std::vector<int> &partners) {
  const gen::FracBox box = gen::makeFracBox(cloud);
  std::vector<std::pair<Long, Vector>> all;
  for (const int j : partners) {
    if (j == i) continue;
    const Vector d = nearestImage(box, cloud, i, j);
    const Long r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    all.push_back({r, {d[0] / r, d[1] / r, d[2] / r}});
  }
  std::sort(all.begin(), all.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
  return all;
}

// The variance of the gaps between the partners within the cutoff and the first past it.
double structureIndex(const std::vector<std::pair<Long, Vector>> &partners, double cutoff) {
  std::size_t inside = 0;
  while (inside < partners.size() && partners[inside].first <= cutoff) ++inside;
  if (inside == 0 || inside == partners.size()) return std::numeric_limits<double>::quiet_NaN();
  const auto n = static_cast<Long>(inside);
  const Long mean = (partners[inside].first - partners[0].first) / n;
  Long sum = 0;
  for (std::size_t k = 0; k < inside; ++k) {
    const Long gap = partners[k + 1].first - partners[k].first - mean;
    sum += gap * gap;
  }
  return static_cast<double>(sum / n);
}

double nearestFour(const std::vector<std::pair<Long, Vector>> &partners) {
  if (partners.size() < 4) return std::numeric_limits<double>::quiet_NaN();
  Long sum = 0;
  for (std::size_t j = 0; j < 3; ++j) {
    for (std::size_t k = j + 1; k < 4; ++k) {
      const Vector &u = partners[j].second, &v = partners[k].second;
      const Long term = u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + 1.0L / 3.0L;
      sum += term * term;
    }
  }
  return static_cast<double>(1.0L - 3.0L / 8.0L * sum);
}

// Both local orders of every atom against their definition, at each step-th atom.
void ordersByDefinition(const Cloud &cloud, double cutoff, int step) {
  const auto all = every(cloud);
  const auto index = topoparam::localStructureIndex(cloud, all, all, cutoff);
  const auto order = topoparam::tetrahedralOrder(
      cloud, all, all, topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  for (int i = 0; i < cloud.nop; i += step) {
    INFO("atom " << i);
    const auto partners = sortedPartners(cloud, i, all);
    const auto at = static_cast<std::size_t>(i);
    const double wantIndex = structureIndex(partners, cutoff);
    CHECK(std::isnan(index[at]) == std::isnan(wantIndex));
    if (!std::isnan(wantIndex)) CHECK_THAT(index[at], Catch::Matchers::WithinAbs(wantIndex, 1e-11));
    CHECK_THAT(order[at], Catch::Matchers::WithinAbs(nearestFour(partners), 1e-11));
  }
}

// What one row lacks or has wrong, compared with the last row of the same centre.
int mistakes(const nneigh::NearRows::Row &row, const nneigh::NearRows::Row &last, int centre) {
  int count = row.sure > 0.0 && !row.last ? 0 : 1;
  std::vector<char> there(last.size(), 0);
  for (std::size_t k = 0; k < row.size(); ++k) {
    const auto number = static_cast<std::size_t>(row.numbers[k]);
    there[number] = 1;
    count += k > 0 && row.numbers[k - 1] >= row.numbers[k] ? 1 : 0;
    count += row.atoms[k] != last.atoms[number] ? 1 : 0;
    count += row.atoms[k] == centre && !std::isinf(row.squares[k]) ? 1 : 0;
    // The same bits below the bound, and nothing nearer above it.
    count += last.squares[number] < row.sure ? bits(row.squares[k]) != bits(last.squares[number])
                                             : !(row.squares[k] >= row.sure);
  }
  for (std::size_t number = 0; number < last.size(); ++number) {
    count += last.squares[number] < row.sure && there[number] == 0 ? 1 : 0;
  }
  return count;
}

} // namespace

TEST_CASE("a near row has every partner below its bound", "[near_rows]") {
  for (const int atoms : {kFew, kMany}) {
    for (const Frame &frame : frames(atoms)) {
      INFO(frame.name << ", " << atoms << " atoms");
      const Cloud &cloud = frame.cloud;
      const gen::ImageRow images(cloud);
      const auto all = every(cloud);
      auto shuffled = all;
      std::shuffle(shuffled.begin(), shuffled.end(), std::mt19937(6));
      for (const auto &partners : {all, shuffled}) {
        const double reach = nneigh::NearRows::reachFor(cloud, partners.size(), 5);
        CHECK(listedAlone(cloud, all, partners, reach) == (atoms == kMany));
        struct Seen {
          std::vector<int> atoms, numbers;
          std::vector<double> squares;
          double sure;
        };
        onThreads([&] {
          const nneigh::NearRows rows(cloud, all, partners, reach, 0.0);
          std::atomic<int> wrong = 0, centres = 0;
          // No row settles the answer of every fifth centre, so it gets all of its rows.
          rows.eachWith<std::vector<Seen>>([&](std::size_t place, const nneigh::NearRows::Row &row,
                                               std::vector<Seen> &before) {
            if (place % 5 != 0) return true;
            const int centre = all[place];
            if (!row.last) {
              before.push_back({{row.atoms.begin(), row.atoms.end()},
                                {row.numbers.begin(), row.numbers.end()},
                                {row.squares.begin(), row.squares.end()},
                                row.sure});
              return false;
            }
            int count = row.size() == partners.size() && !before.empty() ? 0 : 1;
            for (const Seen &seen : before) {
              count += mistakes({seen.atoms, seen.numbers, seen.squares, seen.sure, false}, row,
                                centre);
            }
            const auto &p = cloud.pts[place];
            const double at[3] = {p.x, p.y, p.z};
            for (std::size_t k = 0; k < row.size(); k += 37) {
              const auto &q = cloud.pts[static_cast<std::size_t>(partners[k])];
              const double site[3] = {q.x, q.y, q.z};
              const double want = images.nearest(at, site);
              const bool far = std::abs(row.squares[k] - want) > 1e-12 * want;
              count += row.atoms[k] != centre && far ? 1 : 0;
            }
            before.clear();
            wrong += count;
            ++centres;
            return false;
          });
          CHECK(wrong == 0);
          CHECK(centres == (cloud.nop + 4) / 5);
        });
      }
    }
  }
}

TEST_CASE("the local orders agree with their definition", "[near_rows]") {
  for (const int atoms : {kFew, kMany}) {
    for (const Frame &frame : frames(atoms)) {
      INFO(frame.name << ", " << atoms << " atoms");
      ordersByDefinition(frame.cloud, 3.7, atoms / 40);
    }
  }
}

TEST_CASE("the local orders take the nearest image in a tilted cell", "[near_rows]") {
  // So few atoms that the fourth partner is past half the width of the cell, where the
  // fractional wrap can be longer than the nearest image.
  std::mt19937 gen(21);
  std::uniform_real_distribution<double> part(0.0, 1.0);
  for (const int atoms : {6, 9, 14}) {
    INFO(atoms << " atoms");
    Cloud cloud = empty(10.0);
    for (int i = 0; i < atoms; ++i) {
      const double x = part(gen), y = part(gen), z = part(gen);
      add(cloud, 10.0 * x, 10.0 * y, 10.0 * z);
    }
    nneigh::setBoxFromLammpsEdges(cloud, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 4.9, 4.7, -4.8);
    for (const double cutoff : {4.0, 6.0}) ordersByDefinition(cloud, cutoff, 1);
  }
}

TEST_CASE("one centre has the order that it has among all", "[near_rows]") {
  using topoparam::TetrahedralNeighbours;
  const std::vector<std::pair<std::string, Order>> orders = {
      {"LSI at 3.7",
       [](const Cloud &c, const auto &centres, const auto &partners) {
         return topoparam::localStructureIndex(c, centres, partners, 3.7);
       }},
      {"LSI at 5.6",
       [](const Cloud &c, const auto &centres, const auto &partners) {
         return topoparam::localStructureIndex(c, centres, partners, 5.6);
       }},
      {"tetrahedral, nearest four",
       [](const Cloud &c, const auto &centres, const auto &partners) {
         return topoparam::tetrahedralOrder(c, centres, partners,
                                            TetrahedralNeighbours::NearestFour, 0.0);
       }},
      {"tetrahedral within 4.0", [](const Cloud &c, const auto &centres, const auto &partners) {
         return topoparam::tetrahedralOrder(c, centres, partners,
                                            TetrahedralNeighbours::WithinCutoff, 4.0);
       }}};
  for (const Frame &frame : frames(kMany)) {
    const auto all = every(frame.cloud);
    for (const auto &[name, order] : orders) {
      INFO(frame.name << ", " << name);
      sameAsAlone(frame.cloud, all, all, order);
    }
  }
}

TEST_CASE("selections keep their order and their repeats in the local orders", "[near_rows]") {
  const Cloud cloud = frames(kMany)[1].cloud;
  std::vector<int> centres = every(cloud), partners = centres;
  std::mt19937 gen(4);
  std::shuffle(centres.begin(), centres.end(), gen);
  std::shuffle(partners.begin(), partners.end(), gen);
  centres.resize(3100);
  partners.resize(3500);
  const Order lsi = [](const Cloud &c, const auto &some, const auto &others) {
    return topoparam::localStructureIndex(c, some, others, 3.7);
  };
  const Order tetrahedral = [](const Cloud &c, const auto &some, const auto &others) {
    return topoparam::tetrahedralOrder(c, some, others,
                                       topoparam::TetrahedralNeighbours::NearestFour, 0.0);
  };
  CHECK(listedAlone(cloud, centres, partners, 5.0));
  sameAsAlone(cloud, centres, partners, lsi);
  sameAsAlone(cloud, centres, partners, tetrahedral);
  // A partner that is named twice counts twice.
  partners[10] = partners[500];
  CHECK_FALSE(listedAlone(cloud, centres, partners, 5.0));
  sameAsAlone(cloud, centres, partners, lsi);
  sameAsAlone(cloud, centres, partners, tetrahedral);
}

TEST_CASE("every sum of the tetrahedral order is the same for one centre", "[near_rows]") {
  const Cloud cloud = frames(kFew)[4].cloud;
  const auto mode = seams::product::mode();
  const auto sum = seams::product::reduction();
  using seams::product::Reduction;
  for (const auto reduction : {Reduction::Pairwise, Reduction::Repro}) {
    seams::product::setReduction(reduction);
    // More partners than one reduction takes.
    sameAsAlone(cloud, every(cloud), every(cloud),
                [](const Cloud &c, const auto &centres, const auto &partners) {
                  return topoparam::tetrahedralOrder(
                      c, centres, partners, topoparam::TetrahedralNeighbours::WithinCutoff, 15.0);
                });
  }
  seams::product::setMode(mode);
  seams::product::setReduction(sum);
}

TEST_CASE("two selected atoms at one place are still an error", "[near_rows]") {
  for (const int atoms : {kFew, kMany}) {
    Cloud cloud = frames(atoms)[1].cloud;
    cloud.pts[20] = cloud.pts[900];
    onThreads([&] {
      CHECK_THROWS_AS(topoparam::localStructureIndex(cloud, {}, {}, 3.7), std::invalid_argument);
      CHECK_THROWS_AS(topoparam::tetrahedralOrder(
                          cloud, {}, {}, topoparam::TetrahedralNeighbours::NearestFour, 0.0),
                      std::invalid_argument);
    });
  }
}

TEST_CASE("shell separation, unlike sites and hosts have the bits of whole rows", "[near_rows]") {
  const int atoms = GENERATE(kFew, kMany);
  for (const Frame &frame : frames(atoms)) {
    INFO(frame.name);
    const Cloud &cloud = frame.cloud;
    const gen::ImageRow images(cloud);
    const auto sites = ofType(cloud, 1);
    const auto xyz = gen::ImageRow::pack(cloud, sites);
    // The largest k-th distance of a site and the smallest after it, for each k.
    constexpr std::array<int, 3> ks = {1, 4, 11};
    std::array<double, 3> most = {}, least;
    least.fill(std::numeric_limits<double>::infinity());
    for (std::size_t s = 0; s < sites.size(); ++s) {
      auto row = wholeRow(images, cloud, sites[s], xyz);
      row.erase(row.begin() + static_cast<std::ptrdiff_t>(s));
      std::partial_sort(row.begin(), row.begin() + ks.back() + 1, row.end());
      for (std::size_t n = 0; n < ks.size(); ++n) {
        most[n] = std::max(most[n], std::sqrt(row[static_cast<std::size_t>(ks[n] - 1)]));
        least[n] = std::min(least[n], std::sqrt(row[static_cast<std::size_t>(ks[n])]));
      }
    }
    onThreads([&] {
      for (std::size_t n = 0; n < ks.size(); ++n) {
        INFO("k " << ks[n]);
        const auto [kth, next] = nneigh::shellSeparation(cloud, ks[n], 1);
        CHECK(bits(kth) == bits(most[n]));
        CHECK(bits(next) == bits(least[n]));
      }
    });
    sameUnlike(cloud);
    sameNearest(cloud, 1, 1);
    // A handful of centres, and one.
    Cloud some = cloud;
    for (int i = 0; i < 9; ++i) some.pts[static_cast<std::size_t>(97 * i)].type = 3;
    some.pts[11].type = 4;
    sameNearest(some, 3, 1);
    sameNearest(some, 1, 3);
    sameNearest(some, 4, 1);
    sameNearest(some, 1, 4);
  }
}

TEST_CASE("sites half a box apart have the bits of whole rows", "[near_rows]") {
  // Each site has equally near ones on both sides, and the atoms are stored some cells
  // away, so that rounding decides between them.
  std::mt19937 gen(8);
  std::uniform_int_distribution<int> cells(-250, 250);
  std::uniform_real_distribution<double> edge(6.0, 11.0);
  for (int frame = 0; frame < 60; ++frame) {
    INFO("frame " << frame);
    const double box = edge(gen), low = edge(gen) - 8.0;
    Cloud cloud = empty(box);
    cloud.boxLow = {low, low, low};
    for (int i = 0; i < 8; ++i) {
      const double x = 0.5 * (i % 2) + cells(gen), y = 0.5 * (i / 2 % 2) + cells(gen);
      const double z = 0.5 * (i / 4) + cells(gen);
      add(cloud, low + box * x, low + box * y, low + box * z, i % 3 == 0 ? 2 : 1);
    }
    sameUnlike(cloud);
    sameNearest(cloud, 1, 1);
  }
}

TEST_CASE("unlike sites and hosts of a large frame have the bits of whole rows", "[near_rows]") {
  Cloud cloud = shaken(8000);
  for (std::size_t i = 0; i < cloud.pts.size(); i += 2) cloud.pts[i].type = 2;
  for (std::size_t i = 1; i < cloud.pts.size(); i += 2) cloud.pts[i].type = 1;
  for (const bool leans : {false, true}) {
    INFO("leaning " << leans);
    if (leans) lean(cloud);
    const auto sites = ofType(cloud, 1), others = ofType(cloud, 2);
    const double reach = nneigh::NearRows::reachFor(cloud, sites.size(), 1);
    CHECK(listedAlone(cloud, others, sites, reach));
    sameUnlike(cloud);
  }
}

TEST_CASE("the local density counts the atoms of a cutoff list", "[near_rows]") {
  const int atoms = GENERATE(216, kMany);
  for (const Frame &frame : frames(atoms)) {
    if (frame.name == "perfect ice") continue; // A shell can lie on the cutoff.
    INFO(frame.name);
    const double cutoff = 6.0;
    const double volume = (4.0 / 3.0) * 3.14159265358979323846 * cutoff * cutoff * cutoff;
    const gen::ImageRow images(frame.cloud);
    const auto all = every(frame.cloud);
    const auto xyz = gen::ImageRow::pack(frame.cloud);
    std::vector<double> want;
    for (const int i : all) {
      const auto row = wholeRow(images, frame.cloud, i, xyz);
      const auto inside = std::count_if(row.begin(), row.end(),
                                        [&](double d2) { return d2 < cutoff * cutoff; });
      want.push_back(static_cast<double>(inside - 1) / volume);
    }
    onThreads([&] { CHECK(changed(phase::localDensity(frame.cloud, cutoff), want) == 0); });
  }
}

TEST_CASE("a shell on the cutoff counts as in the cutoff lists", "[near_rows]") {
  // The second shell of the lattice. A small frame measures whole rows first.
  for (const int atoms : {216, 1728}) {
    INFO(atoms << " atoms");
    const Cloud cloud = iceIc(atoms);
    const double cells = std::round(std::cbrt(atoms / 8.0));
    const double cutoff = cloud.box[0] / cells / std::sqrt(2.0);
    std::vector<int> offsets, cols;
    REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols));
    const double volume = (4.0 / 3.0) * 3.14159265358979323846 * cutoff * cutoff * cutoff;
    std::vector<double> want;
    for (std::size_t i = 0; i < cloud.pts.size(); ++i) {
      want.push_back(static_cast<double>(offsets[i + 1] - offsets[i]) / volume);
    }
    onThreads([&] { CHECK(changed(phase::localDensity(cloud, cutoff), want) == 0); });
  }
}
