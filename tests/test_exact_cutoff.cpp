// Every cutoff list against one definition: a pair is listed when some image
// of it is strictly closer than the cutoff, measured without rounding from
// the stored coordinates and the cell.

#include <catch2/catch_test_macros.hpp>

#include <cell_walk.hpp>
#include <cutoff_frame.hpp>
#include <cutoff_rows.hpp>
#include <exact_predicate.hpp>
#include <generic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <team_sizes.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numeric>
#include <random>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using seams::exact::CellWalk;
using seams::exact::Cloud;
using seams::exact::CutoffTest;
using seams::exact::Expansion;
using seams::exact::Lattice;
using seams::exact::ProductAccumulator;
using seams::rows::Outcome;

using Vec = std::array<double, 3>;
using Axes = std::array<bool, 3>;
using Rows = std::vector<std::vector<int>>;

constexpr Axes kPeriodic{true, true, true};
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kMax = std::numeric_limits<double>::max();
constexpr double kTiny = std::numeric_limits<double>::denorm_min();

double up(double x) { return std::nextafter(x, kInf); }
double down(double x) { return std::nextafter(x, -kInf); }

int signOf(double x) { return (x > 0.0 ? 1 : 0) - (x < 0.0 ? 1 : 0); }

struct Cell {
  Vec edge;
  Vec tilt{}; // xy, xz, yz
};

// r + n[0] a + n[1] b + n[2] c for the lattice vectors of the cell.
Vec moved(const Cell &cell, const Vec &r, const Vec &n) {
  return {r[0] + n[0] * cell.edge[0] + n[1] * cell.tilt[0] + n[2] * cell.tilt[1],
          r[1] + n[1] * cell.edge[1] + n[2] * cell.tilt[2], r[2] + n[2] * cell.edge[2]};
}

// The atom ID is not the index, so a list that mixes them up fails.
int idOf(int index) { return 2 * index + 5; }

Cloud cloudOf(const Cell &cell, const std::vector<Vec> &points, const Vec &origin = {}) {
  Cloud cloud;
  REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, origin[0], origin[1], origin[2], cell.edge[0],
                                        cell.edge[1], cell.edge[2], cell.tilt[0], cell.tilt[1],
                                        cell.tilt[2]));
  const gen::FracBox kept = gen::makeFracBox(cloud);
  REQUIRE(Vec{kept.lx, kept.ly, kept.lz} == cell.edge);
  REQUIRE(Vec{kept.xy, kept.xz, kept.yz} == cell.tilt);
  REQUIRE(Vec{kept.ox, kept.oy, kept.oz} == origin);
  cloud.currentFrame = 1;
  cloud.nop = static_cast<int>(points.size());
  for (int i = 0; i < cloud.nop; ++i) {
    const Vec &r = points[static_cast<std::size_t>(i)];
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = idOf(i);
    p.molID = idOf(i);
    p.x = r[0];
    p.y = r[1];
    p.z = r[2];
    cloud.pts.push_back(p);
    cloud.idIndexMap[p.atomID] = i;
  }
  return cloud;
}

// Sign of |p - q - n H|^2 - rc^2. Each component is a sum of doubles and of
// integer multiples of doubles. fma splits those multiples without rounding,
// and the accumulator takes every product of two parts.
int imageSign(const Lattice &h, const Vec &p, const Vec &q, const Vec &n, double rc) {
  ProductAccumulator sum;
  const auto square = [&sum](std::initializer_list<std::array<double, 2>> terms) {
    std::vector<double> part;
    for (const auto &term : terms) {
      const double product = term[0] * term[1];
      part.push_back(product);
      part.push_back(std::fma(term[0], term[1], -product));
    }
    for (const double u : part) {
      for (const double v : part) {
        sum.add(u, v);
      }
    }
  };
  square({{1.0, p[0]}, {-1.0, q[0]}, {-n[0], h.lx}, {-n[1], h.xy}, {-n[2], h.xz}});
  square({{1.0, p[1]}, {-1.0, q[1]}, {-n[1], h.ly}, {-n[2], h.yz}});
  square({{1.0, p[2]}, {-1.0, q[2]}, {-n[2], h.lz}});
  sum.add(-rc, rc);
  return sum.sign();
}

bool allFinite(const Vec &r) {
  return std::isfinite(r[0]) && std::isfinite(r[1]) && std::isfinite(r[2]);
}

// The definition, by trying every image in reach. Doubles measure an image to
// better than 1e-9 here, so only the images within a relative 1e-6 of the
// cutoff need the exact sign.
bool exactInside(const Lattice &h, const Vec &p, const Vec &q, double rc) {
  if (!allFinite(p) || !allFinite(q)) {
    return false;
  }
  const double reach = rc * (1.0 + 1e-6);
  const double core = rc * (1.0 - 1e-6);
  const auto images = [reach](double d, double edge) -> std::array<double, 2> {
    if (edge == 0.0) {
      return {0.0, 0.0}; // an open axis
    }
    return {std::ceil((d - reach) / edge), std::floor((d + reach) / edge)};
  };
  const double dz = p[2] - q[2];
  const auto alongC = images(dz, h.lz);
  for (double c = alongC[0]; c <= alongC[1]; c += 1.0) {
    const double dy = p[1] - q[1] - c * h.yz;
    const auto alongB = images(dy, h.ly);
    for (double b = alongB[0]; b <= alongB[1]; b += 1.0) {
      const double dx = p[0] - q[0] - c * h.xz - b * h.xy;
      const auto alongA = images(dx, h.lx);
      for (double a = alongA[0]; a <= alongA[1]; a += 1.0) {
        const double x = dx - a * h.lx;
        const double y = dy - b * h.ly;
        const double z = dz - c * h.lz;
        const double d2 = x * x + y * y + z * z;
        if (d2 < core * core ||
            (d2 < reach * reach && imageSign(h, p, q, {a, b, c}, rc) < 0)) {
          return true;
        }
      }
    }
  }
  return false;
}

Vec pointOf(const Cloud &cloud, std::size_t i) {
  return {cloud.pts[i].x, cloud.pts[i].y, cloud.pts[i].z};
}

// Ascending rows of cloud indices, without the point itself.
Rows exactRows(const Cloud &cloud, double rc, const Axes &periodic = kPeriodic) {
  Lattice h = seams::exact::latticeOf(gen::makeFracBox(cloud));
  if (!periodic[0]) {
    h.lx = 0.0;
  }
  if (!periodic[1]) {
    h.ly = h.xy = 0.0;
  }
  if (!periodic[2]) {
    h.lz = h.xz = h.yz = 0.0;
  }
  Rows rows(cloud.pts.size());
  for (std::size_t i = 0; i < rows.size(); ++i) {
    for (std::size_t j = i + 1; j < rows.size(); ++j) {
      if (exactInside(h, pointOf(cloud, i), pointOf(cloud, j), rc)) {
        rows[i].push_back(static_cast<int>(j));
        rows[j].push_back(static_cast<int>(i));
      }
    }
  }
  return rows;
}

Rows rowsOf(const std::vector<int> &offsets, const std::vector<int> &cols) {
  Rows rows(offsets.empty() ? 0 : offsets.size() - 1);
  for (std::size_t i = 0; i < rows.size(); ++i) {
    rows[i].assign(cols.begin() + offsets[i], cols.begin() + offsets[i + 1]);
  }
  return rows;
}

template <typename Keep> Rows kept(const Rows &rows, Keep &&keep) {
  Rows out(rows.size());
  for (std::size_t i = 0; i < rows.size(); ++i) {
    for (const int j : rows[i]) {
      if (keep(static_cast<int>(i), j)) {
        out[i].push_back(j);
      }
    }
  }
  return out;
}

Rows withSelf(Rows rows) {
  for (std::size_t i = 0; i < rows.size(); ++i) {
    rows[i].insert(rows[i].begin(), static_cast<int>(i));
  }
  return rows;
}

Rows fromIds(Rows rows) {
  for (auto &row : rows) {
    for (int &j : row) {
      j = (j - idOf(0)) / 2;
    }
  }
  return rows;
}

// The first row that differs, or nothing. Lists whole rows would run to
// thousands of numbers.
std::string difference(const Rows &got, const Rows &want) {
  std::ostringstream text;
  if (got.size() != want.size()) {
    text << got.size() << " rows instead of " << want.size();
    return text.str();
  }
  const auto only = [&text](std::vector<int> in, std::vector<int> notIn) {
    std::sort(in.begin(), in.end());
    std::sort(notIn.begin(), notIn.end());
    std::vector<int> out;
    std::set_difference(in.begin(), in.end(), notIn.begin(), notIn.end(),
                        std::back_inserter(out));
    for (const int j : out) {
      text << ' ' << j;
    }
  };
  for (std::size_t i = 0; i < want.size(); ++i) {
    if (got[i] != want[i]) {
      text << "row " << i << ", extra:";
      only(got[i], want[i]);
      text << ", missing:";
      only(want[i], got[i]);
      text << " (neither: the order differs)";
      return text.str();
    }
  }
  return {};
}

// The team widths that the lists are built with.
constexpr std::array<int, 2> kTeams = {1, 4};
constexpr std::span<const int> kOneThread{kTeams.data(), 1};

class Team {
public:
  explicit Team([[maybe_unused]] int threads) {
#ifdef SEAMS_HAS_OPENMP
    omp_set_num_threads(threads);
#endif
  }
  ~Team() {
#ifdef SEAMS_HAS_OPENMP
    omp_set_num_threads(before_);
#endif
  }
  Team(const Team &) = delete;
  Team &operator=(const Team &) = delete;

private:
#ifdef SEAMS_HAS_OPENMP
  int before_ = omp_get_max_threads();
#endif
};

// linkcell's full rows. An atom that mask leaves out is in none.
Rows linkcellRows(const Cloud &cloud, double rc, const Axes &periodic,
                  const std::vector<int> &mask = {}) {
  linkcell::PairCsr csr;
  nneigh::linkcellCutoffCsr(cloud, rc, false, periodic, mask, 1, csr);
  CHECK(csr.dist2.empty());
  return rowsOf(csr.offsets, csr.cols);
}

bool even(int i) { return i % 2 == 0; }

// The pairs i < j, which are those of a half list.
Rows upperOf(const Rows &rows) {
  return kept(rows, [](int i, int j) { return j > i; });
}

// The pairs among the points with an even index.
Rows evensOf(const Rows &rows) {
  return kept(rows, [](int i, int j) { return even(i) && even(j); });
}

// The rows of the atoms in subset, or of all, as a CellWalk reads them. They are
// sorted here, so an atom that it reads twice shows as well.
Rows walkedRows(const Cloud &cloud, const std::vector<int> *subset, double rc) {
  const CellWalk walk(cloud, subset, rc);
  Rows rows(static_cast<std::size_t>(cloud.nop));
  const auto read = [&](int i) {
    auto &row = rows[static_cast<std::size_t>(i)];
    walk.row(i, row);
    std::sort(row.begin(), row.end());
  };
  if (subset != nullptr) {
    std::for_each(subset->begin(), subset->end(), read);
  } else {
    for (int i = 0; i < cloud.nop; ++i) {
      read(i);
    }
  }
  return rows;
}

// Compares with want the rows of orthoFullCsr, those of the two searches that it
// chooses from, and those of CellWalk, which takes no tilted cell. Returns
// whether the search other than the engine's own walk listed the frame.
bool checkSearches(const Cloud &cloud, double rc, const Rows &want) {
  std::vector<int> evens;
  for (int i = 0; i < cloud.nop; i += 2) {
    evens.push_back(i);
  }
  std::vector<int> offsets;
  std::vector<int> cols;
  bool taken = true;
  const auto check = [&](const std::vector<int> *subset, bool half, const Rows &rows) {
    INFO("subset " << (subset != nullptr) << ", half " << half);
    REQUIRE(nneigh::orthoFullCsr(cloud, subset, rc, offsets, cols, half));
    CHECK(difference(rowsOf(offsets, cols), rows) == "");
    const Outcome found = seams::rows::searched(cloud, subset, rc, offsets, cols, half);
    REQUIRE(found != Outcome::Refused);
    if (found == Outcome::Listed) {
      CHECK(difference(rowsOf(offsets, cols), rows) == "");
    } else {
      taken = false;
    }
    for (const bool branchy : {false, true}) {
      INFO("branchy " << branchy);
      REQUIRE(seams::rows::walked(cloud, subset, rc, offsets, cols, half, branchy) ==
              Outcome::Listed);
      CHECK(difference(rowsOf(offsets, cols), rows) == "");
      const Outcome once =
          seams::rows::walked(cloud, subset, rc, offsets, cols, half, branchy, false);
      REQUIRE(once != Outcome::Refused);
      if (once == Outcome::Listed) {
        CHECK(difference(rowsOf(offsets, cols), rows) == "");
      }
    }
  };
  check(nullptr, false, want);
  check(nullptr, true, upperOf(want));
  check(&evens, false, evensOf(want));
  check(&evens, true, upperOf(evensOf(want)));
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, rc, offsets, cols, false, nullptr, nullptr, nullptr,
                               true));
  CHECK(difference(rowsOf(offsets, cols), want) == "");
  if (cloud.box.size() == 3) {
    CHECK(difference(walkedRows(cloud, nullptr, rc), want) == "");
    CHECK(difference(walkedRows(cloud, &evens, rc), evensOf(want)) == "");
  }
  return taken;
}

// Compares CutoffSkin's rows with want. The second update sees the same frame,
// so it filters the list that the first one kept.
void checkSkin(const Cloud &cloud, double rc, const Rows &want) {
  for (const bool upper : {false, true}) {
    INFO("half " << upper);
    nneigh::CutoffSkin skin(rc, 0.25 * rc);
    for (const bool again : {false, true}) {
      REQUIRE(skin.update(cloud, nullptr, upper));
      CHECK(skin.lastReused() == again);
      CHECK(difference(rowsOf(skin.offsets(), skin.cols()), upper ? upperOf(want) : want) == "");
    }
  }
}

// Compares the lists by atom ID and by index with want. Half of them see the odd
// points as another type.
void checkLists(const Cloud &cloud, double rc, const Rows &want) {
  const Rows half = upperOf(want);
  const Rows evenRows = kept(want, [](int i, int) { return even(i); });
  std::vector<char> evenSource;
  Cloud mixed = cloud;
  for (int i = 0; i < cloud.nop; ++i) {
    evenSource.push_back(even(i) ? 1 : 0);
    mixed.pts[static_cast<std::size_t>(i)].type = even(i) ? 1 : 2;
  }
  CHECK(difference(fromIds(nneigh::neighListO(rc, cloud, 1)), withSelf(want)) == "");
  CHECK(difference(fromIds(nneigh::halfNeighList(rc, cloud, 1)), withSelf(half)) == "");
  CHECK(difference(nneigh::getNewNeighbourListByIndex(cloud, rc), withSelf(want)) == "");
  CHECK(difference(fromIds(nneigh::reusedShellList(rc, cloud, nullptr)), withSelf(want)) == "");
  CHECK(difference(fromIds(nneigh::reusedShellList(rc, cloud, &evenSource)),
                   withSelf(evenRows)) == "");
  Rows rows;
  REQUIRE(nneigh::refillNeighListO(rc, cloud, 1, rows));
  CHECK(difference(fromIds(rows), withSelf(want)) == "");
  REQUIRE(nneigh::refillIndexRows(cloud, rc, rows));
  CHECK(difference(rows, withSelf(want)) == "");
  CHECK(difference(fromIds(nneigh::neighListO(rc, mixed, 1)), withSelf(evensOf(want))) == "");
  CHECK(difference(fromIds(nneigh::halfNeighList(rc, mixed, 1)), withSelf(evensOf(half))) == "");
  CHECK(difference(fromIds(nneigh::neighListPair(rc, mixed, 1, 2)),
                   withSelf(kept(want, [](int i, int j) { return even(i) != even(j); }))) == "");
  nneigh::SkinNeighborList skin(rc, 0.25 * rc, 1, nneigh::BondGraph::Cutoff);
  for (const bool again : {false, true}) {
    const Rows bonds = fromIds(skin.update(cloud));
    CHECK(skin.lastRebuilt() == !again);
    CHECK(difference(bonds, withSelf(want)) == "");
  }
}

// Compares the rows of every builder for a periodic cell with want. Returns
// whether cellListRowsThreaded took the cell; it needs three cells an edge.
bool checkEveryBuilder(const Cloud &cloud, double rc, const Rows &want,
                       std::span<const int> teams = kTeams) {
  std::vector<int> all(want.size());
  std::iota(all.begin(), all.end(), 0);
  std::vector<int> evenMask;
  for (const int i : all) {
    evenMask.push_back(even(i) ? 1 : 0);
  }
  bool cellList = false;
  for (const int threads : teams) {
    const Team team(threads);
    INFO("threads " << threads);
    CHECK(checkSearches(cloud, rc, want));

    linkcell::PairCsr csr;
    const auto search = [&](bool upper, const std::vector<int> &mask) {
      nneigh::linkcellCutoffCsr(cloud, rc, upper, kPeriodic, mask, threads, csr);
      return rowsOf(csr.offsets, csr.cols);
    };
    CHECK(difference(search(false, {}), want) == "");
    CHECK(difference(search(true, {}), upperOf(want)) == "");
    CHECK(difference(search(false, evenMask), evensOf(want)) == "");

    Rows rows;
    if (nneigh::cellListRowsThreaded(cloud, all, rc, rows)) {
      cellList = true;
      CHECK(difference(rows, want) == "");
    }

    checkLists(cloud, rc, want);
    checkSkin(cloud, rc, want);
  }
  return cellList;
}

// Points 2k and 2k + 1 lie within a relative 1e-9 of the cutoff. Half of the
// pairs are ties up to the rounding of the stored coordinates, a quarter of
// all along the x axis. Each point sits in a random image up to wander cells
// away, so every way of measuring a pair rounds differently.
std::vector<Vec> pairsAtCutoff(const Cell &cell, double rc, int pairs, double wander,
                               std::mt19937_64 &rng, const Vec &origin = {}) {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::normal_distribution<double> normal;
  const auto anyImage = [&](const Vec &r) {
    Vec n{};
    for (double &v : n) {
      v = std::rint(wander * (2.0 * unit(rng) - 1.0));
    }
    return moved(cell, r, n);
  };
  std::vector<Vec> points;
  for (int k = 0; k < pairs; ++k) {
    const Vec p = moved(cell, origin, {unit(rng), unit(rng), unit(rng)});
    Vec v = {normal(rng), normal(rng), normal(rng)};
    if (k % 4 == 1) {
      v = {1.0, 0.0, 0.0};
    }
    double off = 0.0;
    if (k % 4 > 1) {
      off = std::copysign(std::pow(10.0, -9.0 - 8.0 * unit(rng)), unit(rng) - 0.5);
    }
    const double s = rc * (1.0 + off) / std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    points.push_back(anyImage(p));
    points.push_back(anyImage({p[0] + s * v[0], p[1] + s * v[1], p[2] + s * v[2]}));
  }
  return points;
}

// How many of the pairs 2k, 2k + 1 are neighbours.
int listedPairs(const Rows &rows) {
  int listed = 0;
  for (std::size_t i = 0; i < rows.size(); i += 2) {
    listed += static_cast<int>(
        std::count(rows[i].begin(), rows[i].end(), static_cast<int>(i) + 1));
  }
  return listed;
}

// The answer for two points in either order, from settle() itself and
// through distances that the band leaves open.
bool settled(const Lattice &h, const Vec &p, const Vec &q, double rc) {
  std::array<molSys::Point<double>, 2> pts;
  double peak = 0.0;
  for (std::size_t k = 0; k < 2; ++k) {
    const Vec &r = k == 0 ? p : q;
    pts[k].x = r[0];
    pts[k].y = r[1];
    pts[k].z = r[2];
    peak = std::max({peak, std::fabs(r[0]), std::fabs(r[1]), std::fabs(r[2])});
  }
  const CutoffTest test(rc, h, peak + h.longest(), pts.data());
  const bool answer = test.settle(rc * rc, 0, 1);
  CHECK(test.settle(rc * rc, 1, 0) == answer);
  CHECK(test(rc * rc, 0, 1) == answer);
  CHECK(test(kNaN, 1, 0) == answer);
  return answer;
}

} // namespace

TEST_CASE("a sum of products has the sign of the same integer sum at any scale",
          "[exact_cutoff]") {
  // The exponents of the two factors make the products ordinary, too small
  // for a double, or too large for one.
  constexpr std::array<std::array<int, 2>, 5> kScales = {
      {{0, 0}, {-1000, -1060}, {-1074, 0}, {900, 900}, {960, -1074}}};
  std::mt19937_64 rng(11);
  std::uniform_int_distribution<std::int64_t> number(-(std::int64_t{1} << 24),
                                                     std::int64_t{1} << 24);
  int wrong = 0;
  for (const auto &scale : kScales) {
    for (int trial = 0; trial < 2000; ++trial) {
      std::vector<double> u;
      std::vector<double> v;
      std::int64_t sum = 0;
      const auto put = [&](std::int64_t x, std::int64_t y) {
        u.push_back(std::ldexp(static_cast<double>(x), scale[0]));
        v.push_back(std::ldexp(static_cast<double>(y), scale[1]));
        sum += x * y;
      };
      for (int k = 0; k <= trial % 12; ++k) {
        put(number(rng), number(rng));
      }
      if (trial % 4 != 0) {
        put(trial % 4 - 2 - sum, 1); // the sum becomes -1, 0 or 1
      }
      const int want = (sum > 0 ? 1 : 0) - (sum < 0 ? 1 : 0);
      ProductAccumulator exact;
      for (std::size_t k = 0; k < u.size(); ++k) {
        exact.add(u[k], v[k]);
      }
      wrong += exact.sign() != want ? 1 : 0;
      wrong += seams::exact::exactDotSign(u.data(), v.data(), u.size()) != want ? 1 : 0;
    }
  }
  CHECK(wrong == 0);

  // The smallest product against the largest.
  for (const double last : {-kTiny, 0.0, kTiny}) {
    const std::array<double, 3> u = {kMax, -kMax, last};
    const std::array<double, 3> v = {kMax, kMax, kTiny};
    ProductAccumulator exact;
    for (std::size_t k = 0; k < u.size(); ++k) {
      exact.add(u[k], v[k]);
    }
    CHECK(exact.sign() == signOf(last));
    CHECK(seams::exact::exactDotSign(u.data(), v.data(), u.size()) == signOf(last));
  }
}

TEST_CASE("an expansion holds a sum without rounding", "[exact_cutoff]") {
  std::mt19937_64 rng(12);
  std::uniform_real_distribution<double> mantissa(-1.0, 1.0);
  std::uniform_int_distribution<int> exponent(-300, 300);
  std::uniform_int_distribution<std::int64_t> count(-(std::int64_t{1} << 53),
                                                    std::int64_t{1} << 53);
  int lost = 0;
  int wrong = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    Expansion sum;
    ProductAccumulator exact;
    double previous = 0.0;
    for (int k = 0; k <= trial % 20; ++k) {
      const double x =
          k % 4 == 3 ? -previous : std::ldexp(mantissa(rng), exponent(rng)); // some cancel
      if (k % 3 == 2) {
        const auto n = static_cast<double>(count(rng));
        sum.addProduct(n, x);
        exact.add(n, x);
      } else {
        sum.add(x);
        exact.add(x, 1.0);
      }
      previous = x;
    }
    ProductAccumulator rest = exact;
    for (int k = 0; k < sum.size(); ++k) {
      rest.add(-sum.part(k), 1.0);
    }
    lost += rest.sign() != 0 ? 1 : 0;
    // value() has the right sign and is within 8 unit roundoffs.
    const double value = sum.value();
    wrong += signOf(value) != exact.sign() ? 1 : 0;
    ProductAccumulator above = exact;
    above.add(-value, 1.0);
    ProductAccumulator below = above;
    above.add(-std::fabs(value), 0x1p-50);
    below.add(std::fabs(value), 0x1p-50);
    wrong += above.sign() > 0 || below.sign() < 0 ? 1 : 0;
  }
  CHECK(lost == 0);
  CHECK(wrong == 0);
}

TEST_CASE("coordinates are brought to the box and to zero by whole edges", "[exact_cutoff]") {
  std::mt19937_64 rng(13);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  for (const double L : {13.0, 3.9, 1.0e6, 0.1, 1.0e-300, 1.0e300}) {
    INFO("edge " << L);
    std::vector<double> xs = {0.0,          L,           -L,      up(L),   down(L), up(-L),
                              down(-L),     0.5 * L,     1.5 * L, 2.0 * L, 3.0 * L, -0.5 * L,
                              up(0.5 * L),  down(0.5 * L), -kTiny, kTiny,  1.0,     -1.0};
    for (const double scale : {1.0, 3.0, 1.0e3, 1.0e9, 1.0e17}) {
      for (int k = 0; k < 500; ++k) {
        const double x = scale * unit(rng) * L;
        if (std::isfinite(x)) {
          xs.push_back(x);
        }
      }
    }
    int wrong = 0;
    for (const double x : xs) {
      const double nearest = std::remainder(x, L); // exact
      const double folded = seams::exact::fold(x, L);
      const double error = std::min(std::fabs(folded - nearest), std::fabs(folded - L - nearest));
      wrong += folded >= 0.0 && folded <= L && error <= 0x1p-52 * L ? 0 : 1;
      // The other image is as good at half an edge, or a rounding past it.
      const double centred = seams::exact::nearZero(x, L);
      const bool other = std::fabs(centred - nearest) == L &&
                         std::fabs(centred) <= 0.5 * L * (1.0 + 0x1p-51);
      wrong += centred == nearest || other ? 0 : 1;
    }
    CHECK(wrong == 0);
    for (const double x : {kNaN, kInf, -kInf}) {
      CHECK(std::isnan(seams::exact::fold(x, L)));
      CHECK(std::isnan(seams::exact::nearZero(x, L)));
    }
  }
  // The largest double lies less than an edge outside this one.
  CHECK(seams::exact::fold(kMax, kMax - 0x1p972) == 0x1p972);

  // takeNearer moves a difference by one edge exactly when that is nearer.
  int wrong = 0;
  for (int k = 0; k < 4000; ++k) {
    const double L = 13.0;
    double p = 0.5 * L * unit(rng);
    double q = 0.5 * L * unit(rng);
    if (k % 4 == 0) {
      q = p > 0.0 ? p - 0.5 * L : p + 0.5 * L; // on the border, or a rounding from it
    }
    Expansion e;
    e.add(p);
    e.add(-q);
    seams::exact::takeNearer(e, L);
    ProductAccumulator size; // 2 |e| - L
    ProductAccumulator shift; // e - (p - q)
    const double side = e.value() < 0.0 ? -1.0 : 1.0;
    for (int part = 0; part < e.size(); ++part) {
      size.add(2.0 * side, e.part(part));
      shift.add(e.part(part), 1.0);
    }
    size.add(-L, 1.0);
    shift.add(-p, 1.0);
    shift.add(q, 1.0);
    bool whole = false;
    for (const double n : {-1.0, 0.0, 1.0}) {
      ProductAccumulator rest = shift;
      rest.add(n, L);
      whole = whole || rest.sign() == 0;
    }
    wrong += size.sign() <= 0 && whole ? 0 : 1;
  }
  CHECK(wrong == 0);
}

TEST_CASE("two points are settled by the stored coordinates alone", "[exact_cutoff]") {
  const Lattice open{};
  const Vec zero{};

  // A tie is outside. One unit in the last place decides either way.
  for (const double rc : {1.0, 1.3, 3.5, down(3.5)}) {
    INFO("cutoff " << rc);
    for (const Lattice &h : {open, Lattice{13.0, 13.0, 13.0}, Lattice{13.0, 13.0, 13.0, 1.0, 2.0, 3.0}}) {
      CHECK_FALSE(settled(h, zero, {rc, 0.0, 0.0}, rc));
      CHECK(settled(h, zero, {0.0, down(rc), 0.0}, rc));
      CHECK_FALSE(settled(h, zero, {0.0, 0.0, up(rc)}, rc));
      CHECK(settled(h, zero, {-rc, 0.0, 0.0}, up(rc)));
    }
  }

  // sqrt(2) rounds up, so the diagonal of a unit square is inside its own
  // rounded length. sqrt(3) rounds down, so that of a unit cube is not.
  CHECK(settled(open, zero, {1.0, 1.0, 0.0}, std::sqrt(2.0)));
  CHECK_FALSE(settled(open, zero, {1.0, 1.0, 0.0}, down(std::sqrt(2.0))));
  CHECK_FALSE(settled(open, zero, {1.0, 1.0, 1.0}, std::sqrt(3.0)));
  CHECK(settled(open, zero, {1.0, 1.0, 1.0}, up(std::sqrt(3.0))));

  // The square of the second component is lost beside the first.
  CHECK_FALSE(settled(open, zero, {1.0, 1.0e-200, 0.0}, 1.0));
  CHECK(settled(open, zero, {down(1.0), 1.0e-100, 0.0}, 1.0));

  // Across the face of a long edge.
  const Lattice wide{1.0e6, 1.0e6, 1.0e6};
  CHECK_FALSE(settled(wide, {0.25, 0.0, 0.0}, {1.0e6 - 0.75, 0.0, 0.0}, 1.0));
  CHECK(settled(wide, {0.25, 0.0, 0.0}, {up(1.0e6 - 0.75), 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled(wide, {0.25, 0.0, 0.0}, {down(1.0e6 - 0.75), 0.0, 0.0}, 1.0));

  // 66.25 = 0.25 + 5 * 13 + 1 and -89.75 = 0.25 - 7 * 13 + 1.
  const Lattice thirteen{13.0, 13.0, 13.0};
  CHECK_FALSE(settled(thirteen, {0.25, 0.0, 0.0}, {66.25, 0.0, 0.0}, 1.0));
  CHECK(settled(thirteen, {0.25, 0.0, 0.0}, {down(66.25), 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled(thirteen, {0.25, 0.0, 0.0}, {up(66.25), 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled(thirteen, {0.25, 0.0, 0.0}, {-89.75, 0.0, 0.0}, 1.0));
  CHECK(settled(thirteen, {0.25, 0.0, 0.0}, {down(-89.75), 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled(thirteen, {0.25, 0.0, 0.0}, {up(-89.75), 0.0, 0.0}, 1.0));

  // An open axis takes no image.
  CHECK(settled({10.0, 0.0, 0.0}, {9.5, 0.0, 0.0}, {0.25, 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled({0.0, 10.0, 10.0}, {9.5, 0.0, 0.0}, {0.25, 0.0, 0.0}, 1.0));
  CHECK_FALSE(settled(open, {-kMax, 0.0, 0.0}, {kMax, 0.0, 0.0}, kMax));

  // Three, minus two and five lattice vectors of a tilted cell, then
  // (1.5, 2, 0), which is 2.5 long.
  const Lattice tilted{8.0, 8.0, 8.0, 4.0, 2.0, -2.0};
  const Vec image = moved({{8.0, 8.0, 8.0}, {4.0, 2.0, -2.0}}, {1.5, 2.0, 0.0}, {3.0, -2.0, 5.0});
  CHECK_FALSE(settled(tilted, zero, image, 2.5));
  CHECK(settled(tilted, zero, image, up(2.5)));
  CHECK_FALSE(settled(tilted, zero, image, down(2.5)));
  // 2^60 vectors c away, which takes more than one pass to bring back.
  CHECK(settled(tilted, zero, {0x1p61, -0x1p61, 0x1p63}, 1.0e-3));

  // Not a number, or an infinite cutoff.
  for (const Lattice &h : {open, thirteen, tilted}) {
    CHECK_FALSE(settled(h, zero, {kNaN, 0.0, 0.0}, 1.0));
    CHECK_FALSE(settled(h, {0.0, kInf, 0.0}, {0.0, kInf, 0.0}, 1.0));
    CHECK(settled(h, zero, {5.0, 5.0, 5.0}, kInf));
    CHECK_FALSE(settled(h, zero, {5.0, -kInf, 5.0}, kInf));
  }

  // With more than 65536 rows of images in reach of a tilted cell the nearest
  // image as computed decides. Here it is (4.4, -5), which is 6.66 long.
  std::array<molSys::Point<double>, 2> pts{};
  pts[1].x = 5.4;
  pts[1].y = 5.0;
  const Lattice thin{10.0, 10.0, 1.0e-6, 1.0};
  for (const bool in : {false, true}) {
    const double rc = in ? 6.7 : 6.6;
    REQUIRE(CutoffTest(rc, thin, 11.0, pts.data()).decide(0, 1) == -1);
    CHECK(settled(thin, zero, {5.4, 5.0, 0.0}, rc) == in);
  }

  // The distance passed in decides when a point is more than 2^200 edges out.
  pts[1].x = 0x1p1000; // no multiple of 5, so no whole number of edges
  pts[1].y = 0.0;
  const CutoffTest distant(1.0, {10.0, 10.0, 10.0, 1.0}, 0x1p1000, pts.data());
  REQUIRE(distant.decide(0, 1) == -1);
  CHECK(distant.settle(0.5, 0, 1));
  CHECK_FALSE(distant.settle(2.0, 0, 1));
  CHECK_THROWS_AS(distant.stored(0, 1), gen::mic::RangeError);
}

TEST_CASE("the distance of a stored pair is that of its nearest image", "[exact_cutoff]") {
  std::array<molSys::Point<double>, 2> pts{};
  const auto squared = [&pts](const Lattice &h, const Vec &p, const Vec &q, double rc) {
    for (std::size_t k = 0; k < 2; ++k) {
      const Vec &r = k == 0 ? p : q;
      pts[k].x = r[0];
      pts[k].y = r[1];
      pts[k].z = r[2];
    }
    const CutoffTest test(rc, h, h.longest(), pts.data());
    const double d2 = test.distanceSq(0, 1);
    CHECK(test.distanceSq(1, 0) == d2);
    return d2;
  };
  const Vec zero{};
  const Lattice ten{10.0, 10.0, 10.0};
  const Lattice leaning{10.0, 10.0, 10.0, 1.0};
  const Lattice tilted{8.0, 8.0, 8.0, 4.0, 2.0, -2.0};

  // 66.25 = 6 * 11 + 0.25 is a quarter past an edge. 2^60 is 4 short of one.
  CHECK(squared({11.0, 13.0, 13.0}, zero, {66.25, 0.0, 0.0}, 1.0) == 0.0625);
  CHECK(squared(ten, zero, {0x1p60, 0.0, 0.0}, 4.5) == 16.0);
  CHECK(squared(leaning, zero, {0x1p60, 0.0, 0.0}, 4.5) == 16.0);
  CHECK(squared(ten, {4.0, 0.0, 0.0}, {0x1p60, 0.0, 0.0}, 4.5) == 4.0);
  CHECK(squared(leaning, {4.0, 0.0, 0.0}, {0x1p60, 0.0, 0.0}, 4.5) == 4.0);
  // Whole vectors of the cell away from (1.5, 2, 0), and from zero.
  const Vec image = moved({{8.0, 8.0, 8.0}, {4.0, 2.0, -2.0}}, {1.5, 2.0, 0.0}, {3.0, -2.0, 5.0});
  CHECK(squared(tilted, zero, image, 3.0) == 6.25);
  CHECK(squared(tilted, zero, {0x1p61, -0x1p61, 0x1p63}, 1.0) == 0.0);
  // An open axis takes no image.
  CHECK(squared({0.0, 10.0, 10.0}, {9.5, 0.0, 0.0}, {0.25, 0.0, 0.0}, 10.0) == 9.25 * 9.25);

  // A pair that is not inside the cutoff does not look as if it were.
  CHECK(squared(ten, zero, {3.0, 3.0, 3.0}, 1.0) >= 1.0);
  CHECK(squared(tilted, zero, {3.0, 3.0, 3.0}, 1.0) >= 1.0);
  CHECK(squared(tilted, zero, {kNaN, 0.0, 0.0}, 1.0) == kInf);

  // Without an exact answer it is the nearest image as computed, (4.4, -5),
  // or none.
  CHECK(std::fabs(squared({10.0, 10.0, 1.0e-6, 1.0}, zero, {5.4, 5.0, 0.0}, 6.7) - 44.36) < 1e-12);
  CHECK_THROWS_AS(squared(leaning, zero, {0x1p1000, 0.0, 0.0}, 1.0), gen::mic::RangeError);

  // No image is nearer and one is as near, by the definition.
  std::mt19937_64 rng(36);
  std::uniform_real_distribution<double> at(-40.0, 40.0);
  int wrong = 0;
  for (const Lattice &h : {Lattice{9.0, 11.0, 13.0}, tilted, Lattice{6.0, 20.0, 15.0, -2.9, 9.0, -9.5},
                           Lattice{2.0, 30.0, 30.0, 0.9, -0.7, 14.0}}) {
    for (int t = 0; t < 500; ++t) {
      const Vec p = {at(rng), at(rng), at(rng)};
      const Vec q = {at(rng), at(rng), at(rng)};
      const double d = std::sqrt(squared(h, p, q, 30.0));
      const bool right = exactInside(h, p, q, d * (1.0 + 1e-14)) &&
                         !exactInside(h, p, q, d * (1.0 - 1e-14));
      wrong += right ? 0 : 1;
    }
  }
  CHECK(wrong == 0);
}

TEST_CASE("a pair is settled at both ends of the range of a double", "[exact_cutoff]") {
  // Small multiples of the smallest double. The stored pair is outside, and
  // its image along c is one of them inside.
  const auto units = [](double n) { return n * kTiny; };
  const Lattice thin{units(0x1p31), units(0x1p31), units(8794000000999.0), units(0x1p30)};
  const Vec p = {0.0, units(2965300.0), units(4397000001000.0)};
  const double rc = units(4397000000000.0);
  REQUIRE(imageSign(thin, p, {}, {0.0, 0.0, 0.0}, rc) > 0);
  REQUIRE(imageSign(thin, p, {}, {0.0, 0.0, 1.0}, rc) < 0);
  CHECK(settled(thin, p, {}, rc));

  // Four edges apart, where half an edge is not a double.
  const Lattice least{kTiny, kTiny, kTiny};
  CHECK(settled(least, {2.0 * kTiny, 0.0, 0.0}, {-2.0 * kTiny, 0.0, 0.0}, kTiny));

  // Two vectors c reach the image that is inside, but take x past the largest
  // double. That is no answer, not a pair outside.
  std::array<molSys::Point<double>, 2> pts{};
  pts[0].x = kMax;
  const CutoffTest over(0x1p980, {0.0, 0x1p982, 0x1p978, 0.0, 0x1p1023}, kMax, pts.data());
  CHECK(over.decide(0, 1) == -1);
  CHECK(over.decide(1, 0) == -1);
}

TEST_CASE("the band around the cutoff widens with the numbers that enter a distance",
          "[exact_cutoff]") {
  const std::array<molSys::Point<double>, 2> pts{};
  const CutoffTest thin(1.3, {13.0, 13.0, 13.0}, 13.0, pts.data());
  CHECK(thin.lo2() < 1.3 * 1.3);
  CHECK(thin.hi2() > 1.3 * 1.3);
  CHECK(thin.wide() > 1.3);
  CHECK(thin.wide() < 1.3 + 1.0e-11);
  CHECK(thin.reach() == thin.wide());
  const CutoffTest thick(1.3, {13.0, 13.0, 13.0}, 1.3e7, pts.data());
  CHECK(thick.lo2() < thin.lo2());
  CHECK(thick.hi2() > thin.hi2());
  // No safe band: every pair is settled and no cell count is safe.
  for (const double rc : {1.0e-200, 1.0e200, kInf}) {
    const CutoffTest every(rc, {13.0, 13.0, 13.0}, 13.0, pts.data());
    CHECK(every.lo2() == 0.0);
    CHECK(every.hi2() == kInf);
    CHECK(every.wide() == kInf);
    // A search still needs a distance to go out to.
    CHECK(every.reach() >= rc);
    CHECK(every.reach() <= rc * (1.0 + 1.0e-11) + 1.0e-11);
  }
}

TEST_CASE("only a pair past the band needs its nearest image", "[exact_cutoff]") {
  std::array<molSys::Point<double>, 2> pts{};
  pts[1].x = 1.0;
  const Lattice h{13.0, 13.0, 13.0, 1.0, 2.0, 3.0};
  const auto refused = []() -> double { throw std::logic_error("the nearest image was asked for"); };
  const CutoffTest tie(1.0, h, 14.0, pts.data());
  CHECK(tie.nearest(0.5, 0, 1, refused));
  CHECK_FALSE(tie.nearest(1.0, 0, 1, refused));
  CHECK(CutoffTest(up(1.0), h, 14.0, pts.data()).nearest(1.0, 0, 1, refused));
  CHECK(tie.nearest(9.0, 0, 1, [] { return 0.5; }));
  CHECK_FALSE(tie.nearest(9.0, 0, 1, [] { return 4.0; }));
  CHECK_FALSE(tie.nearest(9.0, 0, 1, [] { return 1.0; })); // back in the band
  // The same for a pair without an exact answer, whose nearest image is
  // (4.4, -5).
  pts[1].x = 5.4;
  pts[1].y = 5.0;
  for (const bool in : {false, true}) {
    const double rc = in ? 6.7 : 6.6;
    const CutoffTest thin(rc, {10.0, 10.0, 1.0e-6, 1.0}, 11.0, pts.data());
    REQUIRE(thin.decide(0, 1) == -1);
    CHECK(thin.nearest(rc * rc, 0, 1, refused) == in);
  }
}

TEST_CASE("every list holds the pairs within rounding of the cutoff", "[exact_cutoff]") {
  struct Frame {
    Cell cell;
    double rc;
    double wander;
    bool wide; // three cells of the cutoff along every edge
  };
  const std::vector<Frame> frames = {
      {{{13.0, 11.5, 17.3}}, 1.3, 3.0, true},
      {{{13.0, 11.5, 17.3}}, 1.3, 1.0e5, true},
      {{{13.0, 11.5, 17.3}}, 1.0e-3, 3.0, true},
      {{{13.0, 11.5, 17.3}}, 6.4, 3.0, false},
      {{{1000.0, 8.0, 9.0}}, 1.3, 3.0, true},
      {{{4.1, 5.3, 3.9}}, 1.3, 3.0, false},
      {{{3.2, 3.1, 3.3}}, 1.3, 3.0, false},
      {{{2.9, 2.7, 2.8}}, 1.3, 3.0, false},
      {{{2.4, 2.5, 2.2}}, 1.3, 3.0, false},
      {{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}}, 1.3, 3.0, true},
      {{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}}, 1.3, 1.0e5, true},
      {{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}}, 1.0e-3, 3.0, true},
      {{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}}, 6.4, 3.0, false},
      {{{10.0, 10.0, 10.0}, {9.7, -8.3, 7.1}}, 1.3, 3.0, true},
      // A hundred edges more tilt than the 3.1 above. Opposite faces are 0.11
      // apart and the nearest image is many cells from the wrapped one.
      {{{13.0, 11.5, 17.3}, {1303.1, -2.7, 4.4}}, 1.3, 3.0, false},
      {{{4.1, 5.3, 3.9}, {1.3, -0.7, 1.9}}, 1.3, 3.0, false},
      {{{2.4, 2.5, 2.2}, {1.1, -0.9, 0.8}}, 1.3, 3.0, false},
      // linkcell takes tilts this small for right angles.
      {{{10.0, 10.0, 10.0}, {2.0e-11, -1.0e-11, 5.0e-12}}, 1.3, 3.0, true},
  };
  constexpr int kPairs = 150;
  std::mt19937_64 rng(21);
  for (std::size_t f = 0; f < frames.size(); ++f) {
    const Frame &frame = frames[f];
    INFO("frame " << f);
    const auto points = pairsAtCutoff(frame.cell, frame.rc, kPairs, frame.wander, rng);
    const Rows want = exactRows(cloudOf(frame.cell, points), frame.rc);
    if (frame.wide) {
      const int listed = listedPairs(want);
      CHECK(listed > 0);
      CHECK(listed < kPairs);
    }
    CHECK((checkEveryBuilder(cloudOf(frame.cell, points), frame.rc, want) || !frame.wide));
    // Where the box starts makes no difference.
    checkEveryBuilder(cloudOf(frame.cell, points, {-3.7, 101.3, 0.01}), frame.rc, want, kOneThread);
  }
}

TEST_CASE("a frame has the same rows at any scale", "[exact_cutoff]") {
  // A power of two scales a frame without rounding. The areas of the faces and
  // the volume leave the range of a double where the lengths are well in it.
  const double rc = 1.3;
  constexpr int kPairs = 60;
  std::mt19937_64 rng(34);
  for (const Cell &cell : {Cell{{9.0, 8.0, 10.0}}, Cell{{9.0, 8.0, 10.0}, {3.1, -2.7, 4.4}}}) {
    const auto points = pairsAtCutoff(cell, rc, kPairs, 3.0, rng);
    const Cloud unit = cloudOf(cell, points);
    const gen::FracBox box = gen::makeFracBox(unit);
    const Rows want = exactRows(unit, rc);
    CHECK(listedPairs(want) > 0);
    CHECK(listedPairs(want) < kPairs);
    std::vector<int> all(points.size());
    std::iota(all.begin(), all.end(), 0);
    for (const int k : {-480, -330, -272, -265, -100, 100, 256, 330, 479}) {
      INFO("tilt " << cell.tilt[0] << ", scale 2^" << k);
      const auto scaled = [k](Vec r) {
        for (double &x : r) {
          x = std::ldexp(x, k);
        }
        return r;
      };
      std::vector<Vec> there(points.size());
      std::transform(points.begin(), points.end(), there.begin(), scaled);
      const Cloud cloud = cloudOf({scaled(cell.edge), scaled(cell.tilt)}, there);
      const gen::FracBox same = gen::makeFracBox(cloud);
      const Vec width = scaled({box.wx, box.wy, box.wz});
      CHECK(std::abs(same.wx / width[0] - 1.0) < 1e-15);
      CHECK(std::abs(same.wy / width[1] - 1.0) < 1e-15);
      CHECK(same.wz == width[2]);
      const double cutoff = std::ldexp(rc, k);
      for (const int threads : kTeams) {
        const Team team(threads);
        INFO("threads " << threads);
        checkSearches(cloud, cutoff, want);
        checkLists(cloud, cutoff, want);
      }
      checkSkin(cloud, cutoff, want);
      Rows rows;
      REQUIRE(nneigh::cellListRowsThreaded(cloud, all, cutoff, rows));
      CHECK(difference(rows, want) == "");
    }
  }
}

TEST_CASE("points far from the box have the rows of their images in it", "[exact_cutoff]") {
  // Multiples of 2^-10 in a cell of edge 8, so a shift by 2^38 cells is exact
  // and the far points hold the pairs of the near ones.
  const double rc = 1.25;
  constexpr int kPairs = 100;
  std::mt19937_64 rng(29);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  std::normal_distribution<double> normal;
  const auto onGrid = [](double x) { return std::ldexp(std::rint(std::ldexp(x, 10)), -10); };
  for (const Cell &cell : {Cell{{8.0, 8.0, 8.0}}, Cell{{8.0, 8.0, 8.0}, {4.0, 2.0, -2.0}}}) {
    INFO("tilt " << cell.tilt[0]);
    // Two ties at 1.25, then pairs that the grid puts just inside or outside.
    std::vector<Vec> home = {{1.0, 2.0, 3.0}, {1.75, 3.0, 3.0}, {-3.5, 0.0, 0.0}, {-3.5, 1.0, -0.75}};
    while (home.size() < 2 * static_cast<std::size_t>(kPairs)) {
      const Vec p = {onGrid(4.0 * unit(rng)), onGrid(4.0 * unit(rng)), onGrid(4.0 * unit(rng))};
      const Vec v = {normal(rng), normal(rng), normal(rng)};
      const double s = rc / std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      home.push_back(p);
      home.push_back({p[0] + onGrid(s * v[0]), p[1] + onGrid(s * v[1]), p[2] + onGrid(s * v[2])});
    }
    const Rows want = exactRows(cloudOf(cell, home), rc);
    CHECK(listedPairs(want) > 0);
    CHECK(listedPairs(want) < kPairs);
    for (const double cells : {0x1p9, 0x1p12, 0x1p25, 0x1p38}) {
      std::vector<Vec> away;
      for (const Vec &r : home) {
        away.push_back(moved(cell, r, {std::rint(cells * unit(rng)), std::rint(cells * unit(rng)),
                                       std::rint(cells * unit(rng))}));
      }
      INFO("up to " << cells << " cells away");
      checkEveryBuilder(cloudOf(cell, away), rc, want);
      checkEveryBuilder(cloudOf(cell, away, {0x1p40, -0x1p39, 3.0}), rc, want, kOneThread);
    }
  }

  // Past 2^52 cells. The powers 2^57 to 2^61 leave 2, 4, 8, 6 and 2 when
  // divided by 10, and a step along b moves x by the tilt as well.
  const std::vector<Vec> away = {{0.0, 0.0, 0.0},
                                 {0x1p60, 0.0, 0.0},
                                 {0.0, 0x1p60, 0.0},
                                 {0.0, 0.0, -0x1p61},
                                 {0x1p57, 0x1p58, 0x1p59}};
  const struct {
    Cell cell;
    std::vector<Vec> home;
  } frames[] = {
      {{{10.0, 10.0, 10.0}},
       {{0.0, 0.0, 0.0}, {6.0, 0.0, 0.0}, {0.0, 6.0, 0.0}, {0.0, 0.0, 8.0}, {2.0, 4.0, 8.0}}},
      {{{10.0, 10.0, 10.0}, {1.0, 0.0, 0.0}},
       {{0.0, 0.0, 0.0}, {6.0, 0.0, 0.0}, {3.0, 6.0, 0.0}, {0.0, 0.0, 8.0}, {8.0, 4.0, 8.0}}},
  };
  for (const auto &frame : frames) {
    const Cloud cloud = cloudOf(frame.cell, away);
    for (const double cutoff : {4.0, up(4.0), 4.5, 5.0, 6.0}) {
      INFO("tilt " << frame.cell.tilt[0] << ", cutoff " << cutoff);
      const Rows want = exactRows(cloudOf(frame.cell, frame.home), cutoff);
      CHECK(checkSearches(cloud, cutoff, want));
      CHECK(linkcellRows(cloud, cutoff, kPeriodic) == want);
    }
  }
}

TEST_CASE("one far point among many has the row of its image in the box", "[exact_cutoff]") {
  // So many points that a team shares the search for the largest coordinate, and
  // only the last one lies far out. Its place is exact, but at this distance
  // doubles hold the share of an edge only to 1/32.
  const double rc = 3.5;
  const Cell cell{{60.0, 60.0, 60.0}, {16.0, -12.0, 20.0}};
  const Vec last = {31.0, 17.0, 44.0};
  std::mt19937_64 rng(37);
  const auto draw = [&rng] { return std::ldexp(static_cast<double>(rng() >> 11), -53); };
  std::vector<Vec> home;
  while (home.size() < 8998) {
    home.push_back(moved(cell, {}, {draw(), draw(), draw()}));
  }
  const int above = static_cast<int>(home.size());
  home.push_back({last[0], last[1], last[2] + 3.25});
  const int below = static_cast<int>(home.size());
  home.push_back({last[0], last[1], last[2] - 3.25});
  home.push_back(last);
  std::vector<Vec> away = home;
  away.back() = moved(cell, last, {0x1p47, -0x1p47, 0x1p47});
  REQUIRE(moved(cell, away.back(), {-0x1p47, 0x1p47, -0x1p47}) == last);

  const Rows want = linkcellRows(cloudOf(cell, home), rc, kPeriodic);
  CHECK(std::binary_search(want.back().begin(), want.back().end(), above));
  CHECK(std::binary_search(want.back().begin(), want.back().end(), below));
  const Cloud cloud = cloudOf(cell, away);
  for (const int threads : kTeams) {
    const Team team(threads);
    INFO("threads " << threads);
    CHECK(checkSearches(cloud, rc, want));
  }
}

TEST_CASE("a cell too long for its own coordinates is walked on the points", "[exact_cutoff]") {
  // linkcell takes no mesh this long, so every list comes from the engine's own
  // walk.
  const Cell cell{{6.0e7, 2.1, 2.2}, {1.0, 0.0, 0.0}};
  const double rc = 0.5;
  std::mt19937_64 rng(30);
  const Cloud cloud = cloudOf(cell, pairsAtCutoff(cell, rc, 150, 3.0, rng));
  REQUIRE_FALSE(gen::plainWrapCertifies(gen::makeFracBox(cloud), 0.0));
  const Rows want = exactRows(cloud, rc);
  CHECK(listedPairs(want) > 0);
  CHECK(listedPairs(want) < 150);
  CHECK_THROWS_AS(linkcellRows(cloud, rc, kPeriodic), linkcell::Error);
  for (const int threads : kTeams) {
    const Team team(threads);
    INFO("threads " << threads);
    CHECK_FALSE(checkSearches(cloud, rc, want));
    checkLists(cloud, rc, want);
  }
}

TEST_CASE("a cell that linkcell refuses has its pairs in every list", "[exact_cutoff]") {
  // The first two points are at the cutoff of each other and the last two a
  // rounding inside it. In a layer of 10 with no tilt the first and the last
  // are 3 apart across the face. The edges ask for too fine a mesh or too many
  // images, or the volume is not a double.
  const double rc = 3.5;
  const std::vector<Vec> points = {
      {0.0, 0.0, 9.0}, {0.0, 0.0, 9.0 - rc}, {0.0, 0.0, 9.0 - rc - down(rc)}};
  const Rows inside = {{}, {2}, {1}};
  const Rows across = {{2}, {2}, {0, 1}};
  const struct {
    Cell cell;
    Rows want;
  } frames[] = {
      {{{1.0e17, 10.0, 10.0}}, across},
      {{{10.0, 1.0e17, 10.0}, {0.0, 0.0, 2.5}}, inside},
      {{{1.0e8, 1.0e8, 20.0}}, inside},
      {{{1.0e160, 1.0e160, 1.0e160}}, inside},
      {{{0x1p-24, 10.0, 10.0}}, across},
      {{{0x1p-24, 10.0, 10.0}, {0.0, 0x1p-26, 2.5}}, inside},
  };
  for (const auto &[cell, want] : frames) {
    INFO("edges " << cell.edge[0] << ' ' << cell.edge[1] << ' ' << cell.edge[2] << ", tilt "
                  << cell.tilt[2]);
    const Cloud cloud = cloudOf(cell, points);
    CHECK_THROWS_AS(linkcellRows(cloud, rc, kPeriodic), linkcell::Error);
    for (const int threads : kTeams) {
      const Team team(threads);
      INFO("threads " << threads);
      CHECK_FALSE(checkSearches(cloud, rc, want));
      checkLists(cloud, rc, want);
    }
    checkSkin(cloud, rc, want);
  }
}

TEST_CASE("a cutoff past half the diagonal of a cell takes every pair", "[exact_cutoff]") {
  constexpr int kPoints = 24;
  std::mt19937_64 rng(35);
  std::uniform_real_distribution<double> unit(-3.0, 3.0);
  for (const Cell &cell : {Cell{{1.0, 1.0, 1.0}}, Cell{{1.0, 1.25, 0.75}, {0.5, -0.25, 0.375}},
                           Cell{{1.0e17, 1.0, 1.0}}, Cell{{0x1p-40, 1.0, 1.0}, {0.0, 0.0, 0.5}}}) {
    INFO("edge " << cell.edge[0] << ", tilt " << cell.tilt[2]);
    // The first two are as far apart as two points at right angles can be.
    std::vector<Vec> points = {
        {0.0, 0.0, 0.0}, {0.5 * cell.edge[0], 0.5 * cell.edge[1], 0.5 * cell.edge[2]}};
    while (points.size() < static_cast<std::size_t>(kPoints)) {
      points.push_back(
          {unit(rng) * cell.edge[0], unit(rng) * cell.edge[1], unit(rng) * cell.edge[2]});
    }
    const Cloud cloud = cloudOf(cell, points);
    Rows every(points.size());
    for (int i = 0; i < kPoints; ++i) {
      for (int j = 0; j < kPoints; ++j) {
        if (j != i) {
          every[static_cast<std::size_t>(i)].push_back(j);
        }
      }
    }
    const double half = 0.5 * std::hypot(cell.edge[0], cell.edge[1], cell.edge[2]);
    for (const double times : {1.0 + 0x1p-40, 2.0, 150.0, 1.0e6, 1.0e150}) {
      const double rc = times * half;
      INFO("cutoff " << rc);
      for (const int threads : kTeams) {
        const Team team(threads);
        INFO("threads " << threads);
        CHECK(checkSearches(cloud, rc, every));
        checkLists(cloud, rc, every);
      }
      checkSkin(cloud, rc, every);
    }
  }

  // Half the diagonal of a cube, rounded either way. Two points are that far
  // apart, so the exact test decides.
  const Cloud corner = cloudOf({{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}});
  const double half = std::sqrt(0.75);
  for (const double rc : {down(half), half, up(half)}) {
    checkEveryBuilder(corner, rc, exactRows(corner, rc));
  }
  CHECK(exactRows(corner, down(half)) == Rows(2));
  CHECK(exactRows(corner, up(half)) == Rows{{1}, {0}});

  // More pairs than a list has room for.
  std::vector<Vec> crowd(65537, Vec{0.25, 0.5, 0.75});
  const Cloud many = cloudOf({{1.0, 1.0, 1.0}}, crowd);
  CHECK_THROWS_AS(nneigh::neighListO(2.0, many, 1), linkcell::Error);
  CHECK_THROWS_AS(nneigh::halfNeighList(2.0, many, 1), linkcell::Error);
}

TEST_CASE("a cutoff over many thin edges takes the nearest image as computed", "[exact_cutoff]") {
  // linkcell steps through every thin edge within the cutoff, so the frames
  // have few points.
  const auto check = [](const Cloud &cloud, double cutoff, const Rows &want) {
    REQUIRE(exactRows(cloud, cutoff) == want);
    for (const int threads : kTeams) {
      const Team team(threads);
      INFO("threads " << threads);
      CHECK(checkSearches(cloud, cutoff, want));
    }
    checkSkin(cloud, cutoff, want);
  };
  const Rows none(2);
  const Rows bonded = {{1}, {0}};

  // The exact test goes through the rows of images from below and gives up
  // after 65536 of them, before it comes to the layer of these points. Two of
  // them lie half an edge b up. Their stored images are half a tilt and one
  // and a half tilts too far from the first point. The images one row down are
  // nearer by a tilt.
  const double rc = 210.0;
  const double tilt = 1.0e-9;
  const Cell cell{{1000.0, 1.0, 1.0}, {tilt, 0.0, 0.0}};
  const auto beyond = [&](double tilts) {
    return Vec{std::sqrt(rc * rc - 0.25 + 2.0 * rc * tilts * tilt), 0.5, 0.0};
  };
  const Vec past = {rc + 4.0e-6, 0.0, 0.0};
  const Cloud four = cloudOf(cell, {{0.0, 0.0, 0.0}, past, beyond(0.5), beyond(1.5)});
  const Lattice h = seams::exact::latticeOf(gen::makeFracBox(four));
  const CutoffTest test(rc, h, h.longest(), four.pts.data());
  for (const int j : {1, 2, 3}) {
    REQUIRE(test.decide(0, j) == -1);
  }
  check(four, rc, {{2}, {2, 3}, {0, 1, 3}, {1, 2}});
  // linkcell takes the tilt for a right angle, so it is asked for the pairs up
  // to 7e-6 past the cutoff.
  CHECK(linkcellRows(cloudOf(cell, {{0.0, 0.0, 0.0}, past}), rc, kPeriodic) == none);
  CHECK(linkcellRows(cloudOf(cell, {{0.0, 0.0, 0.0}, beyond(0.5)}), rc, kPeriodic) == bonded);

  // The same without images along the row. A tie is outside, whatever the
  // distance passed in.
  std::array<molSys::Point<double>, 2> pts{};
  pts[1].x = rc;
  const CutoffTest column(rc, {0.0, 1.0, 1.0, 0.0, 0.0, 2.0e-12}, rc + 1.0, pts.data());
  REQUIRE(column.decide(0, 1) == -1);
  CHECK_FALSE(column.settle(0.0, 0, 1));
  CHECK_FALSE(column.settle(0.0, 1, 0));

  // Counted from one end of this pair its layer lies just below row 65536,
  // from the other just above. The image one row down is inside.
  const double less = 204.0;
  const Cloud pair =
      cloudOf(cell, {{0.0, 0.0, 0.0}, {std::sqrt(less * less - 0.34 + less * tilt), 0.5, 0.3}});
  const CutoffTest either(less, h, h.longest(), pair.pts.data());
  CHECK(either.decide(0, 1) == 1);
  CHECK(either.decide(1, 0) == 1);
  check(pair, less, bonded);

  // Edges so long that a fraction of them rounds the distance. The first pair
  // is outside by less than that, the second is a tie.
  check(cloudOf({{512.0, 1.0, 1.0}, {0.0, 0x1p-20, 0.0}},
                {{0.0, 0.0, 0.0}, {256.0 + 0x1p-22, 0.0, 0.25 + 0x1p-25}}),
        0x1.000007fc00002p+8, none);
  check(cloudOf({{786432.0, 1.0, 1.0}, {0.0, 0.0, 0.25}}, {{262144.0, 0.0, 0.0}, {261984.0, 0.0, 0.0}}),
        160.0, none);
}

TEST_CASE("an edge past 2^52 keeps the pairs along its whole length", "[exact_cutoff]") {
  // The points come in groups that share one x, a multiple of 64, since a
  // double near the far end moves in steps of 16. Some are stored whole edges
  // away. A group has the rows it would have at x = 0.
  const Cell cell{{0x1p57, 1.0, 0.375}, {0.3125, 0.3125, 0.3125}};
  const double rc = 0.3125;
  constexpr int kGroups = 40;
  constexpr int kEach = 6;
  std::mt19937_64 rng(31);
  std::uniform_int_distribution<int> row(0, 31);
  std::uniform_int_distribution<int> layer(0, 11);
  std::uniform_int_distribution<int> edges(-1, 2);
  std::vector<Vec> home;
  std::vector<Vec> along;
  for (int g = 0; g < kGroups; ++g) {
    const double x = 64.0 * std::rint(0x1p51 * g / kGroups);
    for (int k = 0; k < kEach; ++k) {
      // On a grid of rc / 10, so 6, 8, 10 and one tilt are ties.
      home.push_back({0.0, row(rng) / 32.0, layer(rng) / 32.0});
      along.push_back({x + edges(rng) * 0x1p57, home.back()[1], home.back()[2]});
    }
  }
  const Rows want = kept(exactRows(cloudOf(cell, home), rc),
                         [](int i, int j) { return i / kEach == j / kEach; });
  const auto listed = std::accumulate(want.begin(), want.end(), std::size_t{0},
                                      [](std::size_t n, const auto &r) { return n + r.size(); });
  CHECK(listed > 0);
  CHECK(listed < static_cast<std::size_t>(kGroups) * kEach * (kEach - 1));
  const Cloud cloud = cloudOf(cell, along);
  for (const int threads : kTeams) {
    const Team team(threads);
    INFO("threads " << threads);
    CHECK_FALSE(checkSearches(cloud, rc, want));
  }
}

TEST_CASE("pairs on a cell border, a box face and a multiple of the cutoff", "[exact_cutoff]") {
  const double rc = 1.3;
  const double tie = 12.7 - rc;
  const auto check = [](const Cell &cell, const std::vector<Vec> &points, double cutoff) {
    const Cloud cloud = cloudOf(cell, points);
    checkEveryBuilder(cloud, cutoff, exactRows(cloud, cutoff));
  };
  check({{13.0, 13.0, 13.0}},
        {{12.7, 6.5, 6.5}, {tie, 6.5, 6.5}, {up(tie), 6.5, 6.5}, {down(tie), 6.5, 6.5}}, rc);
  check({{3.0 * rc, 3.0 * rc, 3.0 * rc}},
        {{0.0, 0.0, 0.0}, {down(rc), 0.0, 0.0}, {rc, 0.0, 0.0}, {down(3.0 * rc), 0.0, 0.0}}, rc);
  check({{3.2, 3.2, 3.2}},
        {{0.1, 0.1, 0.1}, {0.1 + down(rc), 0.1, 0.1}, {0.1 + rc, 0.1, 0.1}, {2.7, 0.1, 0.1}}, rc);
  check({{1.0e6, 10.0, 10.0}},
        {{1.0e6 - 0.5, 5.0, 5.0}, {down(0.5), 5.0, 5.0}, {0.5, 5.0, 5.0}, {up(0.5), 5.0, 5.0}},
        1.0);
}

TEST_CASE("a pair at the cutoff across a tilted cell is in no row", "[exact_cutoff]") {
  const double rc = 3.5;
  const Rows none(2);
  const Rows both = {{1}, {0}};
  // An edge added to the tilts and taken back out of the sum is up to a
  // rounding longer or shorter. The bounds alone hold no more than that.
  const auto byBounds = [](Cloud cloud) {
    cloud.boxEdges.clear();
    return cloud;
  };

  // The image of the second point is 3.5 from the first one in the cell as it
  // was given, and a rounding less in the cell of its bounds.
  const Cloud given = cloudOf({{12.0, 12.0, 12.0}, {4.9, 0.0, 0.0}}, {{0.5, 3.0, 3.0}, {9.0, 3.0, 3.0}});
  const Cloud bounds = byBounds(given);
  REQUIRE(gen::makeFracBox(bounds).lx == down(12.0));
  REQUIRE(exactRows(given, rc) == none);
  REQUIRE(exactRows(bounds, rc) == both);
  checkEveryBuilder(given, rc, none);
  checkEveryBuilder(bounds, rc, both);

  // The two frames have the same box and are not the same frame.
  nneigh::CutoffSkin csr(rc, 1.0);
  nneigh::SkinNeighborList list(rc, 1.0, 1, nneigh::BondGraph::Cutoff);
  for (int round = 0; round < 2; ++round) {
    for (const Cloud *frame : {&given, &bounds}) {
      const Rows &want = frame == &given ? none : both;
      REQUIRE(csr.update(*frame));
      CHECK(rowsOf(csr.offsets(), csr.cols()) == want);
      CHECK(fromIds(list.update(*frame)) == withSelf(want));
    }
  }

  // Across either face that a tilt pads, with the next double as cutoff too.
  // A tilt from -6 to 6 is a whole multiple of 2^-49, the last place of the
  // edge, so a sum of 16 or more is rounded up in some trials and down in
  // others. It is drawn as an integer: the values of a distribution of doubles
  // depend on the standard library and on fused multiplication.
  std::mt19937_64 rng(30);
  constexpr std::int64_t kSix = std::int64_t{6} << 49;
  const auto tilt = [&rng] {
    const auto drawn = static_cast<std::int64_t>(rng() % static_cast<std::uint64_t>(2 * kSix));
    return static_cast<double>(drawn - kSix) * 0x1p-49;
  };
  int longer = 0;
  int shorter = 0;
  for (int trial = 0; trial < 48; ++trial) {
    const bool alongX = trial % 2 == 0;
    const Cell cell{{12.0, 12.0, 12.0}, alongX ? Vec{tilt(), tilt(), 0.0} : Vec{0.0, 0.0, tilt()}};
    const Vec origin = trial % 3 == 0 ? Vec{-1.0 / 3.0, 0.1, 7.0} : Vec{};
    const Cloud cloud = cloudOf(
        cell, {{0.5, 0.5, 3.0}, alongX ? Vec{9.0, 0.5, 3.0} : Vec{0.5, 9.0, 3.0}}, origin);
    const gen::FracBox back = gen::makeFracBox(byBounds(cloud));
    const double edge = alongX ? back.lx : back.ly;
    longer += edge > 12.0 ? 1 : 0;
    shorter += edge < 12.0 ? 1 : 0;
    INFO("trial " << trial << ", edge of the bounds off by " << edge - 12.0);
    checkEveryBuilder(cloud, rc, none, kOneThread);
    checkEveryBuilder(cloud, up(rc), both, kOneThread);
  }
  CHECK(longer > 0);
  CHECK(shorter > 0);
}

TEST_CASE("a crystal has the shells that integer arithmetic gives", "[exact_cutoff]") {
  // The spacing is 11/4, so every image of a site is stored exactly.
  constexpr int kSide = 13;
  constexpr double kSpacing = 2.75;
  constexpr double kEdge = kSide * kSpacing;
  std::mt19937_64 rng(22);
  std::uniform_int_distribution<int> image(-2, 2);
  for (const std::array<int, 3> &tilt : {std::array<int, 3>{0, 0, 0}, std::array<int, 3>{3, -2, 5}}) {
    INFO("tilt " << tilt[0]);
    const Cell cell{{kEdge, kEdge, kEdge},
                    {tilt[0] * kSpacing, tilt[1] * kSpacing, tilt[2] * kSpacing}};
    // Whole edges below k, rounded down.
    const auto edges = [](int k) { return k >= 0 ? k / kSide : -((kSide - 1 - k) / kSide); };
    const auto site = [&](int x, int y, int z) {
      const int c = edges(z);
      y -= c * tilt[2];
      x -= c * tilt[1];
      const int b = edges(y);
      x -= b * tilt[0];
      return ((x - edges(x) * kSide) * kSide + y - b * kSide) * kSide + z - c * kSide;
    };
    std::vector<Vec> points;
    for (int x = 0; x < kSide; ++x) {
      for (int y = 0; y < kSide; ++y) {
        for (int z = 0; z < kSide; ++z) {
          points.push_back(moved(cell, {x * kSpacing, y * kSpacing, z * kSpacing},
                                 {static_cast<double>(image(rng)), static_cast<double>(image(rng)),
                                  static_cast<double>(image(rng))}));
        }
      }
    }
    const Cloud cloud = cloudOf(cell, points);
    // Sites k spacing^2 apart, squared, are inside rc. That number is exact
    // and fma rounds the difference once.
    const auto inside = [](int k, double rc) {
      return std::fma(rc, rc, -k * (kSpacing * kSpacing)) > 0.0;
    };
    const auto rowsWithin = [&](double rc) {
      std::vector<std::array<int, 3>> steps;
      for (int x = -2; x <= 2; ++x) {
        for (int y = -2; y <= 2; ++y) {
          for (int z = -2; z <= 2; ++z) {
            const int k = x * x + y * y + z * z;
            if (k > 0 && inside(k, rc)) {
              steps.push_back({x, y, z});
            }
          }
        }
      }
      Rows rows(points.size());
      for (int x = 0; x < kSide; ++x) {
        for (int y = 0; y < kSide; ++y) {
          for (int z = 0; z < kSide; ++z) {
            auto &row = rows[static_cast<std::size_t>(site(x, y, z))];
            for (const auto &step : steps) {
              row.push_back(site(x + step[0], y + step[1], z + step[2]));
            }
            std::sort(row.begin(), row.end());
          }
        }
      }
      return rows;
    };
    // Either side of each shell: the largest cutoff that leaves it out, then
    // the next double. The first and the fourth shell are ties.
    constexpr std::array<std::size_t, 5> kSitesWithin = {0, 6, 18, 26, 32};
    for (int k = 1; k <= 4; ++k) {
      double most = std::sqrt(static_cast<double>(k)) * kSpacing;
      while (inside(k, most)) {
        most = down(most);
      }
      while (!inside(k, up(most))) {
        most = up(most);
      }
      CHECK((most == kSpacing || k != 1));
      CHECK((most == 2 * kSpacing || k != 4));
      for (const bool in : {false, true}) {
        const double rc = in ? up(most) : most;
        INFO("shell " << k << ", inside " << in);
        const Rows want = rowsWithin(rc);
        CHECK(want[0].size() == kSitesWithin[static_cast<std::size_t>(in ? k : k - 1)]);
        CHECK(checkEveryBuilder(cloud, rc, want));
      }
    }
  }
}

TEST_CASE("a window keeps the pairs across the axes it leaves periodic", "[exact_cutoff]") {
  const double rc = 1.3;
  std::mt19937_64 rng(23);
  std::uniform_int_distribution<int> image(-3, 3);
  // Bit d of the mask opens axis d: the points fill 10 to 12 of its 40.
  for (unsigned int mask = 1; mask < 8; ++mask) {
    for (const Vec &origin : {Vec{0.0, 0.0, 0.0}, Vec{-3.7, 101.3, 0.01}}) {
      INFO("open axes " << mask << ", origin " << origin[0]);
      const Cell block{{12.0, 11.0, 10.0}};
      Cell cell = block;
      Vec corner = origin;
      for (std::size_t d = 0; d < 3; ++d) {
        if ((mask >> d & 1U) != 0U) {
          cell.edge[d] = 40.0;
          corner[d] += 15.0;
        }
      }
      auto points = pairsAtCutoff(block, rc, 150, 0.0, rng, corner);
      for (Vec &r : points) {
        for (std::size_t d = 0; d < 3; ++d) {
          if ((mask >> d & 1U) == 0U) {
            r[d] += image(rng) * cell.edge[d];
          }
        }
      }
      const Cloud cloud = cloudOf(cell, points, origin);
      const Rows want = exactRows(cloud, rc);
      CHECK(listedPairs(want) > 0);
      CHECK(listedPairs(want) < 150);
      for (const int threads : {1, 4}) {
        const Team team(threads);
        INFO("threads " << threads);
        Rows rows;
        REQUIRE(nneigh::blockWindowRows(cloud, rc, nullptr, rows, false));
        CHECK(difference(rows, withSelf(want)) == "");
        REQUIRE(nneigh::blockWindowRows(cloud, rc, nullptr, rows, true));
        CHECK(difference(fromIds(rows), withSelf(want)) == "");
      }
    }
  }
}

TEST_CASE("a window keeps the pairs across an axis of one to three cells", "[exact_cutoff]") {
  // That many cells of the cutoff fit along a periodic axis. The points fill
  // 12 of the 40 along an open one.
  const double rc = 1.3;
  constexpr std::array<double, 4> kEdges = {12.0, 2.2, 2.9, 4.1};
  std::mt19937_64 rng(32);
  for (std::size_t code = 0; code < 64; ++code) {
    const std::array<std::size_t, 3> cells = {code % 4, code / 4 % 4, code / 16};
    if (cells[0] != 0 && cells[1] != 0 && cells[2] != 0) {
      continue; // no open axis
    }
    INFO("cells along the axes: " << cells[0] << ' ' << cells[1] << ' ' << cells[2]);
    Cell block;
    Cell cell;
    Vec corner{};
    for (std::size_t d = 0; d < 3; ++d) {
      block.edge[d] = kEdges[cells[d]];
      cell.edge[d] = cells[d] == 0 ? 40.0 : block.edge[d];
      corner[d] = cells[d] == 0 ? 15.0 : 0.0;
    }
    const Cloud cloud = cloudOf(cell, pairsAtCutoff(block, rc, 60, 0.0, rng, corner));
    const Rows want = exactRows(cloud, rc);
    for (const int threads : {1, 4}) {
      const Team team(threads);
      INFO("threads " << threads);
      Rows rows;
      REQUIRE(nneigh::blockWindowRows(cloud, rc, nullptr, rows, false));
      CHECK(difference(rows, withSelf(want)) == "");
    }
  }
}

TEST_CASE("rows by atom ID ascend whichever way they are found", "[exact_cutoff]") {
  // The IDs do not follow the cloud. The points fill a corner of the first
  // box, so their rows come from a window. The second box is too small for one.
  constexpr std::array<int, 3> kIds = {30, 10, 20};
  for (const Vec &edge : {Vec{10.0, 10.0, 10.0}, Vec{4.5, 2.9, 2.9}}) {
    INFO("edge " << edge[0]);
    Cloud cloud = cloudOf({edge}, {{1.0, 1.0, 1.0}, {2.0, 1.0, 1.0}, {3.0, 1.0, 1.0}});
    cloud.idIndexMap.clear();
    for (std::size_t i = 0; i < kIds.size(); ++i) {
      cloud.pts[i].atomID = kIds[i];
      cloud.idIndexMap[kIds[i]] = static_cast<int>(i);
    }
    Rows rows;
    REQUIRE(nneigh::blockWindowRows(cloud, 3.0, nullptr, rows, false) == (edge[0] == 10.0));
    CHECK(nneigh::reusedShellList(3.0, cloud, nullptr) ==
          Rows{{30, 10, 20}, {10, 20, 30}, {20, 10, 30}});
  }
}

TEST_CASE("an ID on two atoms belongs to one of them in every list", "[exact_cutoff]") {
  // A tetrahedron, so every point has the other three. Atoms 1 and 3 carry one
  // ID and the map has it for atom 3, as after reading them in order. The
  // points fill a corner of the first box, so their rows can come from a
  // window. The second box is too small for one.
  const double rc = 3.0;
  for (const double edge : {20.0, 4.0}) {
    INFO("edge " << edge);
    Cloud cloud = cloudOf({{edge, edge, edge}},
                          {{1.0, 1.0, 1.0}, {2.0, 1.0, 2.0}, {1.0, 2.0, 2.0}, {2.0, 2.0, 1.0}});
    cloud.pts[1].atomID = idOf(3);
    cloud.idIndexMap = {{idOf(0), 0}, {idOf(2), 2}, {idOf(3), 3}};
    const Rows want = {{0, 2, 3}, {}, {2, 0, 3}, {3, 0, 2}};
    const Rows own = {{0}, {}, {2}, {3}};
    const auto ascending = [](Rows rows) {
      rows = fromIds(std::move(rows));
      for (auto &row : rows) {
        std::sort(row.begin() + (row.empty() ? 0 : 1), row.end());
      }
      return rows;
    };

    Rows rows;
    const bool window = nneigh::blockWindowRows(cloud, rc, nullptr, rows);
    REQUIRE(window == (edge == 20.0));
    if (window) {
      CHECK(ascending(rows) == want);
    }
    CHECK(ascending(nneigh::reusedShellList(rc, cloud, nullptr)) == want);
    // Atom 1 is a source and 2 is not.
    const std::vector<char> source = {1, 1, 0, 1};
    CHECK(ascending(nneigh::reusedShellList(rc, cloud, &source)) ==
          Rows{{0, 2, 3}, {}, {2}, {3, 0, 2}});
    CHECK(ascending(nneigh::neighListO(rc, cloud, 1)) == want);
    CHECK(ascending(nneigh::neighListLinkcell(rc, cloud, 1)) == want);
    CHECK(ascending(nneigh::halfNeighList(rc, cloud, 1)) == Rows{{0, 2, 3}, {}, {2, 3}, {3}});
    REQUIRE(nneigh::refillNeighListO(rc, cloud, 1, rows));
    CHECK(ascending(rows) == want);
    for (const auto graph : {nneigh::BondGraph::Cutoff, nneigh::BondGraph::KnnMutual,
                             nneigh::BondGraph::KnnUnion}) {
      INFO(nneigh::bondGraphName(graph));
      nneigh::SkinNeighborList skin(rc, 0.25, 1, graph, 3);
      CHECK(ascending(skin.update(cloud)) == want);
      CHECK(ascending(skin.update(cloud)) == want);
    }
    for (const bool mutual : {true, false}) {
      INFO("mutual " << mutual);
      CHECK(ascending(nneigh::kNearestNeighbourList(cloud, 3, 3.5, 1, mutual)) == want);
      CHECK(ascending(nneigh::kNearestNeighbourList(cloud, 3, 3.5, std::vector<int>{1}, mutual)) ==
            want);
    }
    for (const auto &[mutual, either] :
         {nneigh::kNearestNeighbourPair(cloud, 3, 3.5, 1),
          nneigh::kNearestNeighbourPair(cloud, 3, 3.5, std::vector<int>{1})}) {
      CHECK(ascending(mutual) == want);
      CHECK(ascending(either) == want);
    }
    // Unlike pairs: atoms 0 and 1 against 2 and 3.
    Cloud mixed = cloud;
    mixed.pts[2].type = 2;
    mixed.pts[3].type = 2;
    CHECK(ascending(nneigh::neighListPair(rc, mixed, 1, 2)) ==
          Rows{{0, 2, 3}, {}, {2, 0}, {3, 0}});
    CHECK(ascending(nneigh::neighListO(rc, mixed, 2)) == Rows{{0}, {}, {2, 3}, {3, 2}});
    CHECK(ascending(nneigh::kNearestNeighbourList(mixed, 1, 3.5, 1, true)) == own);

    // Rows by index have no use for the IDs.
    const Rows all = {{0, 1, 2, 3}, {1, 0, 2, 3}, {2, 0, 1, 3}, {3, 0, 1, 2}};
    CHECK(nneigh::getNewNeighbourListByIndex(cloud, rc) == all);
    // Without a map every atom of a window goes by the ID it carries.
    if (window) {
      cloud.pts[1].atomID = idOf(1);
      cloud.idIndexMap.clear();
      REQUIRE(nneigh::blockWindowRows(cloud, rc, nullptr, rows));
      CHECK(ascending(rows) == all);
    }
  }
}

TEST_CASE("a list on a few atoms of a large cloud holds their pairs", "[exact_cutoff]") {
  // The cutoff takes every pair. Those of the whole cloud are too many to
  // count in an int, those of three atoms are not.
  std::mt19937_64 rng(33);
  std::uniform_real_distribution<double> unit(0.0, 10.0);
  std::vector<Vec> points(50000);
  for (Vec &r : points) {
    r = {unit(rng), unit(rng), unit(rng)};
  }
  const Cloud cloud = cloudOf({{10.0, 10.0, 10.0}}, points);
  std::vector<int> offsets;
  std::vector<int> cols;
  CHECK_FALSE(nneigh::orthoFullCsr(cloud, nullptr, 9.0, offsets, cols));
  CHECK(seams::rows::walked(cloud, nullptr, 9.0, offsets, cols, false) == Outcome::Refused);
  CHECK(seams::rows::searched(cloud, nullptr, 9.0, offsets, cols, false) == Outcome::Unfinished);
  const std::vector<int> some = {7, 11, 49999};
  Rows want(points.size());
  want[7] = {11, 49999};
  want[11] = {7, 49999};
  want[49999] = {7, 11};
  REQUIRE(nneigh::orthoFullCsr(cloud, &some, 9.0, offsets, cols));
  CHECK(difference(rowsOf(offsets, cols), want) == "");
  REQUIRE(seams::rows::walked(cloud, &some, 9.0, offsets, cols, false) == Outcome::Listed);
  CHECK(difference(rowsOf(offsets, cols), want) == "");
  REQUIRE(seams::rows::searched(cloud, &some, 9.0, offsets, cols, false) == Outcome::Listed);
  CHECK(difference(rowsOf(offsets, cols), want) == "");
}

TEST_CASE("a part of the atoms counts each of them once", "[exact_cutoff]") {
  const double rc = 3.0;
  std::mt19937_64 rng(36);
  for (const Cell &cell : {Cell{{8.0, 9.0, 10.0}}, Cell{{8.0, 9.0, 10.0}, {2.0, -1.0, 1.5}}}) {
    INFO("tilt " << cell.tilt[0]);
    const Cloud cloud = cloudOf(cell, pairsAtCutoff(cell, rc, 12, 1.0, rng));
    const Rows every = exactRows(cloud, rc);
    std::vector<int> all(every.size());
    std::iota(all.begin(), all.end(), 0);
    all.push_back(4);
    std::vector<int> offsets;
    std::vector<int> cols;
    for (const std::vector<int> &part :
         {std::vector<int>{5, 3, 5, 9, 3}, std::vector<int>{3, 5, 5, 9}, std::vector<int>{}, all}) {
      const auto in = [&part](int i) {
        return std::find(part.begin(), part.end(), i) != part.end();
      };
      const Rows want = kept(every, [&in](int i, int j) { return in(i) && in(j); });
      for (const bool half : {false, true}) {
        INFO(part.size() << " names, half " << half);
        const Rows rows = half ? upperOf(want) : want;
        REQUIRE(nneigh::orthoFullCsr(cloud, &part, rc, offsets, cols, half));
        CHECK(difference(rowsOf(offsets, cols), rows) == "");
        REQUIRE(seams::rows::walked(cloud, &part, rc, offsets, cols, half) == Outcome::Listed);
        CHECK(difference(rowsOf(offsets, cols), rows) == "");
        REQUIRE(seams::rows::searched(cloud, &part, rc, offsets, cols, half) == Outcome::Listed);
        CHECK(difference(rowsOf(offsets, cols), rows) == "");
      }
    }
    // An atom that the cloud does not have.
    for (const int stranger : {-1, cloud.nop}) {
      INFO("atom " << stranger);
      const std::vector<int> part = {0, stranger};
      CHECK_FALSE(nneigh::orthoFullCsr(cloud, &part, rc, offsets, cols));
      CHECK(seams::rows::walked(cloud, &part, rc, offsets, cols, false) == Outcome::Refused);
      CHECK(seams::rows::searched(cloud, &part, rc, offsets, cols, false) == Outcome::Refused);
    }
    // No atoms at all.
    const Cloud empty = cloudOf(cell, {});
    REQUIRE(nneigh::orthoFullCsr(empty, nullptr, rc, offsets, cols));
    CHECK((offsets == std::vector<int>{0} && cols.empty()));
    REQUIRE(seams::rows::walked(empty, nullptr, rc, offsets, cols, false) == Outcome::Listed);
    CHECK((offsets == std::vector<int>{0} && cols.empty()));
    REQUIRE(seams::rows::searched(empty, nullptr, rc, offsets, cols, false) == Outcome::Listed);
    CHECK((offsets == std::vector<int>{0} && cols.empty()));
  }
}

TEST_CASE("a cutoff list needs three edges or a tilted cell", "[exact_cutoff]") {
  const double rc = 2.5;
  std::mt19937_64 rng(37);
  const Cell cell{{6.0, 7.0, 8.0}};
  const Cloud upright = cloudOf(cell, pairsAtCutoff(cell, rc, 20, 1.0, rng));
  const Rows want = exactRows(upright, rc);
  REQUIRE(upright.box.size() == 3);
  CHECK(listedPairs(want) > 0);
  CHECK(listedPairs(want) < 20);
  CHECK(checkSearches(upright, rc, want));
  // Six numbers without a tilt are the same cell.
  Cloud other = upright;
  other.box = {6.0, 7.0, 8.0, 0.0, 0.0, 0.0};
  CHECK(checkSearches(other, rc, want));

  std::vector<int> offsets;
  std::vector<int> cols;
  const auto refused = [&](const Cloud &cloud, double cutoff) {
    CHECK_FALSE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols));
    CHECK(seams::rows::walked(cloud, nullptr, cutoff, offsets, cols, false) == Outcome::Refused);
    CHECK(seams::rows::searched(cloud, nullptr, cutoff, offsets, cols, false) == Outcome::Refused);
  };
  for (const std::vector<double> &box :
       {std::vector<double>{}, std::vector<double>{6.0, 7.0}, std::vector<double>{6.0, 7.0, 0.0},
        std::vector<double>{6.0, 7.0, -8.0}, std::vector<double>{6.0, 7.0, 8.0, 0.0}}) {
    INFO(box.size() << " numbers, the last " << (box.empty() ? 0.0 : box.back()));
    other.box = box;
    refused(other, rc);
  }
  for (const double cutoff : {0.0, -1.0, kNaN}) {
    INFO("cutoff " << cutoff);
    refused(upright, cutoff);
  }
}

TEST_CASE("one walk holds rows of up to 47 neighbours", "[exact_cutoff]") {
  // A grid whose points have no neighbour, and a group about the middle of
  // eight of them, more than 1.02 from each. All of its members are neighbours
  // of each other. They come between the others in the cloud, and there are
  // enough atoms for a team.
  constexpr int kSide = 13;
  constexpr double kEdge = kSide * 1.6;
  const double rc = 1.0;
  std::mt19937_64 rng(38);
  const auto off = [&rng] { return 0.2 * std::ldexp(static_cast<double>(rng() >> 11), -53) - 0.1; };
  for (const Cell &cell :
       {Cell{{kEdge, kEdge, kEdge}}, Cell{{kEdge, kEdge, kEdge}, {4.0, -2.0, 3.0}}}) {
    for (const double middle : {0.0, 6.0 / kSide}) {
      for (const int size : {48, 49}) {
        INFO("tilt " << cell.tilt[0] << ", group of " << size << " at " << middle);
        std::vector<Vec> points;
        std::vector<int> group;
        for (int site = 0; site < kSide * kSide * kSide; ++site) {
          if (site % 41 == 3 && static_cast<int>(group.size()) < size) {
            group.push_back(static_cast<int>(points.size()));
            points.push_back(moved(cell, {off(), off(), off()}, {middle, middle, middle}));
          }
          points.push_back(
              moved(cell, {},
                    {(site / (kSide * kSide) + 0.5) / kSide, (site / kSide % kSide + 0.5) / kSide,
                     (site % kSide + 0.5) / kSide}));
        }
        REQUIRE(static_cast<int>(group.size()) == size);
        const Cloud cloud = cloudOf(cell, points);
        REQUIRE_FALSE(seams::solo::cutoffWalk({cloud}));
        Rows want(points.size());
        for (const int i : group) {
          for (const int j : group) {
            if (j != i) {
              want[static_cast<std::size_t>(i)].push_back(j);
            }
          }
        }
        std::vector<int> offsets;
        std::vector<int> cols;
        for (const int threads : kTeams) {
          const Team team(threads);
          INFO("threads " << threads);
          CHECK(checkSearches(cloud, rc, want));
          for (const bool half : {false, true}) {
            for (const bool branchy : {false, true}) {
              INFO("half " << half << ", branchy " << branchy);
              CHECK((seams::rows::walked(cloud, nullptr, rc, offsets, cols, half, branchy, false) ==
                     Outcome::Listed) == (size == 48));
            }
          }
        }
      }
    }
  }
}

TEST_CASE("one walk needs two cells along every edge", "[exact_cutoff]") {
  // A face separation of less than twice the cutoff has one cell. Two images
  // of a pair can both lie within the cutoff there.
  const double rc = 1.3;
  struct Frame {
    Cell cell;
    bool one;
  };
  std::vector<Frame> frames = {{{{3.0, 11.5, 17.3}, {1.0, 0.0, 0.0}}, true},
                               {{{3.0, 11.5, 17.3}, {9.0, 0.0, 0.0}}, false}};
  for (std::size_t axis = 0; axis < 3; ++axis) {
    for (const bool one : {true, false}) {
      Cell cell{{13.0, 11.5, 17.3}};
      cell.edge[axis] = (one ? 2.1 : 1.9) * rc;
      frames.push_back({cell, one});
    }
  }
  std::mt19937_64 rng(39);
  std::vector<int> offsets;
  std::vector<int> cols;
  for (const Frame &frame : frames) {
    INFO("edges " << frame.cell.edge[0] << ' ' << frame.cell.edge[1] << ' ' << frame.cell.edge[2]
                  << ", tilt " << frame.cell.tilt[0]);
    const Cloud cloud = cloudOf(frame.cell, pairsAtCutoff(frame.cell, rc, 40, 0.0, rng));
    checkEveryBuilder(cloud, rc, exactRows(cloud, rc), kOneThread);
    for (const bool half : {false, true}) {
      CHECK(seams::rows::walked(cloud, nullptr, rc, offsets, cols, half, false, false) ==
            (frame.one ? Outcome::Listed : Outcome::Unfinished));
    }
  }
}

TEST_CASE("a list begins with the search that suits the frame", "[exact_cutoff]") {
  // The engine's walk where an atom has few neighbours when they are spread evenly, with two
  // cells of the cutoff along every edge and not many more cells than atoms.
  const auto first = [](const Cell &cell, int atoms, double rc, int threads) {
    const Cloud cloud = cloudOf(cell, std::vector<Vec>(static_cast<std::size_t>(atoms)));
    return seams::solo::walkFirst({cloud}, rc, threads);
  };
  const Cell cube{{31.0, 31.0, 31.0}};
  for (const int threads : {1, 2, 8}) {
    INFO("threads " << threads);
    CHECK(first(cube, 999, 3.5, threads));
    CHECK(first(cube, 999, 3.99, threads));       // 8.92
    CHECK_FALSE(first(cube, 999, 4.01, threads)); // 9.06
    CHECK_FALSE(first(cube, 999, 15.0, threads));
    CHECK(first(cube, 1, 15.0, threads));
    CHECK(first({{31.0, 31.0, 7.1}}, 100, 3.5, threads));
    CHECK_FALSE(first({{31.0, 31.0, 6.9}}, 100, 3.5, threads));
    // The faces of the first edge are 7.9 apart, then 5.7.
    CHECK(first({{8.0, 31.0, 31.0}, {5.0, 0.0, 0.0}}, 100, 3.5, threads));
    CHECK_FALSE(first({{8.0, 31.0, 31.0}, {31.0, 0.0, 0.0}}, 100, 3.5, threads));
    CHECK_FALSE(first(cube, 999, kNaN, threads));
    CHECK_FALSE(first(cube, 999, kInf, threads));
    // The atoms of a part count, not those of the cloud.
    const Cloud many = cloudOf(cube, std::vector<Vec>(1000));
    CHECK_FALSE(seams::solo::walkFirst({many}, 7.0, threads));
    CHECK(seams::solo::walkFirst({many, {}, 100}, 7.0, threads));
    // Ten atoms in 3375 cells, then in 4096. A walk holds at most 262144 cells, which are not
    // too many for 4048 atoms.
    CHECK(first({{15.5, 15.5, 15.5}}, 10, 1.0, threads));
    CHECK_FALSE(first({{16.5, 16.5, 16.5}}, 10, 1.0, threads));
    CHECK(first({{1.0e3, 1.0e3, 1.0e3}}, 4048, 1.0, threads));
    CHECK_FALSE(first({{1.0e3, 1.0e3, 1.0e3}}, 4047, 1.0, threads));
  }
  // Up to how many neighbours: nine in a small frame, four in a larger one on one thread, and
  // the more the wider the team, as far as one pass of the walk holds the rows of a liquid.
  struct Border {
    int atoms;
    int threads;
    double row;
  };
  for (const Border &at :
       {Border{999, 1, 9.0}, Border{1499, 1, 9.0}, Border{1500, 1, 4.0}, Border{9000, 1, 4.0},
        Border{999, 2, 9.0}, Border{1000, 2, 8.0}, Border{1000, 3, 10.0}, Border{9000, 8, 20.0},
        Border{999, 16, 9.0}, Border{1000, 16, 36.0}, Border{9000, 64, 36.0}}) {
    INFO(at.atoms << " atoms, " << at.threads << " threads, " << at.row << " neighbours");
    const double rc = std::cbrt(at.row * 31.0 * 31.0 * 31.0 / (4.18879 * at.atoms));
    CHECK(first(cube, at.atoms, 0.999 * rc, at.threads));
    CHECK_FALSE(first(cube, at.atoms, 1.001 * rc, at.threads));
  }
}

TEST_CASE("the bins of a wide search follow the points", "[exact_cutoff]") {
  // How many bins linkcell is asked for. Zero leaves the choice to it, which is
  // right where bins as wide as the cutoff are no more than four for each point.
  const auto asked = [](double volume, std::size_t points, double reach) {
    const double edge = seams::rows::binEdge(volume, points, reach);
    return edge == 0.0 ? 0.0 : volume / (edge * edge * edge);
  };
  const auto near = [](double got, double want) { return std::abs(got / want - 1.0) < 1e-12; };
  CHECK(asked(3900.0 * 27.0, 1000, 3.0) == 0.0);
  CHECK(near(asked(4100.0 * 27.0, 1000, 3.0), 4000.0));
  CHECK(near(asked(1.0e9, 10, 3.0), 40.0));
  // One bin without points, and never more than 2^23.
  CHECK(near(asked(1.0e9, 0, 3.0), 1.0));
  CHECK(near(asked(1.0e12, 10000000, 1.0), 0x1p23));
  CHECK(asked(kInf, 10, 3.0) == 0.0);
  CHECK(asked(kNaN, 10, 3.0) == 0.0);

  // Without a hint linkcell would refuse the 1e12 bins of this cutoff.
  const Cell cell{{1.0e4, 1.0e4, 1.0e4}};
  std::mt19937_64 rng(40);
  const Cloud cloud = cloudOf(cell, pairsAtCutoff(cell, 1.0, 50, 2.0, rng));
  const Rows want = exactRows(cloud, 1.0);
  CHECK(listedPairs(want) > 0);
  CHECK(listedPairs(want) < 50);
  checkEveryBuilder(cloud, 1.0, want);
}

TEST_CASE("a block across the box faces meets its ghosts on either side", "[exact_cutoff]") {
  // Owned points lie within 1.5 of the corner of the box and are stored
  // inside it, so they sit at both ends of every edge.
  const double rc = 1.3;
  const Cell cell{{13.0, 13.0, 13.0}};
  std::mt19937_64 rng(24);
  auto points = pairsAtCutoff({{5.6, 5.6, 5.6}}, rc, 200, 0.0, rng, {-2.8, -2.8, -2.8});
  // Ties and one unit in the last place either side, across the face.
  points.insert(points.end(), {{-0.5, 0.0, 0.0}, {0.8, 0.0, 0.0}, {down(0.8), 0.0, 0.0},
                               {up(0.8), 0.0, 0.0}});
  std::vector<char> owned;
  for (Vec &r : points) {
    owned.push_back(std::fabs(r[0]) < 1.5 && std::fabs(r[1]) < 1.5 && std::fabs(r[2]) < 1.5 ? 1
                                                                                          : 0);
    for (double &x : r) {
      x = x < 0.0 ? x + 13.0 : x;
    }
  }
  REQUIRE(std::count(owned.begin(), owned.end(), 1) > 10);
  REQUIRE(std::count(owned.begin(), owned.end(), 0) > 10);
  const Cloud cloud = cloudOf(cell, points);
  const Rows want = exactRows(cloud, rc);
  const auto isOwned = [&](int i, int) { return owned[static_cast<std::size_t>(i)] != 0; };
  for (const int threads : {1, 4}) {
    const Team team(threads);
    INFO("threads " << threads);
    Rows rows;
    REQUIRE(nneigh::blockWindowRows(cloud, rc, &owned, rows, false));
    CHECK(difference(rows, withSelf(kept(want, isOwned))) == "");
    REQUIRE(nneigh::blockWindowRows(cloud, rc, &owned, rows, false, true));
    CHECK(difference(rows, withSelf(want)) == "");
  }
}

TEST_CASE("an open axis takes no image", "[exact_cutoff]") {
  const double rc = 1.3;
  std::mt19937_64 rng(25);
  std::uniform_int_distribution<int> image(-3, 3);
  linkcell::PairCsr csr;
  for (const Cell &cell : {Cell{{13.0, 11.5, 17.3}}, Cell{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}}}) {
    for (unsigned int mask = 0; mask < 8; ++mask) {
      INFO("tilt " << cell.tilt[0] << ", periodic axes " << mask);
      const Axes periodic{(mask & 1U) != 0U, (mask & 2U) != 0U, (mask & 4U) != 0U};
      auto points = pairsAtCutoff(cell, rc, 150, 0.0, rng);
      for (Vec &r : points) {
        Vec n{};
        for (std::size_t d = 0; d < 3; ++d) {
          n[d] = periodic[d] ? image(rng) : 0;
        }
        r = moved(cell, r, n);
      }
      Cloud cloud = cloudOf(cell, points);
      const Rows want = exactRows(cloud, rc, periodic);
      CHECK(listedPairs(want) > 0);
      CHECK(listedPairs(want) < 150);
      const Rows half = kept(want, [](int i, int j) { return j > i; });
      for (const int threads : {1, 4}) {
        nneigh::linkcellCutoffCsr(cloud, rc, false, periodic, {}, threads, csr);
        CHECK(difference(rowsOf(csr.offsets, csr.cols), want) == "");
        nneigh::linkcellCutoffCsr(cloud, rc, true, periodic, {}, threads, csr);
        CHECK(difference(rowsOf(csr.offsets, csr.cols), half) == "");
      }
      if (mask == 0) {
        cloud.box.clear();
        cloud.boxLow.clear();
        CHECK(difference(linkcellRows(cloud, rc, periodic), want) == "");
      }
    }
  }
}

TEST_CASE("linkcell takes no part of a cell along an open axis", "[exact_cutoff]") {
  constexpr Axes kOpenC{true, true, false};
  // One pair is 2 apart inside the cell, the other 2 across its face.
  const std::vector<Vec> points = {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}, {9.0, 1.0, 1.0}};
  const Rows bonded = {{1, 2}, {0}, {0}};
  Cloud cloud = cloudOf({{10.0, 10.0, 10.0}}, points);
  for (const double edge : {0.0, 1.0e20}) {
    INFO("open edge " << edge);
    cloud.box = {10.0, 10.0, edge};
    CHECK(linkcellRows(cloud, 3.5, kOpenC) == bonded);
  }
  // Along a periodic axis an edge has to be positive.
  for (const double edge : {0.0, -10.0}) {
    INFO("periodic edge " << edge);
    cloud.box = {10.0, 10.0, edge};
    CHECK_THROWS_AS(linkcellRows(cloud, 3.5, kPeriodic), linkcell::Error);
  }

  // An atom the mask leaves out may be anywhere.
  auto more = points;
  more.push_back({5.0, 5.0, 1.0e18});
  cloud = cloudOf({{10.0, 10.0, 10.0}}, more);
  CHECK(linkcellRows(cloud, 3.5, kOpenC, {1, 1, 1, 0}) == Rows{{1, 2}, {0}, {0}, {}});

  // linkcell counts an open axis as 1 long when it decides which tilts are
  // small enough to drop. Half of this one takes the first pair inside the
  // cutoff and the second out of it.
  const double tilt = 0x1p-36;
  const Cell cell{{8.0, 8.0, 8.0}, {tilt, 4.0, 0.0}};
  cloud = cloudOf(cell, {{3.0 + 0.5 * tilt, 8.0, 1.0}, {0.0, 0.0, 1.0}});
  REQUIRE(exactRows(cloud, 3.0, kOpenC) == Rows{{1}, {0}});
  CHECK(linkcellRows(cloud, 3.0, kOpenC) == Rows{{1}, {0}});
  cloud = cloudOf(cell, {{1.0, 8.0, 1.0}, {4.0 - 0.5 * tilt, 0.0, 1.0}});
  REQUIRE(exactRows(cloud, 3.0, kOpenC) == Rows(2));
  CHECK(linkcellRows(cloud, 3.0, kOpenC) == Rows(2));

  // A pair closer than a tiny cutoff, though the sum of the two squares
  // rounds up to the square of the cutoff.
  const double rc = 0x1p-481;
  cloud = cloudOf({{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}, {down(rc), 0x1.cp-508, 0.0}});
  CHECK(linkcellRows(cloud, rc, {false, false, false}) == Rows{{1}, {0}});
}

TEST_CASE("a point that is not finite is in no row", "[exact_cutoff]") {
  const double rc = 1.3;
  std::mt19937_64 rng(26);
  for (const Cell &cell : {Cell{{13.0, 11.5, 17.3}}, Cell{{2.4, 2.5, 2.2}},
                           Cell{{13.0, 11.5, 17.3}, {3.1, -2.7, 4.4}},
                           Cell{{2.4, 2.5, 2.2}, {1.1, -0.9, 0.8}}}) {
    INFO("edge " << cell.edge[0] << ", tilt " << cell.tilt[0]);
    auto points = pairsAtCutoff(cell, rc, 150, 3.0, rng);
    points[7][0] = kNaN;
    points[20][1] = kInf;
    points[33][2] = -kInf;
    const Cloud cloud = cloudOf(cell, points);
    const Rows want = exactRows(cloud, rc);
    REQUIRE(want[7].empty());
    REQUIRE(want[20].empty());
    REQUIRE(want[33].empty());

    std::vector<int> all(points.size());
    std::iota(all.begin(), all.end(), 0);
    Rows rows;
    const bool cellList = nneigh::cellListRowsThreaded(cloud, all, rc, rows);
    CHECK(cellList == (cell.edge[0] > 10.0));
    if (cellList) {
      CHECK(difference(rows, want) == "");
    }

    std::vector<int> offsets;
    std::vector<int> cols;
    for (const int threads : kTeams) {
      const Team team(threads);
      INFO("threads " << threads);
      CHECK_FALSE(checkSearches(cloud, rc, want));
      CHECK(seams::rows::searched(cloud, nullptr, kInf, offsets, cols, false) ==
            Outcome::Unfinished);
      // An infinite cutoff takes every pair of finite points.
      REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, kInf, offsets, cols));
      CHECK(cols.size() == (points.size() - 3) * (points.size() - 4));
    }
    if (cloud.box.size() == 3) {
      CHECK(walkedRows(cloud, nullptr, kInf) == rowsOf(offsets, cols));
    }
  }
}

TEST_CASE("a window leaves out a point that is not finite", "[exact_cutoff]") {
  for (const double x : {kNaN, kInf, -kInf}) {
    INFO("x " << x);
    const Cloud cloud =
        cloudOf({{10.0, 10.0, 40.0}}, {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}, {x, 1.0, 2.0}});
    Rows rows;
    REQUIRE(nneigh::blockWindowRows(cloud, 3.5, nullptr, rows, false));
    CHECK(rows == withSelf({{1}, {0}, {}}));
    const std::vector<char> owned = {1, 0, 1};
    REQUIRE(nneigh::blockWindowRows(cloud, 3.5, &owned, rows, false));
    CHECK(rows == withSelf({{1}, {}, {}}));
    // Nothing places the window.
    const std::vector<char> lost = {0, 0, 1};
    CHECK_FALSE(nneigh::blockWindowRows(cloud, 3.5, &lost, rows, false));
  }
}

TEST_CASE("a skin list is built again when a new pair can have come in", "[exact_cutoff]") {
  // The pair is 2.4 apart across the face, then 0.96. Each point moved 0.48
  // and the edge shrank by 0.48, both less than half the skin.
  const Cloud before = cloudOf({{10.0, 10.0, 10.0}}, {{0.7, 5.0, 5.0}, {8.3, 5.0, 5.0}});
  const Cloud after = cloudOf({{9.52, 10.0, 10.0}}, {{0.22, 5.0, 5.0}, {8.78, 5.0, 5.0}});
  const Rows none(2);
  const Rows bonded = {{1}, {0}};
  REQUIRE(exactRows(before, 2.0) == none);
  REQUIRE(exactRows(after, 1.0) == bonded);

  nneigh::CutoffSkin csr(1.0, 1.0);
  REQUIRE(csr.update(before));
  CHECK(rowsOf(csr.offsets(), csr.cols()) == none);
  REQUIRE(csr.update(after));
  CHECK_FALSE(csr.lastReused());
  CHECK(rowsOf(csr.offsets(), csr.cols()) == bonded);

  nneigh::SkinNeighborList list(1.0, 1.0, 1, nneigh::BondGraph::Cutoff);
  CHECK(fromIds(list.update(before)) == withSelf(none));
  CHECK(fromIds(list.update(after)) == withSelf(bonded));
  CHECK(list.lastRebuilt());
}

TEST_CASE("a skin list is built again after a frame that left none", "[exact_cutoff]") {
  const Rows bonded = {{1}, {0}};
  const Cloud good = cloudOf({{20.0, 20.0, 20.0}}, {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}});
  Cloud noBox = good;
  noBox.box.clear();
  noBox.boxLow.clear();
  Cloud lost = good;
  lost.pts[1].y = kNaN;

  nneigh::SkinNeighborList list(3.5, 1.0, 1, nneigh::BondGraph::Cutoff);
  CHECK(fromIds(list.update(good)) == withSelf(bonded));
  for (const Cloud *bad : {&noBox, &lost}) {
    CHECK_THROWS(list.update(*bad));
    CHECK(list.bonds().empty());
    CHECK(fromIds(list.update(good)) == withSelf(bonded));
  }

  nneigh::CutoffSkin csr(3.5, 1.0);
  const auto empty = [](const nneigh::CutoffSkin &skin) {
    return skin.offsets().empty() && skin.cols().empty();
  };
  REQUIRE(csr.update(good));
  CHECK_FALSE(csr.update(noBox));
  CHECK(empty(csr));
  REQUIRE(csr.update(good));
  CHECK(rowsOf(csr.offsets(), csr.cols()) == bonded);
  REQUIRE(csr.update(lost));
  CHECK(rowsOf(csr.offsets(), csr.cols()) == Rows(2));
  REQUIRE(csr.update(good));
  CHECK(rowsOf(csr.offsets(), csr.cols()) == bonded);

  // A cell too thin for the exact test and for the reduction after it.
  nneigh::CutoffSkin thin(2.0, 0.5);
  const Cloud tilted =
      cloudOf({{10.0, 10.0, 10.0}, {1.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}, {1.5, 0.0, 0.0}});
  const Cloud needle =
      cloudOf({{10.0, 10.0, 1.0e-17}, {1.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}});
  REQUIRE(thin.update(tilted));
  CHECK(rowsOf(thin.offsets(), thin.cols()) == bonded);
  CHECK_THROWS_AS(thin.update(needle), gen::mic::RangeError);
  CHECK(empty(thin));
  REQUIRE(thin.update(tilted));
  CHECK(rowsOf(thin.offsets(), thin.cols()) == bonded);
}

TEST_CASE("a skin with too many pairs leaves the list at the cutoff", "[exact_cutoff]") {
  // Each point of the grid has six neighbours. The shell out to the skin holds
  // every pair, which is more than a 32-bit offset counts.
  constexpr int kSide = 41;
  constexpr double kStep = 0.25;
  constexpr double kEdge = kSide * kStep;
  const double rc = 0.3;
  const double skin = 9.0;
  const auto at = [](int i, int j, int k) {
    const auto wrapped = [](int n) { return (n + kSide) % kSide; };
    return (wrapped(i) * kSide + wrapped(j)) * kSide + wrapped(k);
  };
  std::vector<Vec> grid;
  Rows six;
  for (int i = 0; i < kSide; ++i) {
    for (int j = 0; j < kSide; ++j) {
      for (int k = 0; k < kSide; ++k) {
        grid.push_back({kStep * i, kStep * j, kStep * k});
        std::vector<int> row = {at(i - 1, j, k), at(i + 1, j, k), at(i, j - 1, k),
                                at(i, j + 1, k), at(i, j, k - 1), at(i, j, k + 1)};
        std::sort(row.begin(), row.end());
        six.push_back(row);
      }
    }
  }
  const Cloud crowded = cloudOf({{kEdge, kEdge, kEdge}}, grid);
  const Cloud pair = cloudOf({{kEdge, kEdge, kEdge}}, {grid[0], grid[1]});
  std::vector<int> most;
  for (int i = 0; i < crowded.nop; ++i) {
    if (i % 4 != 0) {
      most.push_back(i);
    }
  }

  const auto check = [&](const std::vector<int> *subset, bool half, const Rows &want) {
    INFO("subset " << (subset != nullptr) << ", half " << half);
    std::vector<int> offsets;
    std::vector<int> cols;
    REQUIRE_FALSE(nneigh::orthoFullCsr(crowded, subset, rc + skin, offsets, cols, half));
    nneigh::CutoffSkin list(rc, skin);
    for (int round = 0; round < 2; ++round) {
      for (int frame = 0; frame < 2; ++frame) {
        REQUIRE(list.update(crowded, subset, half));
        CHECK_FALSE(list.lastReused());
        CHECK(difference(rowsOf(list.offsets(), list.cols()), want) == "");
      }
      // A frame whose wide list fits keeps it again.
      for (const bool again : {false, true}) {
        REQUIRE(list.update(pair));
        CHECK(list.lastReused() == again);
        CHECK(rowsOf(list.offsets(), list.cols()) == Rows{{1}, {0}});
      }
    }
  };
  check(nullptr, false, six);
  check(nullptr, true, upperOf(six));
  check(&most, false, kept(six, [](int i, int j) { return i % 4 != 0 && j % 4 != 0; }));

  // Too many pairs at the cutoff as well.
  const Cloud heap = cloudOf({{4.0, 4.0, 4.0}}, std::vector<Vec>(46342, Vec{1.0, 1.0, 1.0}));
  nneigh::CutoffSkin list(3.5, 1.0);
  REQUIRE(list.update(pair));
  CHECK_FALSE(list.update(heap));
  CHECK((list.offsets().empty() && list.cols().empty()));
  REQUIRE(list.update(pair));
  CHECK(rowsOf(list.offsets(), list.cols()) == Rows{{1}, {0}});
}

TEST_CASE("a skin list holds the pairs of a new list at any scale", "[exact_cutoff]") {
  const Rows none(2);
  const Rows bonded = {{1}, {0}};
  // 2^60 is six tenths of an edge past a whole number of edges.
  for (const double tilt : {0.0, 1.0}) {
    nneigh::CutoffSkin csr(4.5, 1.0);
    nneigh::SkinNeighborList list(4.5, 1.0, 1, nneigh::BondGraph::Cutoff);
    for (const double x : {4.0, 0x1p60}) {
      INFO("tilt " << tilt << ", x " << x);
      const Cloud cloud =
          cloudOf({{10.0, 10.0, 10.0}, {tilt, 0.0, 0.0}}, {{0.0, 0.0, 0.0}, {x, 0.0, 0.0}});
      REQUIRE(csr.update(cloud));
      CHECK(rowsOf(csr.offsets(), csr.cols()) == bonded);
      CHECK(fromIds(list.update(cloud)) == withSelf(bonded));
    }
  }

  // An edge too long for linkcell's mesh.
  nneigh::CutoffSkin needle(3.5, 1.0);
  REQUIRE(needle.update(cloudOf({{1.0e17, 10.0, 10.0}}, {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}})));
  CHECK(rowsOf(needle.offsets(), needle.cols()) == bonded);

  // Moves whose squares are zero in a double.
  nneigh::CutoffSkin tiny(0x1p-540, 0x1p-540);
  for (const double apart : {2.5, 0.5}) {
    INFO("cutoffs apart " << apart);
    REQUIRE(tiny.update(cloudOf({{0x1p-530, 0x1p-530, 0x1p-530}},
                                {{0.0, 0.0, 0.0}, {apart * 0x1p-540, 0.0, 0.0}})));
    CHECK(rowsOf(tiny.offsets(), tiny.cols()) == (apart < 1.0 ? bonded : none));
  }

  // A skin below zero is none.
  const Cloud three = cloudOf({{20.0, 20.0, 20.0}}, {{1.0, 1.0, 1.0}, {4.0, 1.0, 1.0}});
  nneigh::CutoffSkin csr(3.5, -1.0);
  REQUIRE(csr.update(three));
  CHECK(rowsOf(csr.offsets(), csr.cols()) == bonded);
  nneigh::SkinNeighborList list(3.5, -1.0, 1, nneigh::BondGraph::Cutoff);
  CHECK(fromIds(list.update(three)) == withSelf(bonded));
}

TEST_CASE("a skin list refuses a frame that a new list refuses", "[exact_cutoff]") {
  // The atom is of another type, so it is in no pair. linkcell takes no frame
  // that has an atom without a place.
  Cloud cloud =
      cloudOf({{20.0, 20.0, 20.0}}, {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}, {10.0, 10.0, 10.0}});
  cloud.pts[2].type = 2;
  Cloud lost = cloud;
  lost.pts[2].y = kNaN;
  const Rows want = withSelf({{1}, {0}, {}});
  nneigh::SkinNeighborList list(3.5, 1.0, 1, nneigh::BondGraph::Cutoff);
  CHECK(fromIds(list.update(cloud)) == want);
  for (int frame = 0; frame < 2; ++frame) {
    CHECK_THROWS_AS(list.update(lost), linkcell::Error);
    CHECK(list.bonds().empty());
  }
  CHECK(fromIds(list.update(cloud)) == want);

  // No list has a cutoff of zero or less, whatever the skin adds to it.
  for (const double rc : {0.0, -1.0, -kInf, kNaN}) {
    INFO("cutoff " << rc);
    nneigh::CutoffSkin csr(rc, 3.0);
    CHECK_FALSE(csr.update(cloud));
    CHECK((csr.offsets().empty() && csr.cols().empty()));
    nneigh::SkinNeighborList none(rc, 3.0, 1, nneigh::BondGraph::Cutoff);
    CHECK_THROWS_AS(none.update(cloud), std::invalid_argument);
    CHECK(none.bonds().empty());
  }
}

TEST_CASE("a k-nearest skin list finds a pair that was outside the skin", "[exact_cutoff]") {
  // 4.6 apart is outside the list, which goes to 4.5. At 4.2 it is the
  // nearest pair.
  nneigh::SkinNeighborList one(3.5, 1.0, 1, nneigh::BondGraph::KnnMutual, 1);
  const auto three = [](double y) {
    return cloudOf({{40.0, 40.0, 40.0}},
                   {{10.0, 10.0, 10.0}, {14.4, 10.0, 10.0}, {10.0, y, 10.0}});
  };
  CHECK(fromIds(one.update(three(14.6))) == Rows{{0, 1}, {1, 0}, {2}});
  CHECK(fromIds(one.update(three(14.2))) == Rows{{0, 2}, {1}, {2, 0}});

  // A point with fewer than k candidates has room for one that comes in.
  nneigh::SkinNeighborList list(3.0, 1.0, 1);
  const auto two = [](double x) {
    return cloudOf({{20.0, 20.0, 20.0}}, {{5.0, 5.0, 5.0}, {x, 5.0, 5.0}});
  };
  CHECK(fromIds(list.update(two(9.25))) == withSelf(Rows(2)));
  CHECK(fromIds(list.update(two(8.875))) == Rows{{0, 1}, {1, 0}});

  // The third point is stored 2^40 edges out, where a double moves in steps of
  // 1/256. The first comes in from the end of the skin and is nearer to it than
  // the fourth is, by less than that.
  nneigh::SkinNeighborList away(1.0, 1.00048828125, 1, nneigh::BondGraph::KnnMutual, 1);
  const auto four = [](double x) {
    return cloudOf({{16.0, 16.0, 16.0}}, {{x, 8.0, 8.0},
                                          {13.99951171875, 9.0, 8.0},
                                          {0x1p44, 8.0, 8.0},
                                          {2.0004730224609375, 8.0, 8.0}});
  };
  CHECK(fromIds(away.update(four(13.99951171875))) == Rows{{0, 1}, {1, 0}, {2, 3}, {3, 2}});
  CHECK(fromIds(away.update(four(13.99957275390625))) == Rows{{0, 1}, {1, 0}, {2}, {3}});
}

TEST_CASE("a k-nearest skin list ranks equal distances as a new list does", "[exact_cutoff]") {
  // Points 5 and 6 are at one distance of point 4, so the lower index is the
  // nearer one. The pair 1, 2 leaves the reach of a new list between the
  // frames, which moves the later pairs up by one place.
  constexpr double kOff = 1.25 * 0x1p-27;
  const auto frame = [](double step) {
    return cloudOf({{20.0, 20.0, 20.0}}, {{1.0 - step, 15.0, 15.0},
                                          {2.0 - step, 15.0, 15.0},
                                          {3.79 + step, 15.0, 15.0},
                                          {4.79 + step, 15.0, 15.0},
                                          {5.0, 5.0, 5.0},
                                          {6.0, 5.0 + kOff, 5.0 + kOff},
                                          {4.0, 5.0 - kOff, 5.0 - kOff}});
  };
  const Rows want = {{0, 1}, {1, 0}, {2, 3}, {3, 2}, {4, 5}, {5, 4}, {6}};
  nneigh::SkinNeighborList list(1.2, 0.6, 1, nneigh::BondGraph::KnnMutual, 1);
  CHECK(fromIds(list.update(frame(0.0))) == want);
  CHECK(fromIds(list.update(frame(0.01))) == want);
  CHECK_FALSE(list.lastRebuilt());
  nneigh::SkinNeighborList fresh(1.2, 0.6, 1, nneigh::BondGraph::KnnMutual, 1);
  CHECK(fromIds(fresh.update(frame(0.01))) == want);
}

TEST_CASE("a k-nearest skin list ranks partners where rounding would", "[exact_cutoff]") {
  using nneigh::BondGraph;
  // The nearest partner of every atom, in a new list and when the frame comes
  // again. mutual has the pairs that name each other, either all of them.
  const auto check = [](const Cloud &cloud, double rc, const Rows &mutual, const Rows &either) {
    for (const auto graph : {BondGraph::KnnMutual, BondGraph::KnnUnion}) {
      INFO("graph " << nneigh::bondGraphName(graph));
      const Rows want = withSelf(graph == BondGraph::KnnMutual ? mutual : either);
      nneigh::SkinNeighborList list(rc, 1.0, 1, graph, 1);
      CHECK(fromIds(list.update(cloud)) == want);
      CHECK(fromIds(list.update(cloud)) == want);
      CHECK_FALSE(list.lastRebuilt());
    }
  };
  const Rows mutual = {{}, {2}, {1}};
  const Rows either = {{2}, {2}, {0, 1}};
  // 3.5 is 2.5 from 6 and 3.5 from 0, and 6 is 4 from the image of 0 at 10.
  // Every other x is 6 and a whole number of edges.
  for (const double tilt : {0.0, 1.0}) {
    for (const double x : {6.0, 0x1p60, -0x1p62, 0x1p100, 0x1p196}) {
      INFO("tilt " << tilt << ", x " << x);
      check(cloudOf({{10.0, 10.0, 10.0}, {tilt, 0.0, 0.0}},
                    {{0.0, 0.0, 0.0}, {x, 0.0, 0.0}, {3.5, 0.0, 0.0}}),
            4.5, mutual, either);
    }
  }
  // The same along b of a cell with an edge a too short for the reduction.
  check(cloudOf({{0x1p-60, 10.0, 10.0}, {0x1p-62, 0.0, 0.0}},
                {{0.0, 0.0, 0.0}, {0.0, 6.0, 0.0}, {0.0, 3.5, 0.0}}),
        4.5, mutual, either);
  // Along an edge on which doubles are 16 apart the first point is 18 from the
  // second and 17 from the third.
  for (const double tilt : {0.0, 1.0}) {
    INFO("tilt " << tilt);
    check(cloudOf({{1.0e17, 100.0, 100.0}, {tilt, 0.0, 0.0}},
                  {{2.0, 0.0, 0.0}, {1.0e17 - 16.0, 0.0, 0.0}, {19.0, 0.0, 0.0}}),
          40.0, {{2}, {}, {0}}, {{1, 2}, {0}, {0}});
  }
}

TEST_CASE("a skin list follows an atom that changes its type", "[exact_cutoff]") {
  const Cloud both = cloudOf({{20.0, 20.0, 20.0}}, {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}});
  Cloud one = both;
  one.pts[1].type = 2;
  nneigh::SkinNeighborList list(3.5, 1.0, 1, nneigh::BondGraph::Cutoff);
  CHECK(fromIds(list.update(one)) == withSelf(Rows(2)));
  CHECK(fromIds(list.update(both)) == withSelf({{1}, {0}}));
  CHECK(fromIds(list.update(one)) == withSelf(Rows(2)));
}

TEST_CASE("a skin list knows its atoms by their indices", "[exact_cutoff]") {
  const Cloud cloud =
      cloudOf({{20.0, 20.0, 20.0}}, {{1.0, 1.0, 1.0}, {3.0, 1.0, 1.0}, {1.0, 3.0, 1.0}});
  nneigh::CutoffSkin skin(3.5, 1.0);
  const auto listed = [&](const std::vector<int> *subset) {
    REQUIRE(skin.update(cloud, subset));
    return rowsOf(skin.offsets(), skin.cols());
  };
  std::vector<int> some = {0, 1};
  CHECK(listed(&some) == Rows{{1}, {0}, {}});
  const std::vector<int> same = some;
  CHECK(listed(&same) == Rows{{1}, {0}, {}});
  CHECK(skin.lastReused());
  // The same vector with other atoms in it.
  some = {0, 2};
  CHECK(listed(&some) == Rows{{2}, {}, {0}});
  CHECK_FALSE(skin.lastReused());
  CHECK(listed(nullptr) == Rows{{1, 2}, {0, 2}, {0, 1}});
  CHECK_FALSE(skin.lastReused());
}

namespace {

bool reused(const Cloud &before, const Cloud &after, double rc, double skin) {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  for (const auto &p : before.pts) {
    x.push_back(p.x);
    y.push_back(p.y);
    z.push_back(p.z);
  }
  const gen::FracBox cell = gen::makeFracBox(before);
  return seams::exact::skinCovers({x, y, z, cell}, after, rc, skin,
                                  [](const auto &) { return true; });
}

} // namespace

TEST_CASE("a compressed cell leaves as much of the skin as the pairs need", "[exact_cutoff]") {
  // One pair just outside the list, along the edge that shrinks. The points
  // move with the cell, then towards each other.
  const double rc = 3.5;
  const double skin = 1.0;
  const double reach = rc + skin;
  const double p = 10.0;
  const double q = p + reach * (1.0 + 1.0e-12);
  const Cloud before = cloudOf({{40.0, 40.0, 40.0}}, {{p, 5.0, 5.0}, {q, 5.0, 5.0}});
  REQUIRE(exactRows(before, reach) == Rows(2));
  for (const double strain : {0.0, 0.01, 0.1, 0.2}) {
    INFO("strain " << strain);
    const double s = 1.0 - strain;
    const double most = 0.5 * (reach * s - rc);
    const auto after = [&](double motion) {
      return cloudOf({{40.0 * s, 40.0, 40.0}},
                     {{p * s + motion, 5.0, 5.0}, {q * s - motion, 5.0, 5.0}});
    };
    CHECK(reused(before, after(most * (1.0 - 1.0e-9)), rc, skin));
    const Cloud late = after(most * (1.0 + 1.0e-9));
    CHECK(exactRows(late, rc)[0].size() == 1);
    CHECK_FALSE(reused(before, late, rc, skin));
  }
  // Points that only follow the cell keep the list.
  CHECK(reused(before, cloudOf({{38.0, 38.0, 38.0}}, {{0.95 * p, 4.75, 4.75}, {0.95 * q, 4.75, 4.75}}),
               rc, skin));
}

TEST_CASE("no strain and motion hide a pair from a list that is kept", "[exact_cutoff]") {
  const double rc = 3.5;
  const double skin = 1.0;
  std::mt19937_64 rng(27);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  std::normal_distribution<double> normal;
  int missed = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    Cell cell;
    Cell next;
    for (std::size_t d = 0; d < 3; ++d) {
      cell.edge[d] = 30.0 + 10.0 * unit(rng);
      cell.tilt[d] = trial % 2 == 0 ? 0.0 : 10.0 * unit(rng);
      next.edge[d] = cell.edge[d] * (1.0 + 0.05 * unit(rng));
      next.tilt[d] = trial % 2 == 0 ? 0.0 : cell.tilt[d] + unit(rng);
    }
    const auto carried = [&](const Vec &r) {
      Vec s{};
      s[2] = r[2] / cell.edge[2];
      s[1] = (r[1] - cell.tilt[2] * s[2]) / cell.edge[1];
      s[0] = (r[0] - cell.tilt[0] * s[1] - cell.tilt[1] * s[2]) / cell.edge[0];
      return moved(next, {}, s);
    };
    // A pair the list lacks, along the direction the strain shortens most
    // among a few tried.
    const Vec p = {10.0 * unit(rng), 10.0 * unit(rng), 10.0 * unit(rng)};
    Vec from = carried(p);
    Vec q{};
    Vec to{};
    double shortest = kInf;
    for (int k = 0; k < 32; ++k) {
      const Vec v = {normal(rng), normal(rng), normal(rng)};
      const double s = (rc + skin) * (1.0 + 1.0e-9) / std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      const Vec end = {p[0] + s * v[0], p[1] + s * v[1], p[2] + s * v[2]};
      const Vec moves = carried(end);
      const double length =
          std::sqrt((moves[0] - from[0]) * (moves[0] - from[0]) + (moves[1] - from[1]) * (moves[1] - from[1]) +
                    (moves[2] - from[2]) * (moves[2] - from[2]));
      if (length < shortest) {
        shortest = length;
        q = end;
        to = moves;
      }
    }
    // Both points close in until the pair is inside the cutoff.
    const double part = 0.5 * std::max(0.0, shortest - rc * (1.0 - 1.0e-6)) / shortest;
    for (std::size_t d = 0; d < 3; ++d) {
      const double step = part * (to[d] - from[d]);
      from[d] += step;
      to[d] -= step;
    }
    const Cloud before = cloudOf(cell, {p, q});
    const Cloud after = cloudOf(next, {from, to});
    REQUIRE(exactRows(before, rc + skin)[0].empty());
    REQUIRE(exactRows(after, rc)[0].size() == 1);
    missed += reused(before, after, rc, skin) ? 1 : 0;
  }
  CHECK(missed == 0);
}

TEST_CASE("skin lists match a new list in every frame of a moving cell", "[exact_cutoff]") {
  const double rc = 1.3;
  const double skin = 0.8;
  constexpr std::size_t kPoints = 250;
  std::mt19937_64 rng(28);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::normal_distribution<double> normal;
  for (Cell cell : {Cell{{9.0, 8.0, 10.0}}, Cell{{9.0, 8.0, 10.0}, {2.0, -1.5, 3.0}}}) {
    const bool tilted = cell.tilt[0] != 0.0;
    INFO("tilted " << tilted);
    std::vector<Vec> s(kPoints);
    std::vector<Vec> images(kPoints);
    for (Vec &r : s) {
      r = {unit(rng), unit(rng), unit(rng)};
    }
    nneigh::CutoffSkin csr(rc, skin);
    nneigh::SkinNeighborList list(rc, skin, 1, nneigh::BondGraph::Cutoff);
    // The two nearest of a point lie well inside this wider skin.
    nneigh::SkinNeighborList mutual(rc, 1.2, 1, nneigh::BondGraph::KnnMutual, 2);
    nneigh::SkinNeighborList either(rc, 1.2, 1, nneigh::BondGraph::KnnUnion, 2);
    int csrReused = 0;
    int listReused = 0;
    int nearestReused = 0;
    constexpr int kFrames = 60;
    for (int frame = 0; frame < kFrames; ++frame) {
      INFO("frame " << frame);
      for (std::size_t d = 0; d < 3; ++d) {
        cell.edge[d] *= 1.0 + 0.002 * normal(rng);
        cell.tilt[d] += tilted ? 0.01 * normal(rng) : 0.0;
      }
      const Vec origin = {0.1 * frame, -0.2 * frame, 0.0};
      std::vector<Vec> points;
      for (std::size_t i = 0; i < kPoints; ++i) {
        for (double &x : s[i]) {
          x += 0.003 * normal(rng);
        }
        points.push_back(moved(cell, moved(cell, origin, s[i]), images[i]));
      }
      // A point that leaves the box comes back on the other side.
      Vec &jump = images[static_cast<std::size_t>(frame)];
      jump[static_cast<std::size_t>(frame % 3)] += frame % 2 == 0 ? 1.0 : -1.0;
      const Cloud cloud = cloudOf(cell, points, origin);
      const Rows want = exactRows(cloud, rc);
      REQUIRE(csr.update(cloud));
      CHECK(difference(rowsOf(csr.offsets(), csr.cols()), want) == "");
      csrReused += csr.lastReused() ? 1 : 0;
      CHECK(difference(fromIds(list.update(cloud)), withSelf(want)) == "");
      listReused += list.lastRebuilt() ? 0 : 1;
      for (nneigh::SkinNeighborList *nearest : {&mutual, &either}) {
        nneigh::SkinNeighborList fresh(rc, 1.2, 1, nearest->graph(), 2);
        CHECK(difference(nearest->update(cloud), fresh.update(cloud)) == "");
        nearestReused += nearest->lastRebuilt() ? 0 : 1;
      }
    }
    CHECK(csrReused > kFrames / 2);
    CHECK(csrReused < kFrames - 1);
    CHECK(listReused == csrReused);
    CHECK(nearestReused > 0);
    CHECK(nearestReused < 2 * (kFrames - 1));
  }
}
