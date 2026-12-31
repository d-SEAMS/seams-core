// The cutoff neighbour list, local Steinhardt q_l, the ring census, CHILL
// and CHILL+, the shell match, rings with their symmetry codes, cages,
// prisms, the monolayer census, the 2D RDF, Voronoi and radical cells and
// the k-nearest graph at one, two, four and eight OpenMP threads. Every
// width must return the one-thread arrays exactly: the same CSR entries in
// the same order, the same labels, rings and counts, and the same
// floating-point bits.

#include <catch2/catch_test_macros.hpp>

#include <bop.hpp>
#include <cage_affiliation.hpp>
#include <cutoff_rows.hpp>
#include <euclidean_mic.hpp>
#include <franzblau.hpp>
#include <harmonic_arithmetic.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>
#include <rdf2d.hpp>
#include <seams.h>
#include <seams_c_api.h>
#include <team_sizes.hpp>
#include <topo_bulk.hpp>
#include <topo_one_dim.hpp>

#include "ice_ic.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <memory>
#include <thread>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

constexpr int kWidths[] = {1, 2, 4, 8};

// The library narrows a call's team when the machine looks contended, and
// meson runs these tests beside others. Every width below must be the
// width asked for.
const bool kFixedWidth = setenv("SEAMS_FAIR_WIDTH", "0", 1) == 0;

struct Width {
  int saved = 1;
  explicit Width(int n) {
#ifdef SEAMS_HAS_OPENMP
    saved = omp_get_max_threads();
    omp_set_dynamic(0);
    omp_set_num_threads(n);
#else
    (void)n;
#endif
  }
  ~Width() {
#ifdef SEAMS_HAS_OPENMP
    omp_set_num_threads(saved);
#endif
  }
  Width(const Width &) = delete;
  Width &operator=(const Width &) = delete;
};

struct Lcg {
  std::uint64_t s;
  explicit Lcg(std::uint64_t seed) : s(seed) {}
  double next() {
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(s >> 11) * (1.0 / 9007199254740992.0);
  }
};

// Uniform points in an orthorhombic box. A tenth of them sit one box
// length outside, so the list has to wrap them.
Cloud randomCloud(int n, double lx, double ly, double lz, std::uint64_t seed) {
  Cloud cloud;
  Lcg rng(seed);
  cloud.nop = n;
  cloud.currentFrame = 1;
  cloud.box = {lx, ly, lz};
  cloud.boxLow = {-1.5, 0.25, 0.0};
  cloud.pts.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    auto &p = cloud.pts[static_cast<std::size_t>(i)];
    p.x = cloud.boxLow[0] + rng.next() * lx;
    p.y = cloud.boxLow[1] + rng.next() * ly;
    p.z = cloud.boxLow[2] + rng.next() * lz;
    if (i % 10 == 3) {
      p.x += lx;
      p.z -= lz;
    }
    p.type = 1;
    p.atomID = i + 1;
    p.molID = i + 1;
  }
  return cloud;
}

Cloud jittered(Cloud cloud, double amplitude, std::uint64_t seed) {
  Lcg rng(seed);
  for (auto &p : cloud.pts) {
    p.x += (rng.next() - 0.5) * amplitude;
    p.y += (rng.next() - 0.5) * amplitude;
    p.z += (rng.next() - 0.5) * amplitude;
  }
  return cloud;
}

struct Csr {
  bool ok = false;
  std::vector<int> offsets;
  std::vector<int> cols;
};

// Which search makes a list: the one that orthoFullCsr begins with, the
// engine's walk, the same walk cell by cell, or linkcell.
enum class By { Choice, Walk, Cells, Linkcell };
constexpr By kSearches[] = {By::Choice, By::Walk, By::Cells, By::Linkcell};

Csr csrAt(int width, const Cloud &cloud, const std::vector<int> *subset, double rc,
          bool half = false, By by = By::Choice) {
  const Width team(width);
  Csr out;
  switch (by) {
  case By::Choice:
    out.ok = nneigh::orthoFullCsr(cloud, subset, rc, out.offsets, out.cols, half);
    break;
  case By::Linkcell:
    out.ok = seams::rows::searched(cloud, subset, rc, out.offsets, out.cols, half) ==
             seams::rows::Outcome::Listed;
    break;
  case By::Walk:
  case By::Cells:
    out.ok = seams::rows::walked(cloud, subset, rc, out.offsets, out.cols, half, by == By::Cells) ==
             seams::rows::Outcome::Listed;
    break;
  }
  return out;
}

// Every pair in the nearest image, rows ascending. Valid while the box is
// at least twice the cutoff on every axis.
Csr bruteCsr(const Cloud &cloud, const std::vector<int> *subset, double rc, bool half) {
  const int n = cloud.nop;
  std::vector<char> in(static_cast<std::size_t>(n), subset == nullptr ? 1 : 0);
  if (subset != nullptr) {
    for (const int id : *subset) {
      in[static_cast<std::size_t>(id)] = 1;
    }
  }
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(n));
  const double l[3] = {cloud.box[0], cloud.box[1], cloud.box[2]};
  for (int i = 0; i < n; ++i) {
    if (!in[static_cast<std::size_t>(i)]) {
      continue;
    }
    const auto &a = cloud.pts[static_cast<std::size_t>(i)];
    for (int j = 0; j < n; ++j) {
      if (j == i || !in[static_cast<std::size_t>(j)] || (half && j < i)) {
        continue;
      }
      const auto &b = cloud.pts[static_cast<std::size_t>(j)];
      double d[3] = {a.x - b.x, a.y - b.y, a.z - b.z};
      double d2 = 0.0;
      for (int k = 0; k < 3; ++k) {
        d[k] -= l[k] * std::round(d[k] / l[k]);
        d2 += d[k] * d[k];
      }
      if (d2 < rc * rc) {
        rows[static_cast<std::size_t>(i)].push_back(j);
      }
    }
  }
  Csr out;
  out.ok = true;
  out.offsets.assign(static_cast<std::size_t>(n) + 1, 0);
  for (int i = 0; i < n; ++i) {
    out.offsets[static_cast<std::size_t>(i) + 1] =
        out.offsets[static_cast<std::size_t>(i)] +
        static_cast<int>(rows[static_cast<std::size_t>(i)].size());
    out.cols.insert(out.cols.end(), rows[static_cast<std::size_t>(i)].begin(),
                    rows[static_cast<std::size_t>(i)].end());
  }
  return out;
}

void requireSameCsr(const Csr &got, const Csr &want) {
  REQUIRE(got.ok == want.ok);
  REQUIRE(got.offsets == want.offsets);
  REQUIRE(got.cols == want.cols);
}

// The rows that every search has to give at this width.
void requireEverySearch(int width, const Cloud &cloud, const std::vector<int> *subset, double rc,
                        bool half, const Csr &want) {
  for (const By by : kSearches) {
    INFO("width " << width << " half " << half << " search " << static_cast<int>(by));
    requireSameCsr(csrAt(width, cloud, subset, rc, half, by), want);
  }
}

// One list for every width and every search, full and half.
void requireWidthInvariant(const Cloud &cloud, const std::vector<int> *subset, double rc) {
  for (const bool half : {false, true}) {
    const Csr want = csrAt(1, cloud, subset, rc, half);
    REQUIRE(want.ok);
    for (const int width : kWidths) {
      requireEverySearch(width, cloud, subset, rc, half, want);
    }
  }
}

std::vector<int> everyThird(int n) {
  std::vector<int> subset;
  for (int i = 1; i < n; i += 3) {
    subset.push_back(i);
  }
  return subset;
}

chill::SteinhardtQl qlAt(int width, const Cloud &cloud, double rc, int l, int typeI,
                         bool average) {
  const Width team(width);
  return chill::steinhardtQlCutoff(cloud, rc, l, typeI, average);
}

void requireSameBits(const std::vector<double> &got, const std::vector<double> &want) {
  REQUIRE(got.size() == want.size());
  for (std::size_t i = 0; i < want.size(); ++i) {
    INFO("atom " << i);
    REQUIRE(std::memcmp(&got[i], &want[i], sizeof(double)) == 0);
  }
}

std::vector<double> flatXyz(const Cloud &cloud) {
  std::vector<double> xyz;
  xyz.reserve(static_cast<std::size_t>(cloud.nop) * 3);
  for (const auto &p : cloud.pts) {
    xyz.push_back(p.x);
    xyz.push_back(p.y);
    xyz.push_back(p.z);
  }
  return xyz;
}

std::vector<double> box9Of(const Cloud &cloud) {
  return {cloud.boxLow[0], cloud.boxLow[1], cloud.boxLow[2], cloud.box[0], cloud.box[1],
          cloud.box[2], 0.0,             0.0,             0.0};
}

// Honeycomb sheets stacked straight up, 2.75 A bonds in and between the
// sheets. Each hexagon and each square between two sheets is a prism face
// or base, and no other pair is inside 3.5 A.
Cloud stackedHoneycomb(int nx, int ny, int nz) {
  const double bond = 2.75;
  const double a = bond * std::sqrt(3.0);
  const double basis[4][2] = {
      {0.0, 0.0}, {0.5 * a, 0.5 * bond}, {0.5 * a, 1.5 * bond}, {0.0, 2.0 * bond}};
  Cloud cloud;
  cloud.currentFrame = 1;
  cloud.box = {nx * a, ny * 3.0 * bond, nz * bond};
  cloud.boxLow = {0.0, 0.0, 0.0};
  for (int iz = 0; iz < nz; ++iz) {
    for (int ix = 0; ix < nx; ++ix) {
      for (int iy = 0; iy < ny; ++iy) {
        for (const auto &site : basis) {
          molSys::Point<double> point;
          point.x = ix * a + site[0];
          point.y = iy * 3.0 * bond + site[1];
          point.z = iz * bond;
          point.type = 1;
          point.atomID = static_cast<int>(cloud.pts.size()) + 1;
          point.molID = point.atomID;
          cloud.idIndexMap[point.atomID] = static_cast<int>(cloud.pts.size());
          cloud.pts.push_back(point);
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  return cloud;
}

std::vector<std::vector<int>> indexRows(const Cloud &cloud, double rc) {
  return nneigh::neighbourListByIndex(cloud, nneigh::neighListO(rc, cloud, 1));
}

std::vector<std::vector<int>> ofSize(const std::vector<std::vector<int>> &rings,
                                     std::size_t size) {
  std::vector<std::vector<int>> out;
  for (const auto &ring : rings) {
    if (ring.size() == size) {
      out.push_back(ring);
    }
  }
  return out;
}

// One frame handle of the stable C API.
struct System {
  seams_system *handle = seams_system_create();
  explicit System(const Cloud &cloud, const std::vector<int> *types = nullptr) {
    set(cloud, types);
  }
  ~System() { seams_system_destroy(handle); }
  System(const System &) = delete;
  System &operator=(const System &) = delete;
  void set(const Cloud &cloud, const std::vector<int> *types = nullptr) {
    const auto xyz = flatXyz(cloud);
    REQUIRE(seams_system_set_ortho(handle, xyz.data(), cloud.nop, cloud.boxLow[0],
                                   cloud.boxLow[1], cloud.boxLow[2], cloud.box[0],
                                   cloud.box[1], cloud.box[2],
                                   types == nullptr ? nullptr : types->data(),
                                   nullptr) == SEAMS_OK);
  }
};

struct Labels {
  std::vector<int> labels;
  std::vector<int> counts;
  bool operator==(const Labels &) const = default;
};

enum class Chill { published, ovito, plusPublished, plusOvito };

Labels chillOf(seams_system *sys, int n, Chill kind, int type) {
  Labels out;
  out.labels.assign(static_cast<std::size_t>(n), -7);
  out.counts.assign(9, -1);
  const int rule = (kind == Chill::ovito || kind == Chill::plusOvito) ? SEAMS_CHILL_OVITO
                                                                      : SEAMS_CHILL_PUBLISHED;
  if (kind == Chill::plusPublished || kind == Chill::plusOvito) {
    REQUIRE(seams_chill_plus(sys, 3.5, type, SEAMS_GRAPH_CUTOFF, rule, out.labels.data(),
                             out.counts.data()) == SEAMS_OK);
  } else {
    REQUIRE(seams_chill(sys, 3.5, type, SEAMS_GRAPH_CUTOFF, rule, out.labels.data(),
                        out.labels.size(), out.counts.data()) == SEAMS_OK);
  }
  return out;
}

struct RingSet {
  std::vector<int> sizes;
  std::vector<int> symmetry;
  std::vector<int> vertices;
  std::vector<int> histogram;
  bool operator==(const RingSet &) const = default;
};

RingSet ringsOf(seams_system *sys, int type) {
  seams_rings *rings = nullptr;
  REQUIRE(seams_rings_find(sys, 3.5, type, SEAMS_GRAPH_CUTOFF, 6, &rings) == SEAMS_OK);
  const int count = seams_rings_count(rings);
  RingSet out;
  out.sizes.assign(static_cast<std::size_t>(count), -1);
  out.symmetry.assign(static_cast<std::size_t>(count), -9);
  REQUIRE(seams_rings_labels(rings, out.sizes.data(), out.symmetry.data()) == SEAMS_OK);
  out.histogram.assign(7, -1);
  REQUIRE(seams_rings_histogram(rings, out.histogram.data(), 7) == SEAMS_OK);
  int atoms[16];
  for (int i = 0; i < count; ++i) {
    std::size_t got = 0;
    REQUIRE(seams_rings_vertices(rings, i, atoms, 16, &got) == SEAMS_OK);
    out.vertices.insert(out.vertices.end(), atoms, atoms + got);
  }
  seams_rings_destroy(rings);
  return out;
}

struct CageSet {
  std::vector<int> counts;
  std::vector<int> perAtom;
  bool operator==(const CageSet &) const = default;
};

CageSet cagesOf(seams_system *sys, int n, int type) {
  seams_cage_set *cages = nullptr;
  REQUIRE(seams_cages_find(sys, 3.5, type, SEAMS_GRAPH_CUTOFF, 4, 0, &cages) == SEAMS_OK);
  CageSet out;
  out.counts.assign(4, -1);
  REQUIRE(seams_cages_counts(cages, &out.counts[0], &out.counts[1], &out.counts[2],
                             &out.counts[3]) == SEAMS_OK);
  out.perAtom.assign(static_cast<std::size_t>(n), -1);
  REQUIRE(seams_cages_labels(cages, out.perAtom.data(), out.perAtom.size()) == SEAMS_OK);
  seams_cages_destroy(cages);
  return out;
}

std::vector<int> prismsOf(seams_system *sys, int type) {
  std::vector<int> perfect(7, -1);
  std::vector<int> imperfect(7, -1);
  REQUIRE(seams_prisms(sys, 3.5, type, perfect.data(), imperfect.data(), 7) == SEAMS_OK);
  perfect.insert(perfect.end(), imperfect.begin(), imperfect.end());
  return perfect;
}

std::vector<int> monolayerOf(seams_system *sys, const Cloud &cloud, int type) {
  std::vector<int> counts(7, -1);
  REQUIRE(seams_monolayer(sys, 3.5, type, 6, cloud.box[0] * cloud.box[1], counts.data(),
                          counts.size()) == SEAMS_OK);
  return counts;
}

int distinctLabels(const std::vector<int> &labels) {
  std::vector<int> seen(labels);
  std::sort(seen.begin(), seen.end());
  return static_cast<int>(std::unique(seen.begin(), seen.end()) - seen.begin());
}

// Every type-2 atom is a fifth of the frame, so a species filter drops
// atoms from the middle of the arrays.
std::vector<int> everyFifthType2(int n) {
  std::vector<int> types(static_cast<std::size_t>(n), 1);
  for (int i = 2; i < n; i += 5) {
    types[static_cast<std::size_t>(i)] = 2;
  }
  return types;
}

} // namespace

TEST_CASE("the cutoff CSR of ice Ic is the same at every width", "[thread_invariance]") {
  const Cloud ice = iceIc(13824);
  REQUIRE(ice.nop == 13824);
  requireWidthInvariant(ice, nullptr, 3.5);
  const Cloud warm = jittered(ice, 0.6, 7);
  requireWidthInvariant(warm, nullptr, 3.5);
  const auto subset = everyThird(warm.nop);
  requireWidthInvariant(warm, &subset, 3.5);
}

TEST_CASE("the cutoff CSR of a random liquid is the same at every width and matches "
          "brute force",
          "[thread_invariance]") {
  const Cloud liquid = randomCloud(6000, 56.0, 57.0, 58.0, 11);
  requireWidthInvariant(liquid, nullptr, 3.5);
  const auto subset = everyThird(liquid.nop);
  requireWidthInvariant(liquid, &subset, 3.5);
  for (const bool half : {false, true}) {
    requireSameCsr(csrAt(8, liquid, nullptr, 3.5, half), bruteCsr(liquid, nullptr, 3.5, half));
    requireSameCsr(csrAt(8, liquid, &subset, 3.5, half), bruteCsr(liquid, &subset, 3.5, half));
  }
}

TEST_CASE("two cells along one axis give the same CSR at every width", "[thread_invariance]") {
  // Two cells reach the same neighbour column through both images.
  const Cloud flatZ = randomCloud(4096, 60.0, 61.0, 8.0, 21);
  const Cloud flatY = randomCloud(4096, 60.0, 8.0, 61.0, 22);
  const Cloud flatX = randomCloud(4096, 8.0, 60.0, 61.0, 23);
  for (const Cloud *cloud : {&flatZ, &flatY, &flatX}) {
    requireWidthInvariant(*cloud, nullptr, 3.5);
    requireSameCsr(csrAt(8, *cloud, nullptr, 3.5), bruteCsr(*cloud, nullptr, 3.5, false));
  }
}

TEST_CASE("rows that one walk does not hold give the same CSR at every width",
          "[thread_invariance]") {
  // About 64 neighbours inside 7.9 A of ice Ic.
  const Cloud ice = jittered(iceIc(13824), 0.4, 5);
  requireWidthInvariant(ice, nullptr, 7.9);
  const Cloud dense = randomCloud(3000, 20.0, 21.0, 22.0, 31);
  requireWidthInvariant(dense, nullptr, 6.5);
  requireSameCsr(csrAt(8, dense, nullptr, 6.5), bruteCsr(dense, nullptr, 6.5, false));
}

TEST_CASE("a small frame and a tilted box give the same CSR at every width",
          "[thread_invariance]") {
  const Cloud small = randomCloud(300, 12.0, 13.0, 14.0, 41);
  requireWidthInvariant(small, nullptr, 3.5);
  requireSameCsr(csrAt(4, small, nullptr, 3.5), bruteCsr(small, nullptr, 3.5, false));
  Cloud tilted = jittered(iceIc(4096), 0.3, 9);
  tilted.box = {tilted.box[0], tilted.box[1], tilted.box[2], 1.5, 0.0, 0.0};
  requireWidthInvariant(tilted, nullptr, 3.5);
}

TEST_CASE("local q4 and q6 keep every bit at every width", "[thread_invariance]") {
  const Cloud warm = jittered(iceIc(13824), 0.6, 3);
  const Cloud liquid = randomCloud(6000, 56.0, 57.0, 58.0, 13);
  for (const Cloud *cloud : {&warm, &liquid}) {
    for (const int l : {3, 4, 6}) {
      const auto serial = qlAt(1, *cloud, 3.5, l, 1, false);
      REQUIRE(serial.ql.size() == static_cast<std::size_t>(cloud->nop));
      for (const int width : kWidths) {
        if (width == 1) {
          continue;
        }
        INFO("l " << l << " width " << width);
        const auto got = qlAt(width, *cloud, 3.5, l, 1, false);
        requireSameBits(got.ql, serial.ql);
        requireSameBits(got.qlBar, serial.qlBar);
      }
    }
  }
}

TEST_CASE("a cutoff q_l whose list throws leaves the caller's width", "[thread_invariance]") {
  // The cell is too thin for the image search, so the list reports a range error.
  Cloud needle;
  REQUIRE(nneigh::setBoxFromLammpsEdges(needle, 0.0, 0.0, 0.0, 10.0, 10.0, 1.0e-17, 1.0, 0.0,
                                        0.0));
  needle.currentFrame = 1;
  needle.nop = 2;
  needle.pts.resize(2);
  for (int i = 0; i < 2; ++i) {
    auto &p = needle.pts[static_cast<std::size_t>(i)];
    p.x = 3.0 * i;
    p.type = 1;
    p.atomID = i + 1;
    p.molID = i + 1;
  }
  for (const int width : kWidths) {
    INFO("width " << width);
    const Width team(width);
    for (const int l : {4, 6}) {
      INFO("l " << l);
      REQUIRE_THROWS_AS(chill::steinhardtQlCutoff(needle, 2.0, l, 1, true),
                        gen::mic::RangeError);
#ifdef SEAMS_HAS_OPENMP
      REQUIRE(omp_get_max_threads() == width);
#endif
    }
  }
}

TEST_CASE("averaged q6 and a mixed-type q4 keep every bit at every width",
          "[thread_invariance]") {
  Cloud mixed = jittered(iceIc(13824), 0.6, 4);
  for (int i = 0; i < mixed.nop; i += 5) {
    mixed.pts[static_cast<std::size_t>(i)].type = 2;
  }
  const auto serial6 = qlAt(1, mixed, 3.5, 6, 1, true);
  const auto serial4 = qlAt(1, mixed, 3.5, 4, 1, false);
  for (const int width : kWidths) {
    if (width == 1) {
      continue;
    }
    INFO("width " << width);
    const auto got6 = qlAt(width, mixed, 3.5, 6, 1, true);
    requireSameBits(got6.ql, serial6.ql);
    requireSameBits(got6.qlBar, serial6.qlBar);
    const auto got4 = qlAt(width, mixed, 3.5, 4, 1, false);
    requireSameBits(got4.ql, serial4.ql);
  }
}

TEST_CASE("the C API CSR, q_l and ring census are the same at every width",
          "[thread_invariance][c_api]") {
  const Cloud warm = jittered(iceIc(13824), 0.5, 8);
  const auto xyz = flatXyz(warm);
  const auto box9 = box9Of(warm);
  const int n = warm.nop;

  const Csr direct = csrAt(1, warm, nullptr, 3.5);
  std::vector<int> wantCounts(7, 0);
  for (const auto &ring : primitive::ringNetwork(direct.offsets, direct.cols, 6)) {
    if (ring.size() < wantCounts.size()) {
      wantCounts[ring.size()] += 1;
    }
  }
  REQUIRE(wantCounts[6] > 0);

  const auto serialQl4 = qlAt(1, warm, 3.5, 4, 1, false).ql;
  std::vector<double> serialQ4;
  std::vector<double> serialQ6;
  for (const int width : kWidths) {
    INFO("width " << width);
    const Width team(width);
    std::vector<int> offsets(static_cast<std::size_t>(n) + 1, -1);
    std::vector<int> cols(direct.cols.size() + 16, -1);
    int nCols = -1;
    REQUIRE(seams_cutoff_csr(xyz.data(), n, box9.data(), 3.5, offsets.data(), cols.data(),
                             static_cast<int>(cols.size()), &nCols) == 0);
    REQUIRE(nCols == static_cast<int>(direct.cols.size()));
    cols.resize(static_cast<std::size_t>(nCols));
    REQUIRE(offsets == direct.offsets);
    REQUIRE(cols == direct.cols);

    std::vector<double> q4(static_cast<std::size_t>(n), -1.0);
    std::vector<double> q6(static_cast<std::size_t>(n), -1.0);
    REQUIRE(seams_ql_cutoff(xyz.data(), n, box9.data(), 3.5, 4, q4.data()) == 0);
    REQUIRE(seams_ql_cutoff(xyz.data(), n, box9.data(), 3.5, 6, q6.data()) == 0);
    if (width == 1) {
      serialQ4 = q4;
      serialQ6 = q6;
      requireSameBits(q4, serialQl4);
      continue;
    }
    requireSameBits(q4, serialQ4);
    requireSameBits(q6, serialQ6);

    std::vector<int> counts(7, -1);
    REQUIRE(seams_primitive_rings(xyz.data(), n, box9.data(), 3.5, 6, counts.data(),
                                  static_cast<int>(counts.size())) == 0);
    REQUIRE(counts == wantCounts);
    std::vector<int> sized(7, -1);
    primitive::ringSizeCounts(direct.offsets, direct.cols, 6, sized.data(),
                              static_cast<int>(sized.size()));
    REQUIRE(sized == wantCounts);
  }
}

TEST_CASE("the C API reuses its frame buffers across frames of different sizes",
          "[thread_invariance][c_api]") {
  const Cloud big = jittered(iceIc(13824), 0.5, 12);
  const Cloud small = randomCloud(2500, 30.0, 31.0, 32.0, 17);
  const Cloud other = jittered(iceIc(4096), 0.5, 19);
  for (const Cloud *cloud : {&big, &small, &other, &big}) {
    const auto xyz = flatXyz(*cloud);
    const auto box9 = box9Of(*cloud);
    const int n = cloud->nop;
    const Cloud &fresh = *cloud;
    const Csr want = csrAt(8, fresh, nullptr, 3.5);
    std::vector<int> offsets(static_cast<std::size_t>(n) + 1, -1);
    int nCols = -1;
    REQUIRE(seams_cutoff_csr(xyz.data(), n, box9.data(), 3.5, offsets.data(), nullptr, 0,
                             &nCols) == 0);
    REQUIRE(nCols == static_cast<int>(want.cols.size()));
    std::vector<int> cols(static_cast<std::size_t>(nCols), -1);
    REQUIRE(seams_cutoff_csr(xyz.data(), n, box9.data(), 3.5, offsets.data(), cols.data(),
                             nCols, &nCols) == 0);
    REQUIRE(offsets == want.offsets);
    REQUIRE(cols == want.cols);
    std::vector<double> q6(static_cast<std::size_t>(n), -1.0);
    REQUIRE(seams_ql_cutoff(xyz.data(), n, box9.data(), 3.5, 6, q6.data()) == 0);
    requireSameBits(q6, qlAt(8, fresh, 3.5, 6, 1, false).ql);
  }
}

TEST_CASE("CHILL and CHILL+ labels and counts are the same at every width",
          "[thread_invariance][c_api]") {
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 21);
  const auto types = everyFifthType2(warm.nop);
  System plain(warm);
  System mixed(warm, &types);
  for (const Chill kind : {Chill::published, Chill::ovito, Chill::plusPublished,
                           Chill::plusOvito}) {
    for (const auto &[sys, type] : {std::pair{plain.handle, 0}, std::pair{mixed.handle, 1}}) {
      Labels serial;
      {
        const Width team(1);
        serial = chillOf(sys, warm.nop, kind, type);
      }
      REQUIRE(distinctLabels(serial.labels) >= 2);
      for (const int width : kWidths) {
        if (width == 1) {
          continue;
        }
        INFO("kind " << static_cast<int>(kind) << " type " << type << " width " << width);
        const Width team(width);
        REQUIRE(chillOf(sys, warm.nop, kind, type) == serial);
      }
    }
  }
}

TEST_CASE("CHILL and CHILL+ bonds are the same on both sides of the size that starts a team",
          "[thread_invariance]") {
  using seams::product::Mode;
  using seams::product::Reduction;
  struct Frame {
    Cloud cloud;
    std::vector<std::vector<int>> rows;
  };
  std::vector<Frame> frames;
  for (const int cells : {5, 6, 7, 10, 11, 12, 13}) {
    Cloud cloud = jittered(iceIc(8 * cells * cells * cells), 0.8, 26);
    auto rows = nneigh::neighListO(3.5, cloud, 1);
    frames.push_back({std::move(cloud), std::move(rows)});
  }
  // Every bond with the bits of its correlation, then the ice type.
  const auto bondsOf = [](const Frame &frame, int width, bool plus) {
    const Width team(width);
    Cloud cloud = frame.cloud;
    if (plus) {
      chill::getCorrelPlus(cloud, frame.rows, false);
      chill::getIceTypePlusNoPrint(cloud, frame.rows, false);
    } else {
      chill::getCorrel(cloud, frame.rows, false);
      chill::getIceTypeNoPrint(cloud, frame.rows, false);
    }
    std::vector<std::uint64_t> out;
    for (const auto &p : cloud.pts) {
      for (const auto &bond : p.c_ij) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &bond.c_value, sizeof bits);
        out.push_back(bits);
        out.push_back(static_cast<std::uint64_t>(bond.classifier));
      }
      out.push_back(static_cast<std::uint64_t>(p.iceType));
    }
    return out;
  };
  struct Restore {
    Mode mode = seams::product::mode();
    Reduction sum = seams::product::reduction();
    ~Restore() {
      seams::product::setMode(mode);
      seams::product::setReduction(sum);
    }
  } const restore;
  for (const Mode mode : {Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII, Mode::Repro}) {
    for (const Reduction sum :
         {Reduction::Left, Reduction::Pairwise, Reduction::Neumaier, Reduction::Repro}) {
      seams::product::setMode(mode);
      seams::product::setReduction(sum);
      const int from = seams::harmonics::bondTeamAtoms(mode, sum);
      const auto above = std::find_if(frames.begin(), frames.end(),
                                      [from](const Frame &f) { return f.cloud.nop >= from; });
      REQUIRE(above != frames.begin());
      REQUIRE(above != frames.end());
      for (const Frame *frame : {&*(above - 1), &*above}) {
        for (const bool plus : {false, true}) {
          const auto serial = bondsOf(*frame, 1, plus);
          REQUIRE(serial.size() > static_cast<std::size_t>(5 * frame->cloud.nop));
          for (const int width : kWidths) {
            INFO(seams::product::modeName(mode)
                 << " " << seams::product::reductionName(sum) << ", " << frame->cloud.nop
                 << " atoms, width " << width << (plus ? ", CHILL+" : ", CHILL"));
            REQUIRE(bondsOf(*frame, width, plus) == serial);
          }
        }
      }
    }
  }
}

TEST_CASE("k-nearest rows and q_l are the same on both sides of the size that starts a team",
          "[thread_invariance]") {
  using seams::product::Mode;
  using seams::product::Reduction;
  REQUIRE(kFixedWidth);
  struct Frame {
    Cloud cloud;
    std::vector<std::vector<int>> rows;
  };
  std::vector<Frame> frames;
  const auto add = [&frames](Cloud cloud) {
    cloud = jittered(std::move(cloud), 0.8, 27);
    auto rows = nneigh::neighListO(3.5, cloud, 1);
    frames.push_back({std::move(cloud), std::move(rows)});
  };
  // Half of the smallest crystal and five whole ones.
  Cloud half = iceIc(64);
  half.nop = 32;
  half.pts.resize(32);
  for (int id = 33; id <= 64; ++id) {
    half.idIndexMap.erase(id);
  }
  add(std::move(half));
  for (const int cells : {2, 3, 4, 5, 6}) {
    add(iceIc(8 * cells * cells * cells));
  }
  // The largest frame that stays on the calling thread and the next one.
  const auto aroundTheSize = [&frames](const auto &alone) {
    const auto above = std::find_if(frames.begin(), frames.end(),
                                    [&alone](const Frame &frame) { return !alone(frame); });
    REQUIRE(above != frames.begin());
    REQUIRE(above != frames.end());
    return std::array<const Frame *, 2>{&*(above - 1), &*above};
  };
  for (const int k : {4, 12}) {
    const auto alone = [k](const Frame &frame) {
      return seams::solo::nearest({frame.cloud}, k);
    };
    for (const Frame *frame : aroundTheSize(alone)) {
      const auto rowsAt = [&](int width) {
        const Width team(width);
        return nneigh::kNearestNeighbourList(frame->cloud, k, 5.0, 1, true);
      };
      const auto serial = rowsAt(1);
      REQUIRE(serial.size() == frame->rows.size());
      for (const int width : kWidths) {
        INFO(k << " neighbours, " << frame->cloud.nop << " atoms, width " << width);
        REQUIRE(rowsAt(width) == serial);
      }
    }
  }
  struct Restore {
    Mode mode = seams::product::mode();
    Reduction sum = seams::product::reduction();
    ~Restore() {
      seams::product::setMode(mode);
      seams::product::setReduction(sum);
    }
  } const restore;
  for (const Mode mode : {Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII, Mode::Repro}) {
    for (const Reduction sum :
         {Reduction::Left, Reduction::Pairwise, Reduction::Neumaier, Reduction::Repro}) {
      seams::product::setMode(mode);
      seams::product::setReduction(sum);
      for (const int l : {3, 4, 6, 8, 12}) {
        const auto alone = [](const Frame &frame) {
          return seams::solo::orderRows(frame.rows);
        };
        for (const Frame *frame : aroundTheSize(alone)) {
          const auto orderAt = [&](int width) {
            const Width team(width);
            return chill::steinhardtQl(frame->cloud, frame->rows, l);
          };
          const auto serial = orderAt(1);
          for (const int width : kWidths) {
            INFO(seams::product::modeName(mode)
                 << " " << seams::product::reductionName(sum) << ", l " << l << ", "
                 << frame->cloud.nop << " atoms, width " << width);
            const auto order = orderAt(width);
            requireSameBits(order.ql, serial.ql);
            requireSameBits(order.qlBar, serial.qlBar);
          }
        }
      }
    }
  }
}

TEST_CASE("the shell match keeps its labels at every width", "[thread_invariance][c_api]") {
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 22);
  const auto xyz = flatXyz(warm);
  const double lattice9[9] = {warm.box[0], 0.0, 0.0, 0.0, warm.box[1], 0.0,
                              0.0,         0.0, 0.0 + warm.box[2]};
  System sys(warm);
  std::vector<int> serialApi;
  std::vector<int> serialFlat;
  for (const int width : kWidths) {
    INFO("width " << width);
    const Width team(width);
    std::vector<int> api(static_cast<std::size_t>(warm.nop), -9);
    REQUIRE(seams_system_symmetry(sys.handle, 0.0, api.data(), api.size()) == SEAMS_OK);
    std::vector<int> flat(static_cast<std::size_t>(warm.nop), -9);
    REQUIRE(seams_symmetry_classify(xyz.data(), warm.nop, lattice9, flat.data()) == 0);
    if (width == 1) {
      serialApi = api;
      serialFlat = flat;
      REQUIRE(distinctLabels(api) >= 2);
      continue;
    }
    REQUIRE(api == serialApi);
    REQUIRE(flat == serialFlat);
  }
}

TEST_CASE("rings and their symmetry codes are the same at every width",
          "[thread_invariance][c_api][thread_invariance_rings]") {
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 23);
  System sys(warm);
  RingSet serialSet;
  {
    const Width team(1);
    serialSet = ringsOf(sys.handle, 0);
  }
  REQUIRE(serialSet.histogram[6] > 0);
  REQUIRE(distinctLabels(serialSet.symmetry) >= 2);
  for (const int width : kWidths) {
    if (width == 1) {
      continue;
    }
    INFO("width " << width);
    const Width team(width);
    REQUIRE(ringsOf(sys.handle, 0) == serialSet);
  }
}

TEST_CASE("the ring network and the cage planes are the same at every width",
          "[thread_invariance][thread_invariance_planes]") {
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 23);
  const auto idx = indexRows(warm, 3.5);
  std::vector<std::vector<int>> serialRings;
  {
    const Width team(1);
    serialRings = primitive::ringNetwork(idx, 6);
  }
  const auto six = ofSize(serialRings, 6);
  REQUIRE(six.size() > 2048);
  const auto wantAff = ring::cageAffiliation(six, idx);
  const auto wantPlanes = ring::stackingPlanes(six, idx);
  const auto contractible = ring::contractibleRings(serialRings, warm);
  REQUIRE(ring::contractibleRings(std::vector<std::vector<int>>(serialRings), warm) ==
          contractible);
  for (const int width : kWidths) {
    if (width == 1) {
      continue;
    }
    INFO("width " << width);
    const Width team(width);
    REQUIRE(primitive::ringNetwork(idx, 6) == serialRings);
    const auto both = ring::cagePlanes(six, idx);
    REQUIRE(both.affiliation.hc == wantAff.hc);
    REQUIRE(both.affiliation.ddc == wantAff.ddc);
    REQUIRE(both.planes.basal == wantPlanes.basal);
    REQUIRE(both.planes.equatorial == wantPlanes.equatorial);
    REQUIRE(ring::cageAffiliation(six, idx).hc == wantAff.hc);
    REQUIRE(ring::stackingPlanes(six, idx).equatorial == wantPlanes.equatorial);
  }
}

TEST_CASE("cages and their per-atom codes are the same at every width",
          "[thread_invariance][c_api][thread_invariance_cages]") {
  REQUIRE(kFixedWidth);
  const Cloud cold = jittered(iceIc(32768), 0.3, 24);
  const Cloud warm = jittered(iceIc(32768), 0.8, 25);
  for (const Cloud *cloud : {&cold, &warm}) {
    System sys(*cloud);
    CageSet serial;
    {
      const Width team(1);
      serial = cagesOf(sys.handle, cloud->nop, 0);
    }
    REQUIRE(serial.counts[1] + serial.counts[3] > 0);
    for (const int width : kWidths) {
      if (width == 1) {
        continue;
      }
      INFO("width " << width);
      const Width team(width);
      REQUIRE(cagesOf(sys.handle, cloud->nop, 0) == serial);
    }
  }
}

TEST_CASE("prisms are the same at every width", "[thread_invariance][c_api]") {
  REQUIRE(kFixedWidth);
  for (const double amplitude : {0.0, 0.2}) {
    INFO("jitter " << amplitude);
    Cloud stack = jittered(stackedHoneycomb(12, 10, 16), amplitude, 26);
    const auto idx = indexRows(stack, 3.5);
    std::vector<std::vector<int>> rings;
    {
      const Width team(1);
      rings = primitive::ringNetwork(idx, 6);
    }
    System sys(stack);
    std::vector<int> serialApi;
    {
      const Width team(1);
      serialApi = prismsOf(sys.handle, 0);
    }
    for (const std::size_t size : {std::size_t{4}, std::size_t{6}}) {
      const auto group = ofSize(rings, size);
      REQUIRE(group.size() >= 2048);
      std::vector<ring::strucType> serialKind;
      std::vector<int> serialList;
      int serialPerfect = -1;
      for (const int width : kWidths) {
        INFO("size " << size << " width " << width);
        const Width team(width);
        std::vector<ring::strucType> kind(group.size());
        std::vector<double> rmsd(static_cast<std::size_t>(stack.nop), -1.0);
        int perfect = 0;
        int imperfect = 0;
        auto list =
            ring::findPrisms(group, kind, perfect, imperfect, idx, stack, rmsd, false);
        if (width == 1) {
          serialKind = kind;
          serialList = list;
          serialPerfect = perfect;
          // Squares stacked on squares share a bond, so only the
          // hexagons pair into prisms.
          REQUIRE((size == 4 || perfect > 0));
          continue;
        }
        REQUIRE(perfect == serialPerfect);
        REQUIRE(list == serialList);
        REQUIRE(kind == serialKind);
      }
    }
    for (const int width : kWidths) {
      if (width == 1) {
        continue;
      }
      INFO("width " << width);
      const Width team(width);
      REQUIRE(prismsOf(sys.handle, 0) == serialApi);
    }
  }
}

TEST_CASE("the monolayer census, the 2D RDF and k-nearest rows are the same at every width",
          "[thread_invariance][c_api]") {
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 27);
  System sys(warm);
  std::vector<int> serialCensus;
  std::vector<int> serialHistogram;
  std::vector<double> serialLengths;
  std::vector<std::vector<int>> serialMutual;
  std::vector<std::vector<int>> serialAll;
  for (const int width : kWidths) {
    INFO("width " << width);
    const Width team(width);
    const auto census = monolayerOf(sys.handle, warm, 0);
    const auto histogram = rdf2::sampleRDF_AA(warm, 8.0, 0.05, 160);
    const auto lengths = rdf2::getSystemLengths(warm);
    const auto mutual = nneigh::kNearestNeighbourList(warm, 4, 5.0, 1, true);
    const auto all = nneigh::kNearestNeighbourList(warm, 4, 5.0, 1, false);
    if (width == 1) {
      serialCensus = census;
      serialHistogram = histogram;
      serialLengths = lengths;
      serialMutual = mutual;
      serialAll = all;
      REQUIRE(census[6] > 0);
      REQUIRE(std::count_if(histogram.begin(), histogram.end(), [](int v) { return v > 0; }) >
              10);
      continue;
    }
    REQUIRE(census == serialCensus);
    REQUIRE(histogram == serialHistogram);
    requireSameBits(lengths, serialLengths);
    REQUIRE(mutual == serialMutual);
    REQUIRE(all == serialAll);
  }
}

// The cells of a frame: ordinary, or radical when radii are given.
struct CellSet {
  std::vector<double> reals; // volumes, surfaces, face areas and vertices
  std::vector<std::size_t> offsets;
  std::vector<int> faces; // neighbours and shifts
};

CellSet cellsOf(seams_system *handle, const std::vector<double> *radii) {
  seams_voronoi *cells = nullptr;
  if (radii == nullptr) {
    REQUIRE(seams_voronoi_find(handle, 0.0, &cells) == SEAMS_OK);
  } else {
    REQUIRE(seams_voronoi_find_radical(handle, radii->data(), radii->size(), 0.0, &cells) ==
            SEAMS_OK);
  }
  seams_voronoi_view view{};
  REQUIRE(seams_voronoi_get_view(cells, &view) == SEAMS_OK);
  CellSet out;
  out.reals.assign(view.volumes, view.volumes + view.n_sites);
  out.reals.insert(out.reals.end(), view.surface_areas, view.surface_areas + view.n_sites);
  out.reals.insert(out.reals.end(), view.face_areas, view.face_areas + view.n_faces);
  out.reals.insert(out.reals.end(), view.vertex_offsets, view.vertex_offsets + 3 * view.n_vertices);
  out.offsets.assign(view.site_offsets, view.site_offsets + view.n_sites + 1);
  out.offsets.insert(out.offsets.end(), view.face_offsets, view.face_offsets + view.n_faces + 1);
  out.faces.assign(view.neighbours, view.neighbours + view.n_faces);
  out.faces.insert(out.faces.end(), view.shifts, view.shifts + 3 * view.n_faces);
  seams_voronoi_destroy(cells);
  return out;
}

// The cells of a frame have the same bits at these widths as on one thread. The
// kinds, ordinary or radical, take turns on one handle.
void requireSameCells(const Cloud &cloud, std::initializer_list<bool> kinds,
                      std::initializer_list<int> widths) {
  REQUIRE(kFixedWidth);
  std::vector<double> radii;
  Lcg rng(32);
  for (int i = 0; i < cloud.nop; ++i) {
    radii.push_back(1.0 + rng.next());
  }
  System sys(cloud);
  for (const bool radical : kinds) {
    INFO("radical " << radical);
    const auto cellsAt = [&](int width) {
      const Width team(width);
      return cellsOf(sys.handle, radical ? &radii : nullptr);
    };
    const CellSet serial = cellsAt(1);
    for (const int width : widths) {
      INFO("width " << width);
      const CellSet cells = cellsAt(width);
      REQUIRE(cells.offsets == serial.offsets);
      REQUIRE(cells.faces == serial.faces);
      requireSameBits(cells.reals, serial.reals);
    }
  }
}

// The cells at the faces of a layer under vacuum need more than one search.
Cloud layerUnderVacuum() {
  Cloud layer = jittered(iceIc(4096), 0.5, 31);
  layer.box[2] *= 3.0;
  return layer;
}

TEST_CASE("Voronoi and radical cells are the same at every width",
          "[thread_invariance][c_api][thread_invariance_cells]") {
  requireSameCells(jittered(iceIc(4096), 0.5, 31), {false, true}, {2, 4, 8});
}

TEST_CASE("radical cells of a layer are the same at every width",
          "[thread_invariance][c_api][thread_invariance_cells]") {
  requireSameCells(layerUnderVacuum(), {true}, {2, 4, 8});
}

// The ordinary cells of the layer take most of the time of all cells in a build
// without optimization, so each width is a test of its own.
TEST_CASE("Voronoi cells of a layer are the same on two threads as on one",
          "[thread_invariance][c_api][thread_invariance_layer][two_threads]") {
  requireSameCells(layerUnderVacuum(), {false}, {2});
}

TEST_CASE("Voronoi cells of a layer are the same on four threads as on one",
          "[thread_invariance][c_api][thread_invariance_layer][four_threads]") {
  requireSameCells(layerUnderVacuum(), {false}, {4});
}

TEST_CASE("Voronoi cells of a layer are the same on eight threads as on one",
          "[thread_invariance][c_api][thread_invariance_layer][eight_threads]") {
  requireSameCells(layerUnderVacuum(), {false}, {8});
}

struct KnnGraph {
  Csr csr;
  std::uint64_t hash = 0;
};

std::uint64_t fnv(const std::vector<int> &a, std::uint64_t h) {
  for (const int v : a) {
    h ^= static_cast<std::uint32_t>(v);
    h *= 1099511628211ULL;
  }
  return h;
}

KnnGraph knnOf(seams_system *handle, int k, int type, int mutual) {
  KnnGraph out;
  seams_neighbours *nb = nullptr;
  REQUIRE(seams_neighbours_knn(handle, k, 3.5, type, mutual, &nb) == SEAMS_OK);
  std::size_t nOffsets = 0;
  std::size_t nnz = 0;
  REQUIRE(seams_neighbours_copy(nb, nullptr, 0, &nOffsets, nullptr, 0, &nnz) == SEAMS_OK);
  out.csr.offsets.resize(nOffsets);
  out.csr.cols.resize(nnz);
  REQUIRE(seams_neighbours_copy(nb, out.csr.offsets.data(), nOffsets, &nOffsets,
                                out.csr.cols.data(), nnz, &nnz) == SEAMS_OK);
  seams_neighbours_destroy(nb);
  out.csr.ok = true;
  out.hash = fnv(out.csr.cols, fnv(out.csr.offsets, 1469598103934665603ULL));
  return out;
}

// The k-nearest rows by cloud index from the atom-ID list, self dropped.
Csr knnListCsr(const Cloud &cloud, int k, int typeI, bool mutual) {
  const auto rows = nneigh::neighbourListByIndex(
      cloud, nneigh::kNearestNeighbourList(cloud, k, 5.0, typeI, mutual));
  Csr out;
  out.ok = true;
  out.offsets.assign(1, 0);
  for (int i = 0; i < cloud.nop; ++i) {
    if (static_cast<std::size_t>(i) < rows.size()) {
      for (const int j : rows[static_cast<std::size_t>(i)]) {
        if (j != i) {
          out.cols.push_back(j);
        }
      }
    }
    out.offsets.push_back(static_cast<int>(out.cols.size()));
  }
  return out;
}

TEST_CASE("k-nearest graphs are the same at every width and match the earlier linkcell rows",
          "[thread_invariance][c_api][knn]") {
  // The hashes are the C API rows from linkcell 349e893 with its atomic
  // mesh scatter, one thread. The lattice frame has exact distance ties,
  // which the search breaks by index.
  REQUIRE(kFixedWidth);
  struct Frame {
    const char *name;
    Cloud cloud;
    std::vector<int> types;
    int type;
    std::uint64_t want[3];
  };
  const Cloud lattice = iceIc(32768);
  const Cloud warm = jittered(iceIc(32768), 0.8, 31);
  const Cloud liquid = randomCloud(30000, 66.0, 67.0, 68.0, 37);
  const std::vector<Frame> frames = {
      {"lattice", lattice, {}, 0,
       {0xee307785d366539fULL, 0xee307785d366539fULL, 0xe9357d84c38f2603ULL}},
      {"warm", warm, {}, 0,
       {0xc9fefc1ba481aa13ULL, 0xfec482b02e871997ULL, 0xa9b2ddb3e155735bULL}},
      {"liquid", liquid, {}, 0,
       {0xa5ca0e068151fe27ULL, 0x65c83d6ec747bb07ULL, 0x7b928f9bec46ba55ULL}},
      {"mixed", warm, everyFifthType2(warm.nop), 1,
       {0x8046d12f60225287ULL, 0x1ace7dd818939e1dULL, 0x438ca2a7eeb68cc9ULL}},
  };
  const int ks[3] = {4, 4, 6};
  const int mutuals[3] = {1, 0, 0};
  for (const auto &frame : frames) {
    System sys(frame.cloud, frame.types.empty() ? nullptr : &frame.types);
    Cloud typed = frame.cloud;
    typed.idIndexMap.clear();
    for (int i = 0; i < typed.nop; ++i) {
      typed.idIndexMap[typed.pts[static_cast<std::size_t>(i)].atomID] = i;
    }
    for (std::size_t i = 0; i < frame.types.size(); ++i) {
      typed.pts[i].type = frame.types[i];
    }
    for (int g = 0; g < 3; ++g) {
      INFO(frame.name << " k " << ks[g] << " mutual " << mutuals[g]);
      KnnGraph serial;
      for (const int width : kWidths) {
        INFO("width " << width);
        const Width team(width);
        const KnnGraph got = knnOf(sys.handle, ks[g], frame.type, mutuals[g]);
        if (width == 1) {
          serial = got;
          REQUIRE(got.csr.cols.size() > static_cast<std::size_t>(frame.cloud.nop));
          CHECK(got.hash == frame.want[g]);
        }
        REQUIRE(got.csr.offsets == serial.csr.offsets);
        REQUIRE(got.csr.cols == serial.csr.cols);
        const Csr listed = knnListCsr(typed, ks[g], frame.type > 0 ? frame.type : 1,
                                      mutuals[g] != 0);
        REQUIRE(listed.offsets == serial.csr.offsets);
        REQUIRE(listed.cols == serial.csr.cols);
      }
    }
  }
}

TEST_CASE("one frame handle gives each kernel the frame a fresh handle would",
          "[thread_invariance][c_api][thread_invariance_reuse]") {
  // The handle keeps one filtered copy of the frame between calls. A new
  // species filter, a new frame, or a kernel that does not use the copy
  // in between must not leak into the next call.
  REQUIRE(kFixedWidth);
  const Cloud warm = jittered(iceIc(32768), 0.8, 28);
  const Cloud small = jittered(iceIc(13824), 0.8, 29);
  const auto types = everyFifthType2(warm.nop);
  const auto smallTypes = everyFifthType2(small.nop);
  const Width team(8);
  System reused(warm, &types);
  const auto fresh = [](const Cloud &cloud, const std::vector<int> &kinds) {
    return std::make_unique<System>(cloud, &kinds);
  };
  REQUIRE(chillOf(reused.handle, warm.nop, Chill::plusPublished, 1) ==
          chillOf(fresh(warm, types)->handle, warm.nop, Chill::plusPublished, 1));
  REQUIRE(cagesOf(reused.handle, warm.nop, 0) == cagesOf(fresh(warm, types)->handle, warm.nop, 0));
  REQUIRE(chillOf(reused.handle, warm.nop, Chill::published, 2) ==
          chillOf(fresh(warm, types)->handle, warm.nop, Chill::published, 2));
  std::vector<int> labels(static_cast<std::size_t>(warm.nop), -9);
  REQUIRE(seams_system_symmetry(reused.handle, 0.0, labels.data(), labels.size()) == SEAMS_OK);
  REQUIRE(ringsOf(reused.handle, 1) == ringsOf(fresh(warm, types)->handle, 1));
  REQUIRE(prismsOf(reused.handle, 1) == prismsOf(fresh(warm, types)->handle, 1));
  REQUIRE(monolayerOf(reused.handle, warm, 1) == monolayerOf(fresh(warm, types)->handle, warm, 1));
  reused.set(small, &smallTypes);
  REQUIRE(chillOf(reused.handle, small.nop, Chill::plusOvito, 1) ==
          chillOf(fresh(small, smallTypes)->handle, small.nop, Chill::plusOvito, 1));
  REQUIRE(cagesOf(reused.handle, small.nop, 1) ==
          cagesOf(fresh(small, smallTypes)->handle, small.nop, 1));
}

TEST_CASE("the C API and every cutoff search match neighListO in a tilted cell at every width",
          "[thread_invariance][c_api][triclinic]") {
  REQUIRE(kFixedWidth);
  const auto makeTriclinic = [](int n, const double box9[9], std::uint64_t seed,
                                double shiftCoord = 0.0, bool mixedTypes = false) {
    Cloud cloud;
    cloud.currentFrame = 1;
    REQUIRE(nneigh::setBoxFromLammpsEdges(cloud, box9[0], box9[1], box9[2], box9[3], box9[4],
                                          box9[5], box9[6], box9[7], box9[8]));
    std::uint64_t s = seed;
    const auto nextU = [&]() {
      s = s * 6364136223846793005ULL + 1442695040888963407ULL;
      return static_cast<double>(s >> 11) * (1.0 / 9007199254740992.0);
    };
    cloud.pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      const double f0 = nextU();
      const double f1 = nextU();
      const double f2 = nextU();
      molSys::Point<double> p;
      p.x = box9[0] + box9[3] * f0 + box9[6] * f1 + box9[7] * f2 + shiftCoord;
      p.y = box9[1] + box9[4] * f1 + box9[8] * f2 + shiftCoord;
      p.z = box9[2] + box9[5] * f2 + shiftCoord;
      p.type = (mixedTypes && (i % 5 == 0)) ? 2 : 1;
      p.atomID = i + 1;
      p.molID = p.atomID;
      cloud.idIndexMap[p.atomID] = i;
      cloud.pts.push_back(p);
    }
    cloud.nop = n;
    return cloud;
  };

  const auto csrFromNeighListO = [](const Cloud &cloud, double rc, int typeI) {
    const auto idRows = nneigh::neighListO(rc, cloud, typeI);
    const auto idxRows = nneigh::neighbourListByIndex(cloud, idRows);
    Csr out;
    out.ok = true;
    out.offsets.assign(static_cast<std::size_t>(cloud.nop) + 1, 0);
    for (int i = 0; i < cloud.nop; ++i) {
      std::vector<int> row;
      if (i < static_cast<int>(idxRows.size()) && idxRows[static_cast<std::size_t>(i)].size() > 1) {
        row.assign(idxRows[static_cast<std::size_t>(i)].begin() + 1,
                   idxRows[static_cast<std::size_t>(i)].end());
        std::sort(row.begin(), row.end());
      }
      out.offsets[static_cast<std::size_t>(i) + 1] =
          out.offsets[static_cast<std::size_t>(i)] + static_cast<int>(row.size());
      out.cols.insert(out.cols.end(), row.begin(), row.end());
    }
    return out;
  };

  const auto csrFromHandle = [](seams_system *sys, double rc, int typeI) {
    seams_neighbours *nb = nullptr;
    REQUIRE(seams_neighbours_build(sys, rc, typeI, SEAMS_GRAPH_CUTOFF, &nb) == SEAMS_OK);
    std::size_t nOff = 0;
    std::size_t nnz = 0;
    REQUIRE(seams_neighbours_copy(nb, nullptr, 0, &nOff, nullptr, 0, &nnz) == SEAMS_OK);
    Csr out;
    out.ok = true;
    out.offsets.assign(nOff, -1);
    out.cols.assign(nnz, -1);
    REQUIRE(seams_neighbours_copy(nb, out.offsets.data(), nOff, &nOff, out.cols.data(), nnz,
                                  &nnz) == SEAMS_OK);
    seams_neighbours_destroy(nb);
    for (std::size_t i = 0; i + 1 < out.offsets.size(); ++i) {
      std::sort(out.cols.begin() + out.offsets[i], out.cols.begin() + out.offsets[i + 1]);
    }
    return out;
  };

  // Case 1: a skewed cell more than two cutoffs wide in every direction, all atoms and one type.
  const double boxShifted[9] = {0.5, -1.0, 0.25, 16.0, 15.0, 14.5, 4.2, -3.1, 2.8};
  const Cloud cloudShifted = makeTriclinic(400, boxShifted, 0x9e3779b97f4a7c15ULL, 0.0, true);
  const auto xyzShifted = flatXyz(cloudShifted);
  std::vector<int> typesShifted(static_cast<std::size_t>(cloudShifted.nop));
  std::vector<int> subsetType1;
  for (int i = 0; i < cloudShifted.nop; ++i) {
    typesShifted[static_cast<std::size_t>(i)] = cloudShifted.pts[static_cast<std::size_t>(i)].type;
    if (typesShifted[static_cast<std::size_t>(i)] == 1) {
      subsetType1.push_back(i);
    }
  }
  const Csr wantType1 = csrFromNeighListO(cloudShifted, 3.5, 1);
  REQUIRE(wantType1.cols.size() > 0);
  Cloud cloudAll = cloudShifted;
  for (auto &p : cloudAll.pts) {
    p.type = 1;
  }
  const Csr wantAll = csrFromNeighListO(cloudAll, 3.5, 1);
  REQUIRE(wantAll.cols.size() > wantType1.cols.size());

  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyzShifted.data(), static_cast<std::size_t>(cloudShifted.nop),
                                 boxShifted, 9, typesShifted.data(), nullptr) == SEAMS_OK);
  for (const int width : {1, 2, 4}) {
    INFO("shifted triclinic width " << width);
    const Width team(width);
    requireEverySearch(width, cloudAll, nullptr, 3.5, false, wantAll);
    requireEverySearch(width, cloudShifted, &subsetType1, 3.5, false, wantType1);
    const Csr handleAll = csrFromHandle(sys, 3.5, 0);
    requireSameCsr(handleAll, wantAll);
    const Csr handleSub = csrFromHandle(sys, 3.5, 1);
    requireSameCsr(handleSub, wantType1);
    std::vector<int> off(static_cast<std::size_t>(cloudAll.nop) + 1, -1);
    std::vector<int> cols(wantAll.cols.size() + 16, -1);
    int nCols = -1;
    REQUIRE(seams_cutoff_csr(xyzShifted.data(), cloudAll.nop, boxShifted, 3.5, off.data(),
                             cols.data(), static_cast<int>(cols.size()), &nCols) == 0);
    REQUIRE(nCols == static_cast<int>(wantAll.cols.size()));
    cols.resize(static_cast<std::size_t>(nCols));
    REQUIRE(off == wantAll.offsets);
    REQUIRE(cols == wantAll.cols);
  }

  // Case 2: a skewed cell thinner than two cutoffs, where another image than the wrapped one can be
  // the nearest.
  const double boxNarrow[9] = {0.0, 0.0, 0.0, 6.4, 6.2, 6.3, 2.8, -2.2, 2.1};
  const Cloud cloudNarrow = makeTriclinic(96, boxNarrow, 0xbf58476d1ce4e5b9ULL);
  const auto xyzNarrow = flatXyz(cloudNarrow);
  const Csr wantNarrow = csrFromNeighListO(cloudNarrow, 3.4, 1);
  REQUIRE(wantNarrow.cols.size() > 0);
  REQUIRE(seams_system_set_atoms(sys, xyzNarrow.data(), static_cast<std::size_t>(cloudNarrow.nop),
                                 boxNarrow, 9, nullptr, nullptr) == SEAMS_OK);
  for (const int width : {1, 2, 4}) {
    INFO("narrow triclinic width " << width);
    const Width team(width);
    requireEverySearch(width, cloudNarrow, nullptr, 3.4, false, wantNarrow);
    requireSameCsr(csrFromHandle(sys, 3.4, 0), wantNarrow);
  }

  // Case 3: a dense cell whose rows do not fit one walk, then at once a cell with points far
  // outside it. Nothing of the first call may reach the second.
  const double boxDense[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 2.5, 1.5, 1.0};
  const Cloud cloudDense = makeTriclinic(320, boxDense, 0x94d049bb133111ebULL);
  const Csr wantDense = csrFromNeighListO(cloudDense, 3.8, 1);
  REQUIRE(wantDense.cols.size() > static_cast<std::size_t>(cloudDense.nop) * 20U);

  const double boxHuge[9] = {0.0, 0.0, 0.0, 16.0, 15.0, 14.5, 3.5, -2.5, 2.0};
  const Cloud cloudHuge = makeTriclinic(180, boxHuge, 0x2545f4914f6cdd1dULL, 1.0e12);
  const Csr wantHuge = csrFromNeighListO(cloudHuge, 3.5, 1);
  REQUIRE(wantHuge.cols.size() > 0);
  for (const By by : kSearches) {
    INFO("search " << static_cast<int>(by));
    requireSameCsr(csrAt(1, cloudDense, nullptr, 3.8, false, by), wantDense);
    requireSameCsr(csrAt(1, cloudHuge, nullptr, 3.5, false, by), wantHuge);
  }
  seams_system_destroy(sys);
}

TEST_CASE("seams_set_num_threads and seams_get_num_threads stay consistent across host threads",
          "[thread_invariance][c_api]") {
  const int initial = seams_get_num_threads();
  REQUIRE(initial >= 1);
  std::vector<std::thread> workers;
  std::vector<int> bad(4, 0);
  for (int t = 0; t < 4; ++t) {
    workers.emplace_back([t, &bad]() {
      for (int iter = 0; iter < 400; ++iter) {
        const int target = ((t + iter) % 4) + 1;
        if (seams_set_num_threads(target) != SEAMS_OK) {
          bad[static_cast<std::size_t>(t)] = 1;
          return;
        }
        const int seen = seams_get_num_threads();
        if (seen < 1 || seen > 4) {
          bad[static_cast<std::size_t>(t)] = 2;
          return;
        }
      }
    });
  }
  for (auto &w : workers) {
    w.join();
  }
  REQUIRE(seams_set_num_threads(0) == SEAMS_OK);
  REQUIRE(seams_get_num_threads() >= 1);
  for (int code : bad) {
    REQUIRE(code == 0);
  }
}
