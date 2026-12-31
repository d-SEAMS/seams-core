#include "power_cells.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <voronoi_qlm.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Cells of sites that leave much of their box empty reach far past the
// neighbours that a short list holds. They have to be exact all the same.

namespace {

using Catch::Matchers::WithinAbs;
using namespace dseams_test::cells;

chill::VoronoiPacked ordinaryCells(const Frame &frame, double seed = 0.0) {
  return chill::voronoiPacked(cloudOf(frame), seed);
}

// Sites at random in a ball around the middle of a cube.
Frame dropOf(double edge, double radius, int sites, unsigned seed) {
  Frame drop;
  drop.box = {edge, edge, edge};
  std::mt19937_64 source(seed);
  while (drop.sites.size() < static_cast<std::size_t>(sites)) {
    const Vec3 way{2.0 * draw(source) - 1.0, 2.0 * draw(source) - 1.0,
                   2.0 * draw(source) - 1.0};
    if (dot(way, way) <= 1.0) {
      drop.sites.push_back({0.5 * edge + radius * way[0],
                            0.5 * edge + radius * way[1],
                            0.5 * edge + radius * way[2]});
    }
  }
  drop.radii.assign(drop.sites.size(), 0.0);
  return drop;
}

// Groups of four to eight sites, each within three Angstrom, in a cube.
Frame groupsOf(double edge, int groups, unsigned seed) {
  Frame frame;
  frame.box = {edge, edge, edge};
  std::mt19937_64 source(seed);
  for (int group = 0; group < groups; ++group) {
    const Vec3 corner{edge * draw(source), edge * draw(source),
                      edge * draw(source)};
    for (int n = 0; n < 4 + group % 5; ++n) {
      const Vec3 off{3.0 * draw(source), 3.0 * draw(source),
                     3.0 * draw(source)};
      frame.sites.push_back(plus(corner, off));
    }
  }
  frame.radii.assign(frame.sites.size(), 0.0);
  return frame;
}

// Frames small enough to compare every corner of a cell with every site.
std::vector<std::pair<std::string, Frame>> smallFrames() {
  auto frames = mixedFrames();
  for (auto &sample : frames) {
    sample.second.radii.assign(sample.second.sites.size(), 0.0);
  }
  Frame wire = randomFrame({40.0, 40.0, 12.0}, 60, 0.0, 31);
  for (Vec3 &site : wire.sites) {
    site[0] = 15.0 + 0.2 * site[0];
    site[1] = 15.0 + 0.2 * site[1];
  }
  frames.emplace_back("wire", std::move(wire));
  frames.emplace_back("groups", groupsOf(60.0, 12, 32));
  Frame gas = dropOf(40.0, 7.0, 50, 33);
  const Frame thin = randomFrame({40.0, 40.0, 40.0}, 12, 0.0, 34);
  gas.sites.insert(gas.sites.end(), thin.sites.begin(), thin.sites.end());
  gas.radii.assign(gas.sites.size(), 0.0);
  frames.emplace_back("drop in a thin gas", std::move(gas));
  Frame away =
      randomFrame({12.0, 12.0, 50.0, 3.0, 5.0, -4.0}, 80, 0.0, 35, 0.2, 0.4);
  std::mt19937_64 source(36);
  for (Vec3 &site : away.sites) {
    const int i = static_cast<int>(source() % 9U) - 4;
    const int j = static_cast<int>(source() % 9U) - 4;
    const int k = static_cast<int>(source() % 9U) - 4;
    site = plus(site, away.box.at(i, j, k));
  }
  frames.emplace_back("periods away", std::move(away));
  frames.emplace_back("eight sites",
                      randomFrame({100.0, 100.0, 100.0}, 8, 0.0, 37));
  frames.emplace_back("two sites", randomFrame({9.0, 30.0, 40.0}, 2, 0.0, 38));
  frames.emplace_back("one site", randomFrame({4.0, 4.0, 90.0}, 1, 0.0, 39));
  frames.emplace_back(
      "one site in a tilted box",
      randomFrame({4.0, 5.0, 60.0, 1.0, 2.0, -1.5}, 1, 0.0, 40));
  return frames;
}

// Frames whose cells a team cuts. The last but one is a filled box, in which
// only the cells around a hole reach past their lists, and a team makes the
// tree of the last one.
std::vector<std::pair<std::string, Frame>> largeFrames() {
  std::vector<std::pair<std::string, Frame>> frames;
  frames.emplace_back("film", randomFrame({24.0, 24.0, 90.0, 5.0, -7.0, 9.0},
                                          500, 0.0, 51, 0.3, 0.45));
  frames.emplace_back("drop", dropOf(80.0, 12.0, 400, 52));
  frames.emplace_back("groups", groupsOf(120.0, 50, 53));
  Frame hole = randomFrame({36.0, 36.0, 36.0}, 1500, 0.0, 54);
  std::erase_if(hole.sites, [](const Vec3 &site) {
    const Vec3 off = minus(site, {17.0, 18.0, 19.0});
    return dot(off, off) < 49.0;
  });
  hole.radii.assign(hole.sites.size(), 0.0);
  frames.emplace_back("hole in a filled box", std::move(hole));
  frames.emplace_back(
      "large film", randomFrame({40.0, 40.0, 160.0}, 2500, 0.0, 55, 0.3, 0.5));
  return frames;
}

} // namespace

TEST_CASE("Cells that reach across empty space are exact", "[voronoi]") {
  for (const auto &sample : smallFrames()) {
    CAPTURE(sample.first);
    const Frame &frame = sample.second;
    const chill::VoronoiPacked cells = ordinaryCells(frame);
    REQUIRE(requirePowerCells(frame, cells) == 0);
    requireAlike(cells, cellsOf(frame));
    // A radius that the caller gives is only where the search begins.
    for (const double seed : {0.5, 3.0, 7.0, 25.0, 140.0}) {
      CAPTURE(seed);
      requireAlike(cells, ordinaryCells(frame, seed));
    }
  }
}

TEST_CASE("Cells do not depend on the vectors of the lattice", "[voronoi]") {
  const Frame upright = randomFrame({12.0, 13.0, 50.0}, 90, 0.0, 61, 0.3, 0.5);
  const chill::VoronoiPacked cells = ordinaryCells(upright);
  REQUIRE(requirePowerCells(upright, cells) == 0);
  // Tilts by whole edges keep the lattice.
  for (const Box &box : {Box{12.0, 13.0, 50.0, 12.0, -12.0, 13.0},
                         Box{12.0, 13.0, 50.0, 24.0, -36.0, 39.0},
                         Box{12.0, 13.0, 50.0, -60.0, 48.0, -65.0}}) {
    CAPTURE(box.xy, box.xz, box.yz);
    Frame leaning = upright;
    leaning.box = box;
    const chill::VoronoiPacked same = ordinaryCells(leaning);
    REQUIRE(requirePowerCells(leaning, same, false) == 0);
    REQUIRE(same.siteOffsets == cells.siteOffsets);
    double apart = 0.0;
    for (std::size_t site = 0; site < cells.volumes.size(); ++site) {
      apart = std::max(
          {apart, std::fabs(same.volumes[site] - cells.volumes[site]),
           std::fabs(same.surfaceAreas[site] - cells.surfaceAreas[site])});
    }
    REQUIRE(apart < 1e-8);
  }
}

TEST_CASE("The corner of the box changes no bit of a cell", "[voronoi]") {
  // A drop stays in one piece wherever the box begins, inside the drop too, and
  // the planes between its sites come from their coordinates as given.
  Frame points = dropOf(40.0, 7.0, 60, 88);
  Frame spheres = points;
  std::mt19937_64 source(89);
  for (double &radius : spheres.radii) {
    radius = 1.5 * draw(source);
  }
  for (const Box &box :
       {Box{40.0, 40.0, 40.0}, Box{40.0, 40.0, 40.0, 11.0, -13.0, 7.0}}) {
    CAPTURE(box.xy);
    points.box = box;
    spheres.box = box;
    const chill::VoronoiPacked ordinary = ordinaryCells(points);
    const chill::VoronoiPacked radical = cellsOf(spheres);
    REQUIRE(requirePowerCells(points, ordinary) == 0);
    requirePowerCells(spheres, radical);
    for (const Vec3 &corner :
         {Vec3{-20.0, -20.0, -20.0}, Vec3{17.0, 21.5, 19.3},
          Vec3{-1000.0, 5000.0, 123.4}}) {
      CAPTURE(corner);
      requireSameBytes(ordinary,
                       chill::voronoiPacked(cloudOf(points, corner), 0.0));
      requireSameBytes(radical, chill::radicalCells(cloudOf(spheres, corner),
                                                    spheres.radii));
    }
  }
}

TEST_CASE("Cells in a box far longer than wide are exact", "[voronoi]") {
  // More periods of this box than a search may meet lie within half its length,
  // but few of them are as near to a corner of a cell as its site is.
  const Box needle{0.5, 0.7, 3000.0};
  const Frame film = randomFrame(needle, 8, 0.0, 84, 0.4, 0.4005);
  Frame lying = film;
  lying.box = {3000.0, 0.5, 0.7};
  for (Vec3 &site : lying.sites) {
    site = {site[2], site[0], site[1]};
  }
  const std::vector<std::pair<std::string, Frame>> frames{
      {"filled", randomFrame(needle, 400, 0.0, 85)},
      {"film", film},
      {"film along another axis", lying},
      {"leaning film across the boundary",
       randomFrame({0.5, 0.7, 3000.0, 0.2, 40.0, -25.0}, 8, 0.0, 86, 0.99975,
                   1.00025)},
      // The two short vectors have one length and an angle of 60 degrees.
      {"one site",
       randomFrame({4.0, 2.0 * std::sqrt(3.0), 3e7, 2.0}, 1, 0.0, 87)}};
  for (const auto &sample : frames) {
    CAPTURE(sample.first);
    const Frame &frame = sample.second;
    const chill::VoronoiPacked cells = ordinaryCells(frame);
    REQUIRE(requirePowerCells(frame, cells, false) == 0);
    requireAlike(cells, cellsOf(frame), limitIn(frame.box));
  }
}

TEST_CASE("The outer layers of a crystal own the gap", "[voronoi]") {
  // The two outer layers lie one above the other, so the cell of a site in them
  // is half a cell of the crystal and a column that ends halfway across the
  // gap.
  struct Film {
    std::string name;
    double layer;  // between two layers
    double column; // the share of a site in the area of a layer
    Frame frame;
  };
  std::vector<Film> films(2);
  films[0].name = "simple cubic";
  films[0].layer = 3.0;
  films[0].column = 9.0;
  films[0].frame.box = {18.0, 18.0, 40.0};
  films[1].name = "face-centred cubic";
  films[1].layer = 2.0;
  films[1].column = 8.0;
  films[1].frame.box = {16.0, 16.0, 50.0};
  constexpr int kLayers = 5;
  for (int layer = 0; layer < kLayers; ++layer) {
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        films[0].frame.sites.push_back(
            {3.0 * i + 0.25, 3.0 * j + 0.5, 3.0 * layer + 7.0});
      }
    }
    for (int i = 0; i < 8; ++i) {
      for (int j = 0; j < 8; ++j) {
        if ((i + j + layer) % 2 == 0) {
          films[1].frame.sites.push_back(
              {2.0 * i + 0.25, 2.0 * j + 0.5, 2.0 * layer + 7.0});
        }
      }
    }
  }
  for (Film &film : films) {
    CAPTURE(film.name);
    film.frame.radii.assign(film.frame.sites.size(), 0.0);
    const double gap = film.frame.box.lz - (kLayers - 1) * film.layer;
    const std::size_t each = film.frame.sites.size() / kLayers;
    const chill::VoronoiPacked cells = ordinaryCells(film.frame);
    REQUIRE(cells.complete);
    double apart = 0.0;
    for (std::size_t site = 0; site < film.frame.sites.size(); ++site) {
      const std::size_t layer = site / each;
      const double height = layer == 0 || layer + 1 == kLayers
                                ? 0.5 * (film.layer + gap)
                                : film.layer;
      apart = std::max(apart,
                       std::fabs(cells.volumes[site] - film.column * height));
    }
    REQUIRE(apart < 1e-9);
  }
}

TEST_CASE("Weights across empty space are the shares of the faces",
          "[voronoi]") {
  for (const auto &sample : smallFrames()) {
    CAPTURE(sample.first);
    const Frame &frame = sample.second;
    const chill::VoronoiPacked cells = ordinaryCells(frame);
    const auto weights = chill::voronoiFacetWeights(cloudOf(frame), 0.0);
    REQUIRE(weights.size() == frame.sites.size());
    double apart = 0.0;
    int alone = 0;
    for (std::size_t site = 0; site < weights.size(); ++site) {
      const chill::VoronoiWeights &cell = weights[site];
      REQUIRE(cell.certified);
      REQUIRE(cell.weights.size() == cell.neighbours.size());
      REQUIRE(cell.displacements.size() == cell.neighbours.size());
      const Faces faces = facesOf(cells, site, 1e-9);
      REQUIRE(faces.size() == cell.neighbours.size());
      double kept = 0.0;
      for (const auto &face : faces) {
        kept += face.second;
      }
      double sum = 0.0;
      for (std::size_t k = 0; k < cell.neighbours.size(); ++k) {
        sum += cell.weights[k];
        // The face halfway to the image that the displacement leads to.
        const auto other = static_cast<std::size_t>(cell.neighbours[k]);
        const auto same =
            std::find_if(faces.begin(), faces.end(), [&](const auto &face) {
              const Shift &by = face.first.second;
              const Vec3 image =
                  plus(frame.sites[other], frame.box.at(by[0], by[1], by[2]));
              const Vec3 off =
                  minus(minus(frame.sites[site], image), cell.displacements[k]);
              return face.first.first == cell.neighbours[k] &&
                     dot(off, off) < 1e-18;
            });
        if (same == faces.end()) {
          ++alone;
        } else {
          apart =
              std::max(apart, std::fabs(same->second / kept - cell.weights[k]));
        }
      }
      apart = std::max(apart, std::fabs(sum - 1.0));
    }
    REQUIRE(alone == 0);
    REQUIRE(apart < 1e-10);
  }
}

TEST_CASE("Every number of threads gives the same cells across empty space",
          "[voronoi][thread]") {
#ifdef SEAMS_HAS_OPENMP
  struct Threads {
    int before = omp_get_max_threads();
    explicit Threads(int threads) { omp_set_num_threads(threads); }
    ~Threads() { omp_set_num_threads(before); }
    Threads(const Threads &) = delete;
    Threads &operator=(const Threads &) = delete;
  };
  const auto cut = [](const Cloud &cloud, int threads) {
    const Threads team(threads);
    return std::pair(chill::voronoiPacked(cloud, 0.0),
                     chill::voronoiFacetWeights(cloud, 0.0));
  };
  for (const auto &sample : largeFrames()) {
    CAPTURE(sample.first);
    const Cloud cloud = cloudOf(sample.second);
    const auto alone = cut(cloud, 1);
    REQUIRE(requirePowerCells(sample.second, alone.first, false) == 0);
    // Which thread makes the tree of a filled box, and which cells wait for it,
    // can change from call to call.
    const int calls = sample.first == "hole in a filled box" ? 6 : 1;
    for (const int threads : {2, 3, 4, 8}) {
      CAPTURE(threads);
      for (int call = 0; call < calls; ++call) {
        const auto team = cut(cloud, threads);
        requireSameBytes(alone.first, team.first);
        int unlike = 0;
        for (std::size_t site = 0; site < alone.second.size(); ++site) {
          const chill::VoronoiWeights &one = alone.second[site];
          const chill::VoronoiWeights &two = team.second[site];
          unlike += one.certified && two.certified &&
                            one.neighbours == two.neighbours &&
                            one.weights == two.weights &&
                            one.displacements == two.displacements
                        ? 0
                        : 1;
        }
        REQUIRE(unlike == 0);
      }
    }
  }
#else
  SKIP("the library has no threads");
#endif
}

TEST_CASE("Two sites in one place share a cell", "[voronoi]") {
  Frame frame = randomFrame({12.0, 13.0, 64.0}, 80, 0.0, 71, 0.2, 0.4);
  // Coordinates that a shift by a period does not round.
  constexpr std::size_t kDoubled = 17;
  frame.sites[kDoubled] = {3.25, 4.5, 20.75};
  const auto single = chill::voronoiFacetWeights(cloudOf(frame), 0.0);
  const auto last = static_cast<int>(frame.sites.size());
  for (const int periods : {0, 1, -2}) {
    CAPTURE(periods);
    Frame twice = frame;
    twice.sites.push_back({3.25, 4.5, 20.75 + 64.0 * periods});
    twice.radii.push_back(0.0);
    REQUIRE_THROWS_AS(ordinaryCells(twice), std::invalid_argument);
    REQUIRE_THROWS_AS(chill::voronoiCells(cloudOf(twice), 0.0),
                      std::invalid_argument);

    // The weights name one of the two sites for a face to their place.
    const auto weights = chill::voronoiFacetWeights(cloudOf(twice), 0.0);
    REQUIRE(weights.size() == single.size() + 1);
    const auto sharesOf = [&](const chill::VoronoiWeights &cell) {
      std::vector<std::pair<int, double>> shares;
      for (std::size_t k = 0; k < cell.neighbours.size(); ++k) {
        const int name = cell.neighbours[k];
        shares.emplace_back(name == last ? static_cast<int>(kDoubled) : name,
                            cell.weights[k]);
      }
      std::sort(shares.begin(), shares.end());
      return shares;
    };
    double apart = 0.0;
    for (std::size_t site = 0; site < weights.size(); ++site) {
      REQUIRE(weights[site].certified);
      const auto here = sharesOf(weights[site]);
      const auto there =
          sharesOf(single[site == single.size() ? kDoubled : site]);
      REQUIRE(here.size() == there.size());
      for (std::size_t k = 0; k < here.size(); ++k) {
        REQUIRE(here[k].first == there[k].first);
        apart = std::max(apart, std::fabs(here[k].second - there[k].second));
      }
    }
    REQUIRE(apart < 1e-10);
  }
}

TEST_CASE("Sites that all lie in one place share the cell of the lattice",
          "[voronoi]") {
  Frame heap;
  heap.box = {6.0, 7.0, 8.0};
  heap.sites.assign(100, {1.25, 2.5, 3.75});
  heap.radii.assign(heap.sites.size(), 0.0);
  REQUIRE_THROWS_AS(ordinaryCells(heap), std::invalid_argument);
  const std::vector<double> shares{42.0, 42.0, 48.0, 48.0, 56.0, 56.0};
  for (const auto &cell : chill::voronoiFacetWeights(cloudOf(heap), 0.0)) {
    REQUIRE(cell.certified);
    std::vector<double> weights = cell.weights;
    std::sort(weights.begin(), weights.end());
    REQUIRE(weights.size() == shares.size());
    for (std::size_t k = 0; k < shares.size(); ++k) {
      REQUIRE_THAT(weights[k], WithinAbs(shares[k] / 292.0, 1e-12));
    }
  }
}

TEST_CASE("A search that cannot give the cells says so", "[voronoi]") {
  SECTION("a first radius that is no length") {
    const Frame frame = randomFrame({12.0, 13.0, 50.0}, 60, 0.0, 81, 0.2, 0.4);
    REQUIRE(ordinaryCells(frame).complete);
    for (const double seed : {-1.0, std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()}) {
      CAPTURE(seed);
      const chill::VoronoiPacked cells = ordinaryCells(frame, seed);
      REQUIRE_FALSE(cells.complete);
      REQUIRE(cells.volumes.empty());
      for (const auto &cell :
           chill::voronoiFacetWeights(cloudOf(frame), seed)) {
        REQUIRE_FALSE(cell.certified);
      }
    }
  }
  SECTION("a coordinate that is not finite") {
    // The first box is filled and the second one half empty.
    for (Frame frame :
         {randomFrame({12.0, 13.0, 14.0}, 200, 0.0, 84),
          randomFrame({12.0, 13.0, 50.0}, 200, 0.0, 85, 0.2, 0.6)}) {
      REQUIRE(ordinaryCells(frame).complete);
      for (const double missing : {std::numeric_limits<double>::quiet_NaN(),
                                   std::numeric_limits<double>::infinity(),
                                   -std::numeric_limits<double>::infinity()}) {
        CAPTURE(frame.box.lz, missing);
        frame.sites[100][1] = missing;
        const auto cloud = cloudOf(frame);
        REQUIRE_THROWS_AS(chill::voronoiPacked(cloud, 0.0),
                          std::invalid_argument);
        REQUIRE_THROWS_AS(chill::voronoiCells(cloud, 0.0),
                          std::invalid_argument);
        REQUIRE_THROWS_AS(chill::voronoiFacetWeights(cloud, 0.0),
                          std::invalid_argument);
      }
    }
  }
  SECTION("a box too thin for the cells of two sites") {
    const Box thin{1.0, 1.0, 1e5};
    REQUIRE_THROWS_AS(ordinaryCells(randomFrame(thin, 2, 0.0, 82)),
                      std::invalid_argument);
    // The images of one site alone are known without a search.
    const chill::VoronoiPacked cells =
        ordinaryCells(randomFrame(thin, 1, 0.0, 83));
    REQUIRE(cells.complete);
    REQUIRE(cells.neighbours == std::vector<int>(6, 0));
    REQUIRE_THAT(cells.volumes[0], WithinAbs(1e5, 1e-6));
  }
}
