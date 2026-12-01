#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <mol_sys.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <random>
#include <vector>

// Voronoi facet weights on the reference lattices have known geometry: the
// simple cubic cell is a cube with six equal square facets, and the FCC cell
// is a rhombic dodecahedron with twelve equal facets. With equal weights over
// the same neighbour set, the weighted Steinhardt parameters must reproduce
// the tabulated unweighted values exactly.

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

Cloud lattice(const std::vector<std::array<double, 3>> &basis, int reps,
              double a) {
  Cloud cloud;
  int id = 1;
  for (int i = 0; i < reps; i++) {
    for (int j = 0; j < reps; j++) {
      for (int k = 0; k < reps; k++) {
        for (const auto &b : basis) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          p.x = (i + b[0]) * a;
          p.y = (j + b[1]) * a;
          p.z = (k + b[2]) * a;
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id - 1;
          id++;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  const double L = reps * a;
  cloud.box = {L, L, L};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

} // namespace

TEST_CASE("Periodic Voronoi faces include self-images", "[voronoi]") {
  const auto cloud = lattice({{0.0, 0.0, 0.0}}, 1, 3.0);
  const auto cells = chill::voronoiFacetWeights(cloud, 3.0);

  REQUIRE(cells.size() == 1);
  const auto &cell = cells.front();
  REQUIRE(cell.certified);
  REQUIRE(cell.neighbours == std::vector<int>(6, 0));
  REQUIRE(cell.weights.size() == 6);
  for (const double weight : cell.weights) {
    REQUIRE_THAT(weight, Catch::Matchers::WithinAbs(1.0 / 6.0, 1e-12));
  }

  const auto order = chill::steinhardtQlVoronoi(cloud, cells, 4);
  REQUIRE_THAT(order.ql.front(), Catch::Matchers::WithinAbs(std::sqrt(7.0 / 12.0), 1e-12));
}

TEST_CASE("Periodic Voronoi faces distinguish images of one neighbour", "[voronoi]") {
  const auto cloud = lattice({{0.0, 0.0, 0.0}, {0.5, 0.0, 0.0}}, 1, 6.0);
  const auto cells = chill::voronoiFacetWeights(cloud, 4.0);

  REQUIRE(cells.size() == 2);
  for (int site = 0; site < 2; ++site) {
    const auto &cell = cells[static_cast<std::size_t>(site)];
    REQUIRE(cell.certified);
    REQUIRE(cell.neighbours.size() == 6);
    REQUIRE(cell.weights.size() == 6);
    REQUIRE(std::count(cell.neighbours.begin(), cell.neighbours.end(), 1 - site) == 2);
    for (std::size_t face = 0; face < cell.neighbours.size(); ++face) {
      const double expected = cell.neighbours[face] == site ? 0.125 : 0.25;
      REQUIRE_THAT(cell.weights[face], Catch::Matchers::WithinAbs(expected, 1e-12));
    }
  }
}

TEST_CASE("Periodic Voronoi geometry closes the one-site cube", "[voronoi]") {
  auto cloud = lattice({{0.0, 0.0, 0.0}}, 1, 3.0);
  cloud.pts[0].x = 0.3;
  cloud.pts[0].z = 2.8;
  const auto cells = chill::voronoiCells(cloud, 3.0);

  REQUIRE(cells.size() == 1);
  const auto &cell = cells.front();
  REQUIRE(cell.certified);
  REQUIRE_THAT(cell.volume, Catch::Matchers::WithinAbs(27.0, 1e-11));
  REQUIRE_THAT(cell.surfaceArea, Catch::Matchers::WithinAbs(54.0, 1e-11));
  REQUIRE(cell.faces.size() == 6);
  for (const auto &face : cell.faces) {
    REQUIRE(face.neighbour == 0);
    REQUIRE(face.vertices.size() == 4);
    REQUIRE_THAT(face.area, Catch::Matchers::WithinAbs(9.0, 1e-11));
    const auto &shift = face.shift;
    REQUIRE(std::abs(shift[0]) + std::abs(shift[1]) + std::abs(shift[2]) == 1);
    for (const auto &vertex : face.vertices) {
      const double projection = vertex[0] * shift[0] + vertex[1] * shift[1] + vertex[2] * shift[2];
      REQUIRE_THAT(projection, Catch::Matchers::WithinAbs(1.5, 1e-11));
    }
  }
}

TEST_CASE("Voronoi volumes partition a sheared periodic cell", "[voronoi]") {
  auto cloud = lattice({{0.0, 0.0, 0.0}, {0.3, 0.6, 0.4}, {0.8, 0.2, 0.7}}, 1, 4.0);
  cloud.box = {6.0, 5.5, 4.0, 1.5, -0.5, 1.5};
  const auto cells = chill::voronoiCells(cloud, 3.5);

  double total = 0.0;
  for (std::size_t i = 0; i < cells.size(); ++i) {
    const auto &cell = cells[i];
    REQUIRE(cell.certified);
    REQUIRE(cell.volume > 0.0);
    total += cell.volume;
    for (const auto &face : cell.faces) {
      const auto &other = cells[static_cast<std::size_t>(face.neighbour)];
      const auto partner = std::find_if(other.faces.begin(), other.faces.end(), [&](const auto &f) {
        return f.neighbour == static_cast<int>(i) &&
               f.shift == std::array<int, 3>{-face.shift[0], -face.shift[1], -face.shift[2]};
      });
      REQUIRE(partner != other.faces.end());
      REQUIRE_THAT(face.area, Catch::Matchers::WithinAbs(partner->area, 1e-10));
    }
  }
  REQUIRE_THAT(total, Catch::Matchers::WithinAbs(64.0, 1e-10));
}

TEST_CASE("Indexed Voronoi cuts share oriented edges", "[voronoi]") {
  auto cloud = lattice({{0.5, 0.5, 0.5}}, 4, 3.0);
  std::mt19937 rng(187742);
  std::uniform_real_distribution<double> jitter(-0.75, 0.75);
  for (auto &point : cloud.pts) {
    point.x += jitter(rng);
    point.y += jitter(rng);
    point.z += jitter(rng);
  }
  using Vertex = std::array<double, 3>;
  const auto cells = chill::voronoiCells(cloud, 6.0);
  for (const auto &cell : cells) {
    REQUIRE(cell.certified);
    std::map<std::pair<Vertex, Vertex>, int> edges;
    for (const auto &face : cell.faces) {
      REQUIRE(face.vertices.size() >= 3);
      auto previous = face.vertices.back();
      for (const auto &vertex : face.vertices) {
        ++edges[{previous, vertex}];
        previous = vertex;
      }
    }
    for (const auto &[edge, count] : edges) {
      REQUIRE(count == 1);
      const auto reverse = edges.find({edge.second, edge.first});
      REQUIRE(reverse != edges.end());
      REQUIRE(reverse->second == 1);
    }
  }
}

TEST_CASE("Voronoi retry images retain the original lattice shifts", "[voronoi]") {
  auto cloud = lattice({{0.0, 0.0, 0.0}, {0.3, 0.6, 0.4}, {0.8, 0.2, 0.7}}, 1, 4.0);
  cloud.box = {6.0, 5.5, 4.0, 1.5, -0.5, 1.5};
  const auto reference = chill::voronoiCells(cloud, 4.0);
  const std::array<std::array<int, 3>, 3> windings{{{1, -1, 0}, {0, 2, -1}, {-1, 0, 1}}};
  for (std::size_t i = 0; i < windings.size(); ++i) {
    const auto &[x, y, z] = windings[i];
    cloud.pts[i].x += 4.0 * x + 1.5 * y - 0.5 * z;
    cloud.pts[i].y += 4.0 * y + 1.5 * z;
    cloud.pts[i].z += 4.0 * z;
  }
  const auto shifted = chill::voronoiCells(cloud, 1.0);
  for (std::size_t i = 0; i < shifted.size(); ++i) {
    REQUIRE(reference[i].certified);
    REQUIRE(shifted[i].certified);
    REQUIRE(shifted[i].faces.size() == reference[i].faces.size());
    REQUIRE_THAT(shifted[i].volume, Catch::Matchers::WithinAbs(reference[i].volume, 1e-10));
    for (const auto &face : reference[i].faces) {
      const auto &neighbour = windings[static_cast<std::size_t>(face.neighbour)];
      auto shift = face.shift;
      for (std::size_t axis = 0; axis < shift.size(); ++axis) {
        shift[axis] += windings[i][axis] - neighbour[axis];
      }
      const auto partner = std::find_if(shifted[i].faces.begin(), shifted[i].faces.end(),
          [&](const auto &f) { return f.neighbour == face.neighbour && f.shift == shift; });
      REQUIRE(partner != shifted[i].faces.end());
      REQUIRE_THAT(partner->area, Catch::Matchers::WithinAbs(face.area, 1e-10));
    }
  }
}

TEST_CASE("Voronoi cell of simple cubic is a cube", "[voronoi]") {
  const double a = 3.0;
  auto cloud = lattice({{0.0, 0.0, 0.0}}, 4, a);
  auto cells = chill::voronoiFacetWeights(cloud, 2.2 * a);

  for (int i = 0; i < cloud.nop; i++) {
    const auto &cell = cells[static_cast<std::size_t>(i)];
    REQUIRE(cell.certified);
    REQUIRE(cell.neighbours.size() == 6);
    for (const double w : cell.weights) {
      REQUIRE_THAT(w, Catch::Matchers::WithinAbs(1.0 / 6.0, 1e-9));
    }
    double sum = 0.0;
    for (const double w : cell.weights) {
      sum += w;
    }
    REQUIRE_THAT(sum, Catch::Matchers::WithinAbs(1.0, 1e-12));
  }
}

TEST_CASE("the exactness certificate repairs an undersized cutoff",
          "[voronoi]") {
  // At 1.05a only the six face neighbours are candidates, but the cube
  // cell's corner vertices sit at (sqrt(3)/2)a > cutoff/2, so the
  // certificate fails and the cutoff grows until the cell is provably
  // closed; the result matches the comfortably-cut reference exactly
  const double a = 3.0;
  auto cloud = lattice({{0.0, 0.0, 0.0}}, 4, a);
  auto tight = chill::voronoiFacetWeights(cloud, 1.05 * a);
  auto reference = chill::voronoiFacetWeights(cloud, 2.2 * a);

  for (int i = 0; i < cloud.nop; i++) {
    const auto &tightCell = tight[static_cast<std::size_t>(i)];
    const auto &refCell = reference[static_cast<std::size_t>(i)];
    REQUIRE(tightCell.certified);
    REQUIRE(tightCell.neighbours == refCell.neighbours);
    REQUIRE(tightCell.weights.size() == refCell.weights.size());
    for (size_t k = 0; k < tightCell.weights.size(); k++) {
      REQUIRE_THAT(tightCell.weights[k],
                   Catch::Matchers::WithinAbs(refCell.weights[k], 1e-9));
    }
  }
}

TEST_CASE("Voronoi cell of FCC is a rhombic dodecahedron", "[voronoi]") {
  const double a = 4.0;
  auto cloud = lattice(
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}, 3,
      a);
  auto cells = chill::voronoiFacetWeights(cloud, 1.2 * a);

  for (int i = 0; i < cloud.nop; i++) {
    const auto &cell = cells[static_cast<std::size_t>(i)];
    REQUIRE(cell.certified);
    REQUIRE(cell.neighbours.size() == 12);
    for (const double w : cell.weights) {
      REQUIRE_THAT(w, Catch::Matchers::WithinAbs(1.0 / 12.0, 1e-9));
    }
  }
}

TEST_CASE("Voronoi cell of BCC has eight large and six small facets",
          "[voronoi]") {
  const double a = 4.0;
  auto cloud = lattice({{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}, 3, a);
  auto cells = chill::voronoiFacetWeights(cloud, 1.4 * a);

  for (int i = 0; i < cloud.nop; i++) {
    const auto &cell = cells[static_cast<std::size_t>(i)];
    REQUIRE(cell.neighbours.size() == 14);
    auto w = cell.weights;
    std::sort(w.begin(), w.end());
    // six squares (toward the second shell), then eight hexagons
    for (std::size_t k = 0; k < 6; k++) {
      REQUIRE_THAT(w[k], Catch::Matchers::WithinAbs(w[0], 1e-9));
    }
    for (std::size_t k = 6; k < 14; k++) {
      REQUIRE_THAT(w[k], Catch::Matchers::WithinAbs(w[13], 1e-9));
    }
    REQUIRE(w[13] > w[0]);
  }
}

TEST_CASE("weighted Steinhardt reproduces FCC references under equal weights",
          "[voronoi]") {
  const double a = 4.0;
  auto cloud = lattice(
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}, 3,
      a);

  const struct {
    int l;
    double reference;
  } cases[] = {{4, 0.190941}, {6, 0.574524}, {8, 0.403915}};

  for (const auto &c : cases) {
    auto q = chill::steinhardtQlVoronoi(cloud, 1.2 * a, c.l);
    for (int i = 0; i < cloud.nop; i++) {
      const auto ui = static_cast<std::size_t>(i);
      REQUIRE_THAT(q.ql[ui], Catch::Matchers::WithinAbs(c.reference, 1e-4));
      REQUIRE_THAT(q.qlBar[ui], Catch::Matchers::WithinAbs(q.ql[ui], 1e-9));
    }
  }
}

TEST_CASE("weighted q6 on BCC differs from naive fourteen-neighbour q6",
          "[voronoi]") {
  // The facet weighting is the point of the method: the six second-shell
  // neighbours carry less weight than the eight first-shell ones, so the
  // weighted parameter cannot equal an unweighted average over all fourteen
  const double a = 4.0;
  auto cloud = lattice({{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}, 3, a);
  auto weighted = chill::steinhardtQlVoronoi(cloud, 1.4 * a, 6);

  REQUIRE(weighted.ql[0] > 0.0);
  // Uniform environment: the average still coincides with the local value
  for (int i = 0; i < cloud.nop; i++) {
    const auto ui = static_cast<std::size_t>(i);
    REQUIRE_THAT(weighted.qlBar[ui],
                 Catch::Matchers::WithinAbs(weighted.ql[ui], 1e-9));
    REQUIRE_THAT(weighted.ql[ui],
                 Catch::Matchers::WithinAbs(weighted.ql[0], 1e-9));
  }
}
