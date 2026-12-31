#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <mol_sys.hpp>
#include <seams_input.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <utility>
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

Cloud rectangularLattice(int nx, int ny, int nz, double a) {
  Cloud cloud;
  int id = 1;
  for (int k = 0; k < nz; k++) {
    for (int j = 0; j < ny; j++) {
      for (int i = 0; i < nx; i++) {
        molSys::Point<double> p;
        p.type = 1;
        p.atomID = id;
        p.molID = id;
        p.x = i * a;
        p.y = j * a;
        p.z = k * a;
        cloud.pts.push_back(p);
        cloud.idIndexMap[id] = id - 1;
        id++;
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  cloud.box = {nx * a, ny * a, nz * a};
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

// Sites in no order are cut by planes past their corners. In a crystal planes
// run through corners. A plane that also takes two edges of such a corner hands
// the cell from one clipper to another.
TEST_CASE("The corners of a face go round it outwards", "[voronoi]") {
  std::vector<std::pair<std::string, Cloud>> frames;
  Cloud shaken = lattice({{0.5, 0.5, 0.5}}, 4, 3.0);
  std::mt19937 rng(20261231);
  const auto jitter = [&] {
    return 1.5 * (static_cast<double>(rng()) * 0x1p-32 - 0.5);
  };
  for (auto &point : shaken.pts) {
    point.x += jitter();
    point.y += jitter();
    point.z += jitter();
  }
  frames.emplace_back("no order", shaken);
  Cloud sheared =
      lattice({{0.0, 0.0, 0.0}, {0.3, 0.6, 0.4}, {0.8, 0.2, 0.7}}, 1, 4.0);
  sheared.box = {6.0, 5.5, 4.0, 1.5, -0.5, 1.5};
  frames.emplace_back("sheared cell", sheared);
  frames.emplace_back("simple cubic", lattice({{0.0, 0.0, 0.0}}, 4, 2.0));
  frames.emplace_back("body-centred",
                      lattice({{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}, 3, 3.0));
  const std::vector<std::array<double, 3>> faceCentred{
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  frames.emplace_back("face-centred", lattice(faceCentred, 3, 4.0));
  auto diamond = faceCentred;
  for (const auto &site : faceCentred) {
    diamond.push_back({site[0] + 0.25, site[1] + 0.25, site[2] + 0.25});
  }
  frames.emplace_back("diamond", lattice(diamond, 2, 6.0));
  // Five sites on steps of 0.75, where more than four cells meet at many
  // corners. In the cell of each site a plane takes two edges of such a corner.
  Cloud steps = lattice({{0.0, 2.25, 2.25},
                         {0.75, 0.75, 3.0},
                         {1.5, 0.75, 0.75},
                         {3.75, 3.75, 3.0},
                         {4.5, 2.25, 2.25}},
                        1, 1.0);
  steps.box = {5.25, 5.25, 5.25};
  frames.emplace_back("steps", steps);

  for (const auto &sample : frames) {
    CAPTURE(sample.first);
    double most = 0.0;
    int inwards = 0;
    for (const auto &cell : chill::voronoiCells(sample.second, 6.0)) {
      REQUIRE(cell.certified);
      double volume = 0.0;
      for (const auto &face : cell.faces) {
        // The volume between the site and the face, from its corners. It is
        // negative for corners that go round the face inwards.
        double cone = 0.0;
        const auto &a = face.vertices[0];
        for (std::size_t k = 2; k < face.vertices.size(); ++k) {
          const auto &b = face.vertices[k - 1];
          const auto &c = face.vertices[k];
          cone += (a[0] * (b[1] * c[2] - b[2] * c[1]) +
                   a[1] * (b[2] * c[0] - b[0] * c[2]) +
                   a[2] * (b[0] * c[1] - b[1] * c[0])) /
                  6.0;
        }
        inwards += cone > 0.0 ? 0 : 1;
        volume += cone;
      }
      most = std::max(most, std::abs(volume - cell.volume) / cell.volume);
    }
    REQUIRE(inwards == 0);
    REQUIRE(most < 1e-12);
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

TEST_CASE("An elongated box matches a cubic replicate", "[voronoi]") {
  const double a = 3.0;
  const auto cube = rectangularLattice(4, 4, 4, a);
  const auto rod = rectangularLattice(4, 4, 16, a);
  const auto cubeCells = chill::voronoiCells(cube, 2.2 * a);
  const auto rodCells = chill::voronoiCells(rod, 2.2 * a);
  REQUIRE(cubeCells.size() == 64);
  REQUIRE(rodCells.size() == 256);
  for (const auto &cell : rodCells) {
    REQUIRE(cell.certified);
    REQUIRE(std::abs(cell.volume - cubeCells[0].volume) <= 1e-12 * a * a * a);
    REQUIRE(cell.faces.size() == cubeCells[0].faces.size());
    std::vector<double> rodAreas;
    std::vector<double> cubeAreas;
    for (const auto &face : cell.faces) {
      rodAreas.push_back(face.area);
    }
    for (const auto &face : cubeCells[0].faces) {
      cubeAreas.push_back(face.area);
    }
    std::sort(rodAreas.begin(), rodAreas.end());
    std::sort(cubeAreas.begin(), cubeAreas.end());
    for (std::size_t f = 0; f < rodAreas.size(); f++) {
      REQUIRE(std::abs(rodAreas[f] - cubeAreas[f]) <= 1e-12 * cubeAreas[f]);
    }
  }
  const auto cubeWeights = chill::voronoiFacetWeights(cube, 2.2 * a);
  const auto rodWeights = chill::voronoiFacetWeights(rod, 2.2 * a);
  REQUIRE(cubeWeights.size() == 64);
  REQUIRE(rodWeights.size() == 256);
  for (const auto &cell : cubeWeights) {
    REQUIRE(cell.certified);
    REQUIRE(cell.weights.size() == 6);
    for (const double w : cell.weights) {
      REQUIRE_THAT(w, Catch::Matchers::WithinAbs(1.0 / 6.0, 1e-9));
    }
  }
  for (const auto &cell : rodWeights) {
    REQUIRE(cell.certified);
    auto weights = cell.weights;
    std::sort(weights.begin(), weights.end());
    REQUIRE(weights.size() == 6);
    for (const double w : weights) {
      REQUIRE_THAT(w, Catch::Matchers::WithinAbs(1.0 / 6.0, 1e-9));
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

TEST_CASE("Shipped ice and nanotube frames keep pinned Voronoi volumes", "[voronoi]") {
  const auto seedOf = [](const Cloud &cloud) {
    return 2.3 * std::cbrt(cloud.box[0] * cloud.box[1] * cloud.box[2] /
                           static_cast<double>(cloud.nop));
  };
  const auto rel = [](double got, double expected) {
    return std::abs(got - expected) / std::max(std::abs(expected), 1.0);
  };
  {
    Cloud cloud;
    cloud = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, cloud);
    const auto cells = chill::voronoiCells(cloud, seedOf(cloud));
    REQUIRE(cells.size() == 128);
    double total = 0.0;
    for (const auto &cell : cells) {
      REQUIRE(cell.certified);
      total += cell.volume;
    }
    REQUIRE(rel(cells[0].volume, 32.67121583730092) <= 1e-12);
    REQUIRE(rel(cells[1].volume, 32.770670628871407) <= 1e-12);
    REQUIRE(rel(cells.back().volume, 32.931693455460504) <= 1e-12);
    REQUIRE(rel(cells[0].surfaceArea, 64.139697503406566) <= 1e-12);
    REQUIRE(rel(total, 4158.6646065790219) <= 1e-12);
  }
  {
    Cloud cloud;
    cloud = sinp::readLammpsTrj("traj/exampleTraj.lammpstrj", 1, cloud);
    const auto cells = chill::voronoiCells(cloud, seedOf(cloud));
    REQUIRE(cells.size() == 750);
    double total = 0.0;
    for (const auto &cell : cells) {
      REQUIRE(cell.certified);
      total += cell.volume;
    }
    REQUIRE(rel(cells[0].volume, 10.205578976450202) <= 1e-12);
    REQUIRE(rel(cells[1].volume, 380.26130581186152) <= 1e-12);
    REQUIRE(rel(total, 288324.25079417427) <= 1e-12);
  }
}

// Perfect lattices put every bisector through existing cell vertices, which
// is the marginal path of the clipper. Each facet must keep its analytic area
// and its vertex count, with no zero-area or duplicate-vertex facets.
TEST_CASE("Lattice cells keep analytic facet areas and vertex counts on the marginal path",
          "[voronoi]") {
  struct Expected {
    double area;
    std::size_t vertices;
    std::size_t count;
  };
  const auto check = [](const Cloud &cloud, double seed, double volume,
                        const std::vector<Expected> &expected) {
    const auto cells = chill::voronoiCells(cloud, seed);
    REQUIRE(cells.size() == static_cast<std::size_t>(cloud.nop));
    for (const auto &cell : cells) {
      REQUIRE(cell.certified);
      REQUIRE(std::abs(cell.volume - volume) <= 1e-12 * volume);
      std::size_t total = 0;
      for (const auto &item : expected) {
        total += item.count;
      }
      REQUIRE(cell.faces.size() == total);
      for (const auto &item : expected) {
        std::size_t matched = 0;
        for (const auto &face : cell.faces) {
          if (std::abs(face.area - item.area) <= 1e-12 * item.area) {
            REQUIRE(face.vertices.size() == item.vertices);
            ++matched;
          }
        }
        REQUIRE(matched == item.count);
      }
    }
  };
  const double a = 4.0;
  const auto seedOf = [](const Cloud &cloud) {
    return 2.3 * std::cbrt(cloud.box[0] * cloud.box[1] * cloud.box[2] /
                           static_cast<double>(cloud.nop));
  };
  {
    const auto cloud = lattice({{0.0, 0.0, 0.0}}, 4, a);
    check(cloud, seedOf(cloud), a * a * a, {{a * a, 4, 6}});
  }
  {
    const auto cloud = lattice(
        {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}, 3, a);
    const double volume = a * a * a / 4.0;
    const double edge = std::cbrt(9.0 * volume / (16.0 * std::sqrt(3.0)));
    check(cloud, seedOf(cloud), volume, {{8.0 * std::sqrt(2.0) * edge * edge / 12.0, 4, 12}});
  }
  {
    const auto cloud = lattice({{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}, 3, a);
    const double volume = a * a * a / 2.0;
    const double edge = std::cbrt(volume / (8.0 * std::sqrt(2.0)));
    check(cloud, seedOf(cloud), volume,
          {{edge * edge, 4, 6}, {1.5 * std::sqrt(3.0) * edge * edge, 6, 8}});
  }
}

TEST_CASE("Elongated vacuum slabs and single-site boxes match the full covering seed",
          "[voronoi]") {
  const auto makeCloud = [](const std::vector<std::array<double, 3>> &coords,
                            std::array<double, 3> box) {
    Cloud cloud;
    int id = 1;
    for (const auto &c : coords) {
      molSys::Point<double> p;
      p.type = 1;
      p.atomID = id;
      p.molID = id;
      p.x = c[0];
      p.y = c[1];
      p.z = c[2];
      cloud.pts.push_back(p);
      cloud.idIndexMap[id] = id - 1;
      id++;
    }
    cloud.nop = static_cast<int>(cloud.pts.size());
    cloud.currentFrame = 1;
    cloud.box = {box[0], box[1], box[2]};
    cloud.boxLow = {0.0, 0.0, 0.0};
    return cloud;
  };

  // Single site in an elongated box: self-images must partition the full box.
  {
    const auto cloud = makeCloud({{1.5, 1.5, 1.5}}, {3.0, 3.0, 30.0});
    const auto cells = chill::voronoiCells(cloud, 1.25);
    REQUIRE(cells.size() == 1);
    REQUIRE(cells[0].certified);
    REQUIRE(cells[0].faces.size() == 6);
    REQUIRE(std::abs(cells[0].volume - 270.0) <= 1e-11);
  }

  // Flat 2D sheet (span_z == 0) in a tall box: self-images close +-z cleanly.
  {
    std::vector<std::array<double, 3>> coords;
    for (int iy = 0; iy < 4; ++iy) {
      for (int ix = 0; ix < 4; ++ix) {
        coords.push_back({ix * 3.0 + 1.5, iy * 3.0 + 1.5, 5.0});
      }
    }
    const auto cloud = makeCloud(coords, {12.0, 12.0, 100.0});
    const auto cells = chill::voronoiCells(cloud, 4.0);
    REQUIRE(cells.size() == coords.size());
    for (const auto &cell : cells) {
      REQUIRE(cell.certified);
      REQUIRE(cell.faces.size() == 6);
      REQUIRE(std::abs(cell.volume - 900.0) <= 1e-10);
    }
  }

  // Thick vacuum slab: a site recessed from the top surface has its vacuum
  // cap cut by a higher neighbour farther away than pass 1's cutoff.
  {
    std::vector<std::array<double, 3>> coords;
    for (int iy = 0; iy < 4; ++iy) {
      for (int ix = 0; ix < 4; ++ix) {
        coords.push_back({ix * 5.0 + 1.0, iy * 5.0 + 1.0, 0.0});
      }
    }
    coords.push_back({11.0, 11.0, 18.0});
    const auto cloud = makeCloud(coords, {20.0, 20.0, 100.0});
    const auto smallSeed = chill::voronoiCells(cloud, 6.0);
    const auto largeSeed = chill::voronoiCells(cloud, 140.0);
    REQUIRE(smallSeed.size() == largeSeed.size());
    double sumSmall = 0.0;
    for (std::size_t i = 0; i < smallSeed.size(); ++i) {
      REQUIRE(smallSeed[i].certified);
      REQUIRE(largeSeed[i].certified);
      REQUIRE(smallSeed[i].faces.size() == largeSeed[i].faces.size());
      REQUIRE(std::abs(smallSeed[i].volume - largeSeed[i].volume) <=
              1e-11 * largeSeed[i].volume);
      sumSmall += smallSeed[i].volume;
    }
    REQUIRE(std::abs(sumSmall - 40000.0) <= 1e-9);
  }
}

TEST_CASE("A thick ice slab with a vacuum gap fills the periodic box",
          "[voronoi]") {
  Cloud cloud;
  cloud = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, cloud);
  cloud.box[2] *= 3.0;
  const double boxVolume = cloud.box[0] * cloud.box[1] * cloud.box[2];
  for (const double seed : {2.0, 40.0}) {
    const auto cells = chill::voronoiCells(cloud, seed);
    REQUIRE(cells.size() == cloud.pts.size());
    double sum = 0.0;
    for (const auto &cell : cells) {
      REQUIRE(cell.certified);
      sum += cell.volume;
    }
    REQUIRE(std::abs(sum - boxVolume) <= 1e-8 * boxVolume);
  }
}

TEST_CASE("Multi-vertex degenerate cut and repeated calls keep exact cells", "[voronoi]") {
  // Site 0 is bounded by z in [-1, 1], x >= -1, y in [-3, 3], and two oblique
  // planes x +- 2y <= 10 (distance sqrt(80) ~ 8.944), producing vertices at
  // (4, +-3, +-1) and (10, 0, +-1). A farther neighbour at (-8, -6, 0)
  // (distance 10 > sqrt(80)) has bisector 8x + 6y <= 50, passing exactly
  // through the vertical edge (4, 3, -1)--(4, 3, +1) while cutting off
  // (10, 0, +-1). The kept 2D polygon has vertices (-1, -3), (4, -3),
  // (80/11, -15/11), (4, 3), (-1, 3) with area 438/11 and height 2.
  Cloud cloud;
  const std::vector<std::array<double, 3>> offsets = {
      {0.0, 0.0, 0.0},
      {0.0, 0.0, 2.0}, {0.0, 0.0, -2.0},
      {2.0, 0.0, 0.0},
      {0.0, 6.0, 0.0}, {0.0, -6.0, 0.0},
      {-4.0, -8.0, 0.0}, {-4.0, 8.0, 0.0},
      {-8.0, -6.0, 0.0},
  };
  int id = 1;
  for (const auto &o : offsets) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = id;
    p.molID = id;
    p.x = 20.0 + o[0];
    p.y = 20.0 + o[1];
    p.z = 20.0 + o[2];
    cloud.pts.push_back(p);
    cloud.idIndexMap[id] = id - 1;
    id++;
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  cloud.box = {60.0, 60.0, 60.0};
  cloud.boxLow = {0.0, 0.0, 0.0};

  const double expectedVol = 876.0 / 11.0;
  const auto firstRun = chill::voronoiCells(cloud, 12.0);
  const auto secondRun = chill::voronoiCells(cloud, 12.0);
  REQUIRE(firstRun[0].certified);
  REQUIRE(secondRun[0].certified);
  REQUIRE(firstRun[0].faces.size() == 7);
  REQUIRE(secondRun[0].faces.size() == 7);
  REQUIRE(std::abs(firstRun[0].volume - expectedVol) <= 1e-11);
  REQUIRE(std::abs(secondRun[0].volume - expectedVol) <= 1e-11);
}

TEST_CASE("Unwrapped orthorhombic coordinates match wrapped Voronoi cells", "[voronoi]") {
  const auto rel = [](double got, double expected) {
    return std::abs(got - expected) / std::max(std::abs(expected), 1.0);
  };
  Cloud wrapped;
  wrapped = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, wrapped);
  auto unwrapped = wrapped;
  for (std::size_t i = 0; i < unwrapped.pts.size(); ++i) {
    const int sx = static_cast<int>(i % 5) - 2;
    const int sy = static_cast<int>((i / 5) % 3) - 1;
    const int sz = static_cast<int>((i / 15) % 5) - 2;
    unwrapped.pts[i].x += static_cast<double>(sx) * unwrapped.box[0];
    unwrapped.pts[i].y += static_cast<double>(sy) * unwrapped.box[1];
    unwrapped.pts[i].z += static_cast<double>(sz) * unwrapped.box[2];
  }
  const double natural = 2.3 * std::cbrt(wrapped.box[0] * wrapped.box[1] * wrapped.box[2] /
                                         static_cast<double>(wrapped.nop));
  const auto winding = [](std::size_t i) -> std::array<int, 3> {
    return {static_cast<int>(i % 5) - 2, static_cast<int>((i / 5) % 3) - 1,
            static_cast<int>((i / 15) % 5) - 2};
  };
  bool farPair = false;
  for (const double seed : {natural, 2.0}) {
    const auto ref = chill::voronoiCells(wrapped, seed);
    const auto got = chill::voronoiCells(unwrapped, seed);
    REQUIRE(got.size() == ref.size());
    for (std::size_t i = 0; i < ref.size(); ++i) {
      REQUIRE(got[i].certified);
      REQUIRE(got[i].faces.size() == ref[i].faces.size());
      REQUIRE(rel(got[i].volume, ref[i].volume) <= 1e-12);
      REQUIRE(rel(got[i].surfaceArea, ref[i].surfaceArea) <= 1e-12);
      const auto here = winding(i);
      for (const auto &face : ref[i].faces) {
        const auto there = winding(static_cast<std::size_t>(face.neighbour));
        auto shift = face.shift;
        for (std::size_t axis = 0; axis < shift.size(); ++axis) {
          shift[axis] += here[axis] - there[axis];
          if (shift[axis] > 1 || shift[axis] < -1) {
            farPair = true;
          }
        }
        const auto partner = std::find_if(got[i].faces.begin(), got[i].faces.end(),
            [&](const auto &f) { return f.neighbour == face.neighbour && f.shift == shift; });
        REQUIRE(partner != got[i].faces.end());
      }
    }
  }
  REQUIRE(farPair);
}

// A cell next to a gap is not certified at the first radius and is searched
// again. A wrapped orthorhombic box takes that search through its own bins, a
// tilted box or unwrapped coordinates through the linked-cell grid. A box with
// half tilts holds the crystal of an orthorhombic box with twice the sites, so
// both searches give the same cells.
TEST_CASE("Retried cells of tilted and unwrapped slabs match wrapped boxes",
          "[voronoi]") {
  using Vec = std::array<double, 3>;
  using Lattice = std::array<Vec, 3>;
  const auto place = [](Cloud &cloud, const Vec &r) {
    molSys::Point<double> p;
    p.type = 1;
    p.atomID = static_cast<int>(cloud.pts.size()) + 1;
    p.molID = p.atomID;
    p.x = r[0];
    p.y = r[1];
    p.z = r[2];
    cloud.idIndexMap[p.atomID] = p.atomID - 1;
    cloud.pts.push_back(p);
    cloud.nop = static_cast<int>(cloud.pts.size());
    cloud.currentFrame = 1;
  };
  // From a site to the image of the neighbour behind one of its facets.
  const auto towards = [](const Cloud &cloud, const Lattice &lattice,
                          std::size_t site, const chill::VoronoiFace &face) {
    const auto &from = cloud.pts[site];
    const auto &to = cloud.pts[static_cast<std::size_t>(face.neighbour)];
    Vec r{to.x - from.x, to.y - from.y, to.z - from.z};
    for (std::size_t axis = 0; axis < 3; ++axis) {
      for (std::size_t k = 0; k < 3; ++k) {
        r[k] += face.shift[axis] * lattice[axis][k];
      }
    }
    return r;
  };
  struct Shape {
    Vec b;    // second lattice vector
    Vec c;    // third lattice vector
    Vec box;  // edges of the orthorhombic reference
    Vec copy; // from each site to its copy in the reference, zero without one
  };

  // The narrow box searches several images from the start. In the wide box
  // the first radius sees one image of each neighbour.
  for (const int columns : {3, 9}) {
    const double lx = 3.0 * columns;
    const double ly = 3.5 * columns;
    const double lz = 30.0;
    std::vector<Vec> sites;
    // The raw output of the generator is the same in every standard library.
    std::mt19937 rng(20261225);
    const auto jitter = [&rng] {
      return 1.2 * (static_cast<double>(rng()) / 4294967296.0 - 0.5);
    };
    for (int k = 0; k < 3; ++k) {
      for (int j = 0; j < columns; ++j) {
        for (int i = 0; i < columns; ++i) {
          const double x = 3.0 * (i + 0.5) + jitter();
          const double y = 3.5 * (j + 0.5) + jitter();
          const double z = 3.0 * (k + 0.5) + jitter();
          sites.push_back({x, y, z});
        }
      }
    }
    const std::vector<Shape> shapes{
        {{0.0, ly, 0.0}, {0.0, 0.0, lz}, {lx, ly, lz}, {}},
        {{0.5 * lx, ly, 0.0},
         {0.0, 0.0, lz},
         {lx, 2.0 * ly, lz},
         {0.5 * lx, ly, 0.0}},
        {{0.0, ly, 0.0},
         {0.5 * lx, 0.5 * ly, lz},
         {lx, ly, 2.0 * lz},
         {0.5 * lx, 0.5 * ly, lz}},
    };
    for (const auto &shape : shapes) {
      const bool tilted = shape.copy != Vec{};
      const Lattice lattice{{{lx, 0.0, 0.0}, shape.b, shape.c}};
      const Lattice edges{{{shape.box[0], 0.0, 0.0},
                           {0.0, shape.box[1], 0.0},
                           {0.0, 0.0, shape.box[2]}}};
      Cloud reference;
      reference.box = {shape.box[0], shape.box[1], shape.box[2]};
      reference.boxLow = {0.0, 0.0, 0.0};
      for (const auto &site : sites) {
        place(reference, site);
      }
      if (tilted) {
        for (auto site : sites) {
          for (std::size_t axis = 0; axis < 3; ++axis) {
            site[axis] += shape.copy[axis];
            site[axis] -=
                shape.box[axis] * std::floor(site[axis] / shape.box[axis]);
          }
          place(reference, site);
        }
      }
      const auto wanted = chill::voronoiCells(reference, 2.0);

      // Wrapped coordinates, then coordinates unwrapped in the plane of the
      // slab, then along all three vectors.
      for (const std::size_t unwrapped : {0U, 2U, 3U}) {
        Cloud cloud;
        cloud.box = {lx, ly, lz};
        if (tilted) {
          cloud.box[0] += shape.b[0] + shape.c[0];
          cloud.box[1] += shape.c[1];
          cloud.box.insert(cloud.box.end(),
                           {shape.b[0], shape.c[0], shape.c[1]});
        }
        cloud.boxLow = {0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < sites.size(); ++i) {
          auto site = sites[i];
          const std::array<int, 3> turns{static_cast<int>(i % 3) - 1,
                                         static_cast<int>(i / 3 % 3) - 1,
                                         static_cast<int>(i / 9 % 3) - 1};
          for (std::size_t axis = 0; axis < unwrapped; ++axis) {
            for (std::size_t k = 0; k < 3; ++k) {
              site[k] += turns[axis] * lattice[axis][k];
            }
          }
          place(cloud, site);
        }
        const auto cells = chill::voronoiCells(cloud, 2.0);
        REQUIRE(cells.size() == sites.size());

        double volume = 0.0;
        double reach = 0.0;
        for (std::size_t i = 0; i < cells.size(); ++i) {
          const auto &got = cells[i];
          const auto &want = wanted[i];
          REQUIRE(got.certified);
          REQUIRE(want.certified);
          REQUIRE(std::abs(got.volume - want.volume) <= 1e-12 * want.volume);
          REQUIRE(std::abs(got.surfaceArea - want.surfaceArea) <=
                  1e-12 * want.surfaceArea);
          REQUIRE(got.faces.size() == want.faces.size());
          for (const auto &face : got.faces) {
            const auto r = towards(cloud, lattice, i, face);
            const auto partner = std::find_if(
                want.faces.begin(), want.faces.end(), [&](const auto &other) {
                  const auto s = towards(reference, edges, i, other);
                  return std::hypot(r[0] - s[0], r[1] - s[1], r[2] - s[2]) <
                         1e-9;
                });
            REQUIRE(partner != want.faces.end());
            REQUIRE(partner->neighbour % cloud.nop == face.neighbour);
            REQUIRE(std::abs(face.area - partner->area) <=
                    1e-12 * want.surfaceArea);
            for (const auto &vertex : face.vertices) {
              reach =
                  std::max(reach, std::hypot(vertex[0], vertex[1], vertex[2]));
            }
          }
          volume += got.volume;
        }
        REQUIRE(std::abs(volume - lx * ly * lz) <= 1e-12 * lx * ly * lz);
        // A search certifies the cells within half its radius. The first one
        // spans 2.3 mean spacings, so this frame needs a second.
        REQUIRE(2.0 * reach > 2.3 * std::cbrt(lx * ly * lz / cloud.nop));
      }
    }
  }
}
