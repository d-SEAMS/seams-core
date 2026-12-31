#include "power_cells.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <generic.hpp>
#include <site_tree.hpp>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// A search in the tree of boxes has to find every image that a list of all
// images holds, whatever the box looks like and however the sites lie in it.

namespace {

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using namespace dseams_test::cells;
using seams::sites::Gathered;
using seams::sites::Image;
using seams::sites::Lattice;
using seams::sites::latticeOf;
using seams::sites::latticeVector;
using seams::sites::Multiples;
using seams::sites::SiteTree;

// An image of a site, named as in a list of neighbours: the site, and the box
// vectors from the place that the frame gives for it.
using Named = std::pair<int, Shift>;

// Calls take(vector, shift) for every image of a vector within a radius. A box
// vector changes one share of a point in the box, and a ball spans its radius
// over the distance of two faces of that share.
template <typename Take>
void imagesWithin(const Box &box, const Vec3 &vector, double radius,
                  const Take &take) {
  const std::array<Vec3, 3> edges{box.at(1.0, 0.0, 0.0), box.at(0.0, 1.0, 0.0),
                                  box.at(0.0, 0.0, 1.0)};
  Shift low{};
  Shift high{};
  for (std::size_t k = 0; k < 3; ++k) {
    const Vec3 across = cross(edges[(k + 1) % 3], edges[(k + 2) % 3]);
    const double share = dot(across, vector) / box.volume();
    const double span = radius * std::sqrt(dot(across, across)) / box.volume();
    low[k] = static_cast<int>(std::ceil(-share - span)) - 1;
    high[k] = static_cast<int>(std::floor(-share + span)) + 1;
  }
  for (int k = low[2]; k <= high[2]; ++k) {
    for (int j = low[1]; j <= high[1]; ++j) {
      for (int i = low[0]; i <= high[0]; ++i) {
        const Vec3 image = plus(vector, box.at(i, j, k));
        if (dot(image, image) <= radius * radius) {
          take(image, Shift{i, j, k});
        }
      }
    }
  }
}

gen::FracBox fracOf(const Box &box) {
  return gen::makeFracBox(cloudOf({box, {{0.0, 0.0, 0.0}}, {0.0}}));
}

SiteTree treeOf(const Frame &frame, bool spheres = false) {
  std::vector<double> xyz;
  for (const Vec3 &site : frame.sites) {
    xyz.insert(xyz.end(), site.begin(), site.end());
  }
  const gen::FracBox box = fracOf(frame.box);
  const Lattice lattice = latticeOf(box);
  if (spheres) {
    return {box, lattice, xyz, frame.radii,
            *std::max_element(frame.radii.begin(), frame.radii.end())};
  }
  return {box, lattice, xyz};
}

// No point is farther than this from the lattice of a box.
double coveringOf(const Box &box) { return latticeOf(fracOf(box)).covering; }

// The edge of the cube that a site has for itself on average.
double spacingOf(const SiteTree &tree) {
  double crowd = 0.0;
  for (std::size_t leaf = 0; leaf < tree.leaves(); ++leaf) {
    const auto [first, last] = tree.places(leaf);
    crowd +=
        static_cast<double>(last - first) / std::pow(tree.spacing(leaf), 3);
  }
  return std::cbrt(static_cast<double>(tree.sites()) / crowd);
}

// Frames with one last box and with many, in boxes that lean little and far,
// thin and long ones, with sites in one layer, in one plane, at one place and
// periods away.
std::vector<std::pair<std::string, Frame>> treeFrames() {
  std::vector<std::pair<std::string, Frame>> frames;
  frames.emplace_back(
      "one site", randomFrame({4.0, 5.0, 6.0, 1.0, -1.5, 2.0}, 1, 1.5, 101));
  frames.emplace_back(
      "five sites", randomFrame({5.0, 6.0, 4.5, 1.5, -1.0, 2.0}, 5, 1.5, 102));
  frames.emplace_back("one last box",
                      randomFrame({8.0, 9.0, 7.0}, 16, 1.5, 103));
  frames.emplace_back(
      "two last boxes",
      randomFrame({8.0, 9.0, 7.0, 3.0, -2.0, 3.0}, 17, 1.5, 104));
  frames.emplace_back(
      "tilted", randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 1.5, 105));
  frames.emplace_back(
      "leaning far",
      randomFrame({10.0, 9.0, 8.0, 27.0, -35.0, 22.0}, 60, 1.5, 106));
  frames.emplace_back("thin", randomFrame({3.0, 20.0, 19.0}, 70, 1.5, 107));
  frames.emplace_back("long", randomFrame({6.0, 6.0, 80.0}, 40, 1.5, 108));
  frames.emplace_back("layer",
                      randomFrame({12.0, 12.0, 60.0}, 90, 1.5, 109, 0.3, 0.5));
  frames.emplace_back("plane",
                      randomFrame({12.0, 13.0, 11.0}, 50, 1.5, 110, 0.4, 0.4));
  Frame away = randomFrame({12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 1.5, 111);
  std::mt19937_64 source(112);
  for (Vec3 &site : away.sites) {
    const int i = static_cast<int>(source() % 7U) - 3;
    const int j = static_cast<int>(source() % 7U) - 3;
    const int k = static_cast<int>(source() % 7U) - 3;
    site = plus(site, away.box.at(i, j, k));
  }
  frames.emplace_back("periods away", std::move(away));
  Frame heap = randomFrame({9.0, 8.0, 10.0}, 60, 1.5, 113);
  std::fill(heap.sites.begin() + 10, heap.sites.begin() + 50, heap.sites[3]);
  frames.emplace_back("forty at one place", std::move(heap));
  // Enough sites for a team to make the tree.
  frames.emplace_back(
      "many", randomFrame({33.0, 31.0, 35.0, 6.0, -4.0, 8.0}, 2500, 1.5, 114));
  return frames;
}

std::vector<Box> leaningBoxes() {
  return {{4.0, 5.0, 6.0},
          {3.0, 3.0, 3.0},
          {4.0, 5.0, 6.0, 1.0, -1.5, 2.0},
          {4.0, 2.0 * std::sqrt(3.0), 5.0, -2.0},
          {5.0, 5.0, 5.0, 2.4, 2.4, 2.4},
          {5.0, 5.0, 5.0, -2.4, -2.4, -2.4},
          {5.0, 5.0, 5.0, 2.4, -2.4, 2.4},
          {10.0, 9.0, 8.0, 27.0, -35.0, 22.0},
          {1.0, 9.0, 12.0, 4.4, -3.3, 25.1}};
}

// The volume that three vectors span, in boxes.
std::int64_t spanOf(const Multiples &a, const Multiples &b,
                    const Multiples &c) {
  return a[0] * (b[1] * c[2] - b[2] * c[1]) -
         a[1] * (b[0] * c[2] - b[2] * c[0]) +
         a[2] * (b[0] * c[1] - b[1] * c[0]);
}

void requireReduced(const Box &box) {
  CAPTURE(box.lx, box.ly, box.lz, box.xy, box.xz, box.yz);
  const gen::FracBox frac = fracOf(box);
  const Lattice lattice = latticeOf(frac);
  const auto &faces = lattice.faces;
  const auto &basis = lattice.basis;
  const auto lengthOf = [](const Lattice::Vector &one) {
    return std::sqrt(dot(one.vector, one.vector));
  };
  for (std::size_t k = 0; k < 3; ++k) {
    REQUIRE(faces[0].times[k] + faces[1].times[k] + faces[2].times[k] +
                faces[3].times[k] ==
            0);
  }
  const std::int64_t four =
      spanOf(faces[0].times, faces[1].times, faces[2].times);
  const std::int64_t three =
      spanOf(basis[0].times, basis[1].times, basis[2].times);
  REQUIRE(four * four == 1);
  REQUIRE(three * three == 1);
  // An angle goes by its two vectors alone, however long another one is.
  double acute = 0.0;
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = i + 1; j < 4; ++j) {
      acute = std::max(acute, dot(faces[i].vector, faces[j].vector) /
                                  (lengthOf(faces[i]) * lengthOf(faces[j])));
    }
  }
  REQUIRE(acute < 1e-12);
  REQUIRE(lengthOf(basis[0]) <= lengthOf(basis[1]) * (1.0 + 1e-12));
  REQUIRE(lengthOf(basis[1]) <= lengthOf(basis[2]) * (1.0 + 1e-12));
  REQUIRE_THAT(lattice.covering,
               WithinRel(0.5 * (lengthOf(basis[0]) + lengthOf(basis[1]) +
                                lengthOf(basis[2])),
                         1e-14));
  const double wide =
      box.lx + std::hypot(box.xy, box.ly) + std::hypot(box.xz, box.yz, box.lz);
  for (const Lattice::Vector &face : faces) {
    const Vec3 apart = minus(face.vector, latticeVector(frac, face.times));
    double most = 0.0;
    for (const std::int64_t times : face.times) {
      most = std::max(most, std::fabs(static_cast<double>(times)));
    }
    REQUIRE(std::sqrt(dot(apart, apart)) <= 1e-14 * most * wide);
  }
}

} // namespace

TEST_CASE("Layers of a stack come from the nearest one on", "[site_tree]") {
  std::mt19937_64 source(1);
  for (int round = 0; round < 500; ++round) {
    const double at = 100.0 * draw(source) - 50.0;
    const double thick = 0.5 + 4.5 * draw(source);
    // Layers that touch, that overlap, and that have gaps between them.
    const std::array<double, 3> times{0.0, 3.0, -1.0};
    const double less = (round % 2) * thick * draw(source);
    const double more =
        times[static_cast<std::size_t>(round % 3)] * thick * draw(source);
    const double most = 400.0 * draw(source) * draw(source);
    CAPTURE(at, thick, less, more, most);
    std::map<int, double> visited;
    double before = 0.0;
    bool ordered = true;
    seams::sites::outwards(
        at, thick, less, more, [&] { return most; },
        [&](int layer, double squared) {
          ordered = ordered && squared >= before;
          before = squared;
          REQUIRE(visited.emplace(layer, squared).second);
        });
    REQUIRE(ordered);
    std::size_t expected = 0;
    double apart = 0.0;
    for (int layer = -300; layer <= 300; ++layer) {
      const double gap = std::max(
          {0.0, layer * thick - less - at, at - (layer + 1) * thick - more});
      if (gap * gap <= most) {
        ++expected;
        REQUIRE(visited.contains(layer));
        apart = std::max(apart, std::fabs(visited.at(layer) - gap * gap));
      }
    }
    REQUIRE(visited.size() == expected);
    REQUIRE(apart < 1e-9);
  }
}

TEST_CASE("Seven vectors decide which point of a lattice is the nearest",
          "[site_tree]") {
  for (const Box &box : leaningBoxes()) {
    requireReduced(box);
    CAPTURE(box.lx, box.ly, box.lz, box.xy, box.xz, box.yz);
    const Lattice lattice = latticeOf(fracOf(box));

    // No point is farther than `covering` from the lattice. The points between
    // the planes halfway to the seven and to their negatives are those that
    // have the origin as their nearest point of the lattice.
    const double wide = box.lx + std::hypot(box.xy, box.ly) +
                        std::hypot(box.xz, box.yz, box.lz);
    const auto nearest = [&](const Vec3 &point) {
      Vec3 least{wide, wide, wide};
      imagesWithin(
          box, point, 0.5 * wide, [&](const Vec3 &image, const Shift &) {
            least = dot(image, image) < dot(least, least) ? image : least;
          });
      return least;
    };
    std::mt19937_64 source(2);
    int inside = 0;
    int outside = 0;
    int wrong = 0;
    double farthest = 0.0;
    for (int n = 0; n < 1000; ++n) {
      const Vec3 share{draw(source), draw(source), draw(source)};
      const Vec3 near = nearest(box.at(share[0], share[1], share[2]));
      farthest = std::max(farthest, dot(near, near));
      const double times = 0.8 + 0.8 * draw(source);
      const Vec3 point{times * near[0], times * near[1], times * near[2]};
      const Vec3 image = nearest(point);
      const double beyond = dot(point, point) - dot(image, image);
      const bool between =
          std::all_of(lattice.faces.begin(), lattice.faces.end(),
                      [&](const Lattice::Vector &face) {
                        return std::fabs(dot(point, face.vector)) <=
                               0.5 * dot(face.vector, face.vector);
                      });
      inside += between ? 1 : 0;
      outside += between ? 0 : 1;
      wrong += std::fabs(beyond) < 1e-9 || between == (beyond <= 0.0) ? 0 : 1;
    }
    REQUIRE(inside > 100);
    REQUIRE(outside > 100);
    REQUIRE(wrong == 0);
    REQUIRE(std::sqrt(farthest) <= lattice.covering * (1.0 + 1e-12));
  }
}

TEST_CASE("The short vectors of a long box have no acute angle",
          "[site_tree]") {
  // Two vectors of one length at 60 degrees: their cell in the plane has six
  // sides, halfway to three vectors and to the negatives of these.
  const double high = 2.0 * std::sqrt(3.0);
  for (const double length : {1e2, 1e5, 3e7, 1e9, 1e12}) {
    for (const Box &box :
         {Box{4.0, high, length, 2.0}, Box{4.0, high, length, 2.0, 1.5, -1.0},
          Box{length, 4.0, high, 0.0, 0.0, 2.0}}) {
      requireReduced(box);
      int sides = 0;
      for (const Lattice::Vector &face : latticeOf(fracOf(box)).faces) {
        const double squared = dot(face.vector, face.vector);
        if (squared < 40.0) {
          REQUIRE_THAT(squared, WithinAbs(16.0, 1e-9));
          ++sides;
        }
      }
      REQUIRE(sides == 3);
    }
  }
}

TEST_CASE("Every image within a radius of a site is found once",
          "[site_tree]") {
  for (const auto &sample : treeFrames()) {
    CAPTURE(sample.first);
    const Frame &frame = sample.second;
    const SiteTree tree = treeOf(frame);
    const std::size_t sites = frame.sites.size();
    REQUIRE(tree.sites() == sites);
    const double edge =
        std::cbrt(frame.box.volume() / static_cast<double>(sites));
    const double widest = std::min(coveringOf(frame.box), 6.0 * edge);
    const std::size_t step = sites > 1000 ? 50 : 1;
    for (const double radius : {0.7 * edge, 1.9 * edge, widest}) {
      CAPTURE(radius);
      Gathered found;
      std::size_t looked = 0;
      int wrong = 0;
      int unlike = 0;
      for (std::size_t leaf = 0; leaf < tree.leaves(); ++leaf) {
        const auto [first, last] = tree.places(leaf);
        REQUIRE(first < last);
        tree.gather(leaf, radius, found);
        for (std::size_t place = first; place < last; ++place) {
          const int site = tree.site(place);
          const auto own = static_cast<std::size_t>(site);
          REQUIRE(tree.place(own) == place);
          if (own % step != 0) {
            continue;
          }
          ++looked;
          std::vector<Named> here;
          tree.near(
              place, radius, found, [&](const Image &image, double squared) {
                const int other = tree.site(image.place);
                const Shift by = tree.shift(place, image);
                const Vec3 there =
                    plus(frame.sites[static_cast<std::size_t>(other)],
                         frame.box.at(by[0], by[1], by[2]));
                const Vec3 off =
                    minus(minus(there, frame.sites[own]), image.vector);
                wrong += dot(off, off) < 1e-20 &&
                                 std::fabs(dot(image.vector, image.vector) -
                                           squared) < 1e-10
                             ? 0
                             : 1;
                here.emplace_back(other, by);
              });
          std::vector<Named> all;
          for (std::size_t other = 0; other < sites; ++other) {
            // Of all its images a site leaves out the one at its own place.
            imagesWithin(frame.box, minus(frame.sites[other], frame.sites[own]),
                         radius, [&](const Vec3 &, const Shift &by) {
                           if (other != own || by != Shift{}) {
                             all.emplace_back(static_cast<int>(other), by);
                           }
                         });
          }
          std::sort(here.begin(), here.end());
          std::sort(all.begin(), all.end());
          unlike += here == all ? 0 : 1;
        }
      }
      REQUIRE(looked == (sites + step - 1) / step);
      REQUIRE(wrong == 0);
      REQUIRE(unlike == 0);
    }
  }
}

TEST_CASE("The images that cut a corner come from the deepest on",
          "[site_tree]") {
  const std::size_t most = 60;
  for (const bool spheres : {false, true}) {
    for (const auto &sample : treeFrames()) {
      CAPTURE(sample.first, spheres);
      const Frame &frame = sample.second;
      const SiteTree tree = treeOf(frame, spheres);
      const double covering = coveringOf(frame.box);
      const auto power = [&](std::size_t site) {
        return spheres ? frame.radii[site] * frame.radii[site] : 0.0;
      };
      std::mt19937_64 source(3);
      int beyond = 0; // corners that some image cuts
      for (int round = 0; round < 40; ++round) {
        CAPTURE(round);
        const std::size_t own = source() % frame.sites.size();
        const std::size_t place = tree.place(own);
        // Corners near the site and as far away as a cell can reach.
        const double reach = covering * draw(source);
        const Vec3 way{draw(source) - 0.5, draw(source) - 0.5,
                       draw(source) - 0.5};
        const double length = std::sqrt(dot(way, way));
        const Vec3 corner{reach * way[0] / length, reach * way[1] / length,
                          reach * way[2] / length};
        const auto depthOf = [&](const Named &named) {
          const auto other = static_cast<std::size_t>(named.first);
          const Shift &by = named.second;
          const Vec3 image =
              minus(plus(frame.sites[other], frame.box.at(by[0], by[1], by[2])),
                    frame.sites[own]);
          return dot(image, corner) -
                 0.5 * (dot(image, image) + power(own) - power(other));
        };

        std::map<Named, double> found;
        const auto known = [&](const Image &image) {
          return found.contains(
              {tree.site(image.place), tree.shift(place, image)});
        };
        double last = std::numeric_limits<double>::infinity();
        bool ordered = true;
        bool ended = false;
        while (found.size() < most) {
          Image image;
          if (!tree.cutting(place, corner, covering, 1e-12, known, image)) {
            ended = true;
            break;
          }
          const Named named{tree.site(image.place), tree.shift(place, image)};
          const double depth = depthOf(named);
          REQUIRE(found.emplace(named, depth).second);
          REQUIRE(depth > 0.0);
          ordered = ordered && depth < last + 1e-9;
          last = depth;
        }
        REQUIRE(ordered);
        beyond += found.empty() ? 0 : 1;

        // Of all images no farther than `covering` from the corner none is left
        // that cuts deeper than the last one found.
        const double limit = ended ? 1e-9 : last + 1e-9;
        const Vec3 at = plus(frame.sites[own], corner);
        int left = 0;
        for (std::size_t other = 0; other < frame.sites.size(); ++other) {
          imagesWithin(frame.box, minus(frame.sites[other], at), covering,
                       [&](const Vec3 &, const Shift &by) {
                         const Named named{static_cast<int>(other), by};
                         left +=
                             depthOf(named) > limit && !found.contains(named)
                                 ? 1
                                 : 0;
                       });
        }
        REQUIRE(left == 0);
      }
      REQUIRE(beyond > 10);
    }
  }
}

TEST_CASE("A plane through a corner does not cut it", "[site_tree]") {
  const Frame frame{{20.0, 20.0, 20.0}, {{5.0, 5.0, 5.0}, {9.0, 5.0, 5.0}}, {}};
  const SiteTree tree = treeOf(frame);
  const double covering = coveringOf(frame.box);
  const std::size_t place = tree.place(0);
  const auto none = [](const Image &) { return false; };
  Image image;
  for (const double beyond : {-1e-3, 0.0, 1e-13}) {
    CAPTURE(beyond);
    REQUIRE_FALSE(tree.cutting(place, {2.0 + beyond, 1.0, 0.0}, covering, 1e-12,
                               none, image));
  }
  REQUIRE(tree.cutting(place, {2.0 + 1e-10, 1.0, 0.0}, covering, 1e-12, none,
                       image));
  REQUIRE(tree.site(image.place) == 1);
  REQUIRE_THAT(image.vector[0], WithinAbs(4.0, 1e-12));
}

TEST_CASE("The spacing of the sites leaves out the empty part of the box",
          "[site_tree]") {
  // Crystals that fill a box, and films of them in ever higher boxes.
  struct Crystal {
    std::string name;
    std::vector<Vec3> base; // of one cubic cell with the edge 1
    double edge;
    int cells;
    double within; // share of the spacing
  };
  const std::vector<Vec3> face{
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  std::vector<Vec3> diamond = face;
  for (const Vec3 &place : face) {
    diamond.push_back(plus(place, {0.25, 0.25, 0.25}));
  }
  const std::vector<Crystal> crystals{
      {"simple cubic", {{0.0, 0.0, 0.0}}, 3.0, 16, 0.002},
      {"face-centred", face, 4.0, 10, 0.05},
      {"diamond", diamond, 6.0, 8, 0.05}};
  for (const Crystal &crystal : crystals) {
    CAPTURE(crystal.name);
    const double wide = crystal.edge * crystal.cells;
    const double spacing =
        crystal.edge / std::cbrt(static_cast<double>(crystal.base.size()));
    Frame film;
    for (int i = 0; i < crystal.cells; ++i) {
      for (int j = 0; j < crystal.cells; ++j) {
        for (int k = 0; k < crystal.cells; ++k) {
          for (const Vec3 &place : crystal.base) {
            film.sites.push_back({crystal.edge * (i + place[0]),
                                  crystal.edge * (j + place[1]),
                                  crystal.edge * (k + place[2])});
          }
        }
      }
    }
    for (const double height : {wide, wide + 10.0, 200.0, 1e4}) {
      CAPTURE(height);
      film.box = {wide, wide, height};
      REQUIRE_THAT(spacingOf(treeOf(film)),
                   WithinAbs(spacing, crystal.within * spacing));
    }
  }
  // Fewer sites than a box with a spacing of its own has share the whole box.
  const Frame few = randomFrame({10.0, 12.0, 90.0}, 10, 0.0, 5);
  REQUIRE_THAT(spacingOf(treeOf(few)),
               WithinAbs(std::cbrt(few.box.volume() / 10.0), 1e-9));
  // Sites at one place are no reason for a spacing of nothing.
  Frame heap = randomFrame({10.0, 12.0, 90.0}, 100, 0.0, 5);
  std::fill(heap.sites.begin(), heap.sites.end(), heap.sites[3]);
  const double least = spacingOf(treeOf(heap));
  REQUIRE(least > 0.0);
  REQUIRE(least < 0.01);
}

TEST_CASE("A film across the boundary has the boxes of one in the middle",
          "[site_tree]") {
  const Frame film =
      randomFrame({14.0, 13.0, 90.0, 2.0, -3.0, 4.0}, 200, 0.0, 9, 0.4, 0.5);
  Frame across = film;
  for (Vec3 &site : across.sites) {
    site = plus(site, film.box.at(0.0, 0.0, 0.55));
  }
  const SiteTree one = treeOf(film);
  const SiteTree other = treeOf(across);
  REQUIRE(one.leaves() == other.leaves());
  Gathered here;
  Gathered there;
  double apart = 0.0;
  for (std::size_t leaf = 0; leaf < one.leaves(); ++leaf) {
    CAPTURE(leaf);
    apart = std::max(apart, std::fabs(one.spacing(leaf) - other.spacing(leaf)));
    for (const double radius : {3.0, 9.0}) {
      one.gather(leaf, radius, here);
      other.gather(leaf, radius, there);
      REQUIRE(here.x.size() == there.x.size());
    }
  }
  REQUIRE(apart < 1e-9);
}

TEST_CASE("A tree is the same from every number of threads", "[site_tree]") {
#ifdef SEAMS_HAS_OPENMP
  // Sites at random, and those of a crystal with many equal coordinates.
  std::vector<Frame> frames{
      randomFrame({40.0, 38.0, 42.0, 5.0, -7.0, 9.0}, 5000, 1.5, 6)};
  Frame crystal;
  crystal.box = {48.0, 48.0, 90.0};
  for (int n = 0; n < 4096; ++n) {
    crystal.sites.push_back(
        {3.0 * (n % 16), 3.0 * (n / 16 % 16), 3.0 * (n / 256)});
    crystal.radii.push_back(n % 2 == 0 ? 1.0 : 1.2);
  }
  frames.push_back(std::move(crystal));
  const int before = omp_get_max_threads();
  for (const Frame &frame : frames) {
    omp_set_num_threads(1);
    const SiteTree alone = treeOf(frame, true);
    for (const int threads : {2, 3, 4, 8}) {
      CAPTURE(threads);
      omp_set_num_threads(threads);
      const SiteTree tree = treeOf(frame, true);
      omp_set_num_threads(before);
      REQUIRE(tree.leaves() == alone.leaves());
      int unlike = 0;
      for (std::size_t leaf = 0; leaf < tree.leaves(); ++leaf) {
        unlike += tree.spacing(leaf) == alone.spacing(leaf) ? 0 : 1;
      }
      Gathered here;
      Gathered there;
      for (const std::size_t leaf : {std::size_t{0}, tree.leaves() / 3}) {
        tree.gather(leaf, 9.0, here);
        alone.gather(leaf, 9.0, there);
        unlike +=
            here.x == there.x && here.y == there.y && here.z == there.z ? 0 : 1;
      }
      for (std::size_t place = 0; place < tree.sites(); ++place) {
        const auto site = static_cast<std::size_t>(tree.site(place));
        const Image image{{}, place, {}};
        unlike += tree.site(place) == alone.site(place) &&
                          tree.place(site) == place &&
                          tree.radius(place) == frame.radii[site] &&
                          tree.below(place) == alone.below(place) &&
                          tree.shift(0, image) == alone.shift(0, image)
                      ? 0
                      : 1;
      }
      REQUIRE(unlike == 0);
    }
    omp_set_num_threads(before);
  }
#else
  SKIP("the library has no threads");
#endif
}

TEST_CASE("A tree refuses what has no answer", "[site_tree]") {
  const double missing = std::numeric_limits<double>::quiet_NaN();
  const double infinite = std::numeric_limits<double>::infinity();
  SECTION("a site without a place or too many periods away") {
    // From the calling thread and from a team.
    for (const int sites : {20, 2500}) {
      const Frame frame = randomFrame({12.0, 13.0, 11.0}, sites, 0.0, 7);
      REQUIRE(treeOf(frame).sites() == frame.sites.size());
      for (const double bad : {missing, infinite, -infinite, 1e11}) {
        CAPTURE(sites, bad);
        Frame wrong = frame;
        wrong.sites[13][1] = bad;
        REQUIRE_THROWS_AS(treeOf(wrong), std::invalid_argument);
      }
    }
  }
  SECTION("a box whose vectors take too many multiples to reduce") {
    REQUIRE_THROWS_AS(latticeOf(fracOf({1.0, 1.0, 1.0, 3e9})),
                      std::invalid_argument);
  }
  SECTION("a search that meets too many periods") {
    // The period holds the sites 20000 apart, and the rest of it is empty.
    const Frame frame{{1.0, 1.0, 1e5}, {{0.5, 0.5, 1e4}, {0.5, 0.5, 9e4}}, {}};
    const SiteTree tree = treeOf(frame);
    const double covering = coveringOf(frame.box);
    const auto none = [](const Image &) { return false; };
    const auto look = [&](double height) {
      Image image;
      return tree.cutting(tree.place(0), {0.0, 0.0, height}, covering, 1e-12,
                          none, image);
    };
    REQUIRE_FALSE(look(-500.0));
    REQUIRE_THROWS_AS(look(-9000.0), std::invalid_argument);
    REQUIRE_FALSE(look(20000.0));
  }
  SECTION("a box with too many periods across") {
    const Box needle{1.0, 1.0, 1e9};
    REQUIRE_THROWS_AS(treeOf({needle, {{0.5, 0.5, 1.0}, {0.5, 0.5, 7.0}}, {}}),
                      std::invalid_argument);
    REQUIRE(treeOf({needle, {{0.5, 0.5, 1.0}}, {}}).sites() == 1);
  }
  SECTION("a shift that an int cannot hold") {
    // The second site is 1e9 times b - 7 a away.
    const SiteTree tree = treeOf(
        {{10.0, 9.0, 8.0, 70.0}, {{1.0, 1.0, 1.0}, {1.0, 9e9, 3.0}}, {}});
    Gathered found;
    int refused = 0;
    tree.gather(0, 6.0, found);
    tree.near(tree.place(0), 6.0, found, [&](const Image &image, double) {
      if (image.place == tree.place(0)) {
        return;
      }
      REQUIRE_THROWS_AS(tree.shift(tree.place(0), image),
                        std::invalid_argument);
      ++refused;
    });
    REQUIRE(refused > 0);
  }
}
