// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
// Ordinary and radical Voronoi cells of the same sites from this library,
// through the public C API, and from Voro++ (https://math.lbl.gov/voro++).
//
// --check compares the volume and the surface of every cell and the area of
// every face, for the frames of the command line and for random sites in boxes
// of several shapes, and fails when one of them differs by more than kAgreement.
// The random sites are cut twice, with their radii and without.
// Voro++ names the neighbour of a face and not its image, so the faces that a
// cell shares with the images of one site are matched in the order of their
// areas, and a face that only one side has counts with its whole area.
//
// Without --check both cut the cells of each frame in turns, and the least and
// the median time per site are printed. Each side builds its search grid and
// leaves volumes, surfaces, neighbours, areas and corners in flat arrays within
// that time. Voro++ has no image shifts to give.
//
// usage: seams_voro_compare [--check] [--rounds N] [--threads N] [--tile K]
//                           FRAME RADII [FRAME RADII ...]
//
// FRAME is a trajectory whose first frame seams_system_read opens, repeated K
// times along each box vector, or N random sites with one site per cubic
// angstrom: random:N fills a cube, and layer:N a layer ten angstroms thick with
// thirty angstroms of vacuum above it.
//
// RADII is R1,R2,... with one radius for each atom type, from type 1 on, for
// radical cells, or none for ordinary cells. Random sites draw their radii
// between zero and R1.

#include "seams.h"

#include <voro++/voro++.hh>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using System = std::unique_ptr<seams_system, decltype(&seams_system_destroy)>;
using Result = std::unique_ptr<seams_voronoi, decltype(&seams_voronoi_destroy)>;

// Largest difference of a volume, in cubic angstroms, and of a surface or a
// face, in square angstroms.
constexpr double kAgreement = 1e-10;

// Height of the sites of layer:N, in angstroms.
constexpr double kLayer = 10.0;

struct Frame {
  std::string name;
  std::array<double, 9> box{}; // origin, edges and the tilts xy, xz, yz
  std::vector<double> xyz;
  std::vector<double> radii;
  bool ordinary = false; // cut by the functions that take no radii

  [[nodiscard]] std::size_t sites() const { return radii.size(); }
  [[nodiscard]] std::string label() const { return name + (ordinary ? ", ordinary" : ""); }
};

// Volumes and surfaces stand by site. The rows of faces come in the order in
// which the cells were cut.
struct Cells {
  std::vector<double> volumes;
  std::vector<double> surfaces;
  std::vector<int> rows;
  std::vector<std::size_t> rowEnds;
  std::vector<double> areas;
  std::vector<int> neighbours;
  std::vector<std::size_t> faceEnds;
  std::vector<double> corners;
};

void require(seams_status status, const char *what) {
  if (status != SEAMS_OK) {
    throw std::runtime_error(std::string(what) + ": " + seams_last_error());
  }
}

System openSystem() {
  System sys(seams_system_create(), &seams_system_destroy);
  if (!sys) {
    throw std::runtime_error("no frame handle");
  }
  return sys;
}

// Every standard library draws the same numbers from these bits.
double draw(std::mt19937_64 &source) {
  return static_cast<double>(source() >> 11U) * 0x1p-53;
}

// No radius at all for the word none.
std::vector<double> readRadii(const std::string &text) {
  std::vector<double> radii;
  if (text == "none") {
    return radii;
  }
  const char *at = text.c_str();
  for (;;) {
    char *end = nullptr;
    radii.push_back(std::strtod(at, &end));
    if (end == at || (*end != ',' && *end != '\0')) {
      throw std::runtime_error("radii come as R1,R2,... or none, and not as " + text);
    }
    if (*end == '\0') {
      return radii;
    }
    at = end + 1;
  }
}

// Sites anywhere in the slab of the box between two heights along c.
Frame randomFrame(const std::string &name, const std::array<double, 6> &edges, std::size_t sites,
                  double largest, unsigned seed, double low = 0.0, double high = 1.0) {
  const auto &[lx, ly, lz, xy, xz, yz] = edges;
  std::mt19937_64 source(seed);
  Frame frame;
  frame.name = name;
  frame.box = {0.0, 0.0, 0.0, lx, ly, lz, xy, xz, yz};
  for (std::size_t i = 0; i < sites; ++i) {
    const double a = draw(source);
    const double b = draw(source);
    const double c = low + (high - low) * draw(source);
    frame.xyz.insert(frame.xyz.end(), {a * lx + b * xy + c * xz, b * ly + c * yz, c * lz});
    frame.radii.push_back(largest * draw(source));
  }
  return frame;
}

Frame readFrame(const std::string &path, const std::vector<double> &radii, int tile) {
  const System sys = openSystem();
  require(seams_system_read(sys.get(), path.c_str(), 1, -1), path.c_str());
  std::size_t atoms = 0;
  require(seams_system_natoms(sys.get(), &atoms), "natoms");
  std::vector<double> xyz(3 * atoms);
  std::vector<int> types(atoms);
  require(seams_system_positions(sys.get(), xyz.data(), xyz.size()), "positions");
  require(seams_system_types(sys.get(), types.data(), types.size()), "types");
  Frame frame;
  frame.name = std::filesystem::path(path).filename().string();
  require(seams_system_box(sys.get(), frame.box.data(), frame.box.size()), "box");
  const auto &[ox, oy, oz, lx, ly, lz, xy, xz, yz] = frame.box;
  for (int k = 0; k < tile; ++k) {
    for (int j = 0; j < tile; ++j) {
      for (int i = 0; i < tile; ++i) {
        for (std::size_t atom = 0; atom < atoms; ++atom) {
          const int type = types[atom];
          if (!radii.empty() && (type < 1 || static_cast<std::size_t>(type) > radii.size())) {
            throw std::runtime_error(path + " has an atom type without a radius");
          }
          frame.xyz.push_back(xyz[3 * atom] + i * lx + j * xy + k * xz);
          frame.xyz.push_back(xyz[3 * atom + 1] + j * ly + k * yz);
          frame.xyz.push_back(xyz[3 * atom + 2] + k * lz);
          frame.radii.push_back(radii.empty() ? 0.0 : radii[static_cast<std::size_t>(type) - 1]);
        }
      }
    }
  }
  for (std::size_t number = 3; number < 9; ++number) {
    frame.box[number] *= tile;
  }
  return frame;
}

Frame openFrame(const std::string &name, const std::vector<double> &radii, int tile) {
  const std::string cube = "random:";
  const std::string layer = "layer:";
  const double largest = radii.empty() ? 0.0 : radii.front();
  Frame frame;
  if (name.starts_with(cube)) {
    const std::size_t sites = std::stoul(name.substr(cube.size()));
    const double edge = std::cbrt(static_cast<double>(sites));
    frame = randomFrame(name, {edge, edge, edge, 0.0, 0.0, 0.0}, sites, largest, 7);
  } else if (name.starts_with(layer)) {
    const std::size_t sites = std::stoul(name.substr(layer.size()));
    const double edge = std::sqrt(static_cast<double>(sites) / kLayer);
    frame = randomFrame(name, {edge, edge, 4.0 * kLayer, 0.0, 0.0, 0.0}, sites, largest, 7, 0.0,
                        0.25);
  } else {
    frame = readFrame(name, radii, tile);
  }
  frame.ordinary = radii.empty();
  return frame;
}

// Dense, tilted either way, thinner than a cell is wide, nearly empty, and
// layers under vacuum.
std::vector<Frame> randomFrames() {
  return {
      randomFrame("orthorhombic", {12.0, 13.0, 11.0, 0.0, 0.0, 0.0}, 90, 2.0, 11),
      randomFrame("tilted", {12.0, 11.0, 13.0, 4.0, -3.0, 5.0}, 90, 2.0, 12),
      randomFrame("tilted back", {12.0, 11.0, 13.0, -6.0, 5.5, -5.0}, 90, 2.0, 13),
      randomFrame("thin", {3.0, 20.0, 19.0, 0.0, 0.0, 0.0}, 70, 2.0, 14),
      randomFrame("thin and tilted", {16.0, 3.0, 17.0, 1.2, -6.0, 1.4}, 60, 2.0, 15),
      randomFrame("three sites", {5.0, 6.0, 4.5, 1.5, -1.0, 2.0}, 3, 1.5, 16),
      randomFrame("layer", {12.0, 12.0, 60.0, 0.0, 0.0, 0.0}, 90, 2.0, 17, 0.3, 0.5),
      randomFrame("tilted layer", {12.0, 12.0, 50.0, 3.0, 5.0, -4.0}, 90, 2.0, 18, 0.0, 0.25),
      randomFrame("one kind", {14.0, 13.0, 15.0, 2.0, 1.0, -3.0}, 400, 0.0, 19),
  };
}

template <typename Loop, typename Container>
Cells voroRows(const Frame &frame, Container &container) {
  for (std::size_t site = 0; site < frame.sites(); ++site) {
    // Numbers from one on, because Voro++ marks the faces that a cell shares
    // with images of its own site by zero or a negative number.
    const int number = static_cast<int>(site) + 1;
    const double x = frame.xyz[3 * site] - frame.box[0];
    const double y = frame.xyz[3 * site + 1] - frame.box[1];
    const double z = frame.xyz[3 * site + 2] - frame.box[2];
    if constexpr (requires { container.put(number, x, y, z, frame.radii[site]); }) {
      container.put(number, x, y, z, frame.radii[site]);
    } else {
      container.put(number, x, y, z);
    }
  }
  Cells cells;
  cells.volumes.resize(frame.sites());
  cells.surfaces.resize(frame.sites());
  voro::voronoicell_neighbor cell;
  std::vector<int> neighbours;
  std::vector<int> rings;
  std::vector<double> areas;
  std::vector<double> points;
  Loop loop(container);
  if (!loop.start()) {
    return cells;
  }
  do {
    // False for a site that owns no point.
    if (!container.compute_cell(cell, loop)) {
      continue;
    }
    const int site = loop.pid() - 1;
    cells.volumes[static_cast<std::size_t>(site)] = cell.volume();
    cells.surfaces[static_cast<std::size_t>(site)] = cell.surface_area();
    cell.neighbors(neighbours);
    cell.face_areas(areas);
    cell.face_vertices(rings);
    cell.vertices(points);
    std::size_t at = 0;
    for (std::size_t face = 0; face < areas.size(); ++face) {
      cells.areas.push_back(areas[face]);
      cells.neighbours.push_back(neighbours[face] > 0 ? neighbours[face] - 1 : site);
      for (int left = rings[at++]; left > 0; --left) {
        const double *corner = points.data() + 3 * static_cast<std::size_t>(rings[at++]);
        cells.corners.insert(cells.corners.end(), corner, corner + 3);
      }
      cells.faceEnds.push_back(cells.corners.size() / 3);
    }
    cells.rows.push_back(site);
    cells.rowEnds.push_back(cells.areas.size());
  } while (loop.inc());
  return cells;
}

template <typename Upright, typename Tilted> Cells voroCellsIn(const Frame &frame) {
  const auto &[ox, oy, oz, lx, ly, lz, xy, xz, yz] = frame.box;
  // The blocks that Voro++ itself chooses for this many sites.
  const double scale = std::cbrt(static_cast<double>(frame.sites()) /
                                 (voro::optimal_particles * lx * ly * lz));
  const int nx = static_cast<int>(lx * scale + 1.0);
  const int ny = static_cast<int>(ly * scale + 1.0);
  const int nz = static_cast<int>(lz * scale + 1.0);
  constexpr int kSitesPerBlock = 8;
  if (xy == 0.0 && xz == 0.0 && yz == 0.0) {
    Upright container(0.0, lx, 0.0, ly, 0.0, lz, nx, ny, nz, true, true, true, kSitesPerBlock);
    return voroRows<voro::c_loop_all>(frame, container);
  }
  Tilted container(lx, xy, ly, xz, yz, lz, nx, ny, nz, kSitesPerBlock);
  return voroRows<voro::c_loop_all_periodic>(frame, container);
}

Cells voroCells(const Frame &frame) {
  return frame.ordinary ? voroCellsIn<voro::container, voro::container_periodic>(frame)
                        : voroCellsIn<voro::container_poly, voro::container_periodic_poly>(frame);
}

Result seamsCells(seams_system *sys, const Frame &frame) {
  seams_voronoi *cells = nullptr;
  require(frame.ordinary ? seams_voronoi_find(sys, 0.0, &cells)
                         : seams_voronoi_find_radical(sys, frame.radii.data(), frame.sites(), 0.0,
                                                      &cells),
          frame.name.c_str());
  return Result(cells, &seams_voronoi_destroy);
}

void setFrame(seams_system *sys, const Frame &frame) {
  require(seams_system_set_atoms(sys, frame.xyz.data(), frame.sites(), frame.box.data(),
                                 frame.box.size(), nullptr, nullptr),
          frame.name.c_str());
}

// Areas of the faces of one site for each neighbour, the largest first.
using Faces = std::map<int, std::vector<double>>;

void addFaces(Faces &faces, const int *neighbours, const double *areas, std::size_t begin,
              std::size_t end) {
  for (std::size_t face = begin; face < end; ++face) {
    faces[neighbours[face]].push_back(areas[face]);
  }
  for (auto &[neighbour, sizes] : faces) {
    std::sort(sizes.rbegin(), sizes.rend());
  }
}

double largestDifference(const Faces &one, const Faces &two) {
  double most = 0.0;
  for (const auto &[neighbour, sizes] : one) {
    const auto found = two.find(neighbour);
    for (std::size_t face = 0; face < sizes.size(); ++face) {
      const bool matched = found != two.end() && face < found->second.size();
      most = std::max(most, std::fabs(sizes[face] - (matched ? found->second[face] : 0.0)));
    }
  }
  return most;
}

bool agree(seams_system *sys, const Frame &frame) {
  setFrame(sys, frame);
  const Result result = seamsCells(sys, frame);
  seams_voronoi_view ours{};
  require(seams_voronoi_get_view(result.get(), &ours), "view");
  const Cells theirs = voroCells(frame);
  double volume = 0.0;
  double surface = 0.0;
  std::size_t empty = 0;
  std::vector<Faces> faces(frame.sites());
  for (std::size_t row = 0; row < theirs.rows.size(); ++row) {
    addFaces(faces[static_cast<std::size_t>(theirs.rows[row])], theirs.neighbours.data(),
             theirs.areas.data(), row == 0 ? 0 : theirs.rowEnds[row - 1], theirs.rowEnds[row]);
  }
  double face = 0.0;
  for (std::size_t site = 0; site < frame.sites(); ++site) {
    volume = std::max(volume, std::fabs(ours.volumes[site] - theirs.volumes[site]));
    surface = std::max(surface, std::fabs(ours.surface_areas[site] - theirs.surfaces[site]));
    empty += ours.volumes[site] == 0.0 ? 1 : 0;
    Faces here;
    addFaces(here, ours.neighbours, ours.face_areas, ours.site_offsets[site],
             ours.site_offsets[site + 1]);
    face = std::max(face, largestDifference(here, faces[site]));
    face = std::max(face, largestDifference(faces[site], here));
  }
  const bool good = volume <= kAgreement && surface <= kAgreement && face <= kAgreement;
  std::printf("%-34s %7zu %6zu %6zu %8zu %8zu %8.1e %8.1e %8.1e %s\n", frame.label().c_str(),
              frame.sites(), empty, frame.sites() - theirs.rows.size(), ours.n_faces,
              theirs.areas.size(), volume, surface, face, good ? "same" : "DIFFERENT");
  return good;
}

struct Times {
  std::vector<double> all;

  void add(Clock::time_point begin, std::size_t sites) {
    const std::chrono::duration<double, std::micro> spent = Clock::now() - begin;
    all.push_back(spent.count() / static_cast<double>(sites));
  }
  [[nodiscard]] double least() const { return *std::min_element(all.begin(), all.end()); }
  [[nodiscard]] double median() const {
    std::vector<double> sorted = all;
    std::sort(sorted.begin(), sorted.end());
    return 0.5 * (sorted[(sorted.size() - 1) / 2] + sorted[sorted.size() / 2]);
  }
};

void timeBoth(seams_system *sys, const Frame &frame, int rounds) {
  setFrame(sys, frame);
  Times ours;
  Times theirs;
  std::size_t faces = 0;
  // The first round warms both and does not count.
  for (int round = 0; round <= rounds; ++round) {
    for (int turn = 0; turn < 2; ++turn) {
      const auto begin = Clock::now();
      if ((round + turn) % 2 == 0) {
        const Result result = seamsCells(sys, frame);
        if (round > 0) {
          ours.add(begin, frame.sites());
        }
      } else {
        const Cells cells = voroCells(frame);
        if (round > 0) {
          theirs.add(begin, frame.sites());
        }
        faces = cells.areas.size();
      }
    }
  }
  std::printf("%-34s %7zu %8zu %9.3f %9.3f %9.3f %9.3f %7.2f\n", frame.label().c_str(),
              frame.sites(), faces, ours.least(), ours.median(), theirs.least(), theirs.median(),
              theirs.least() / ours.least());
  std::fflush(stdout);
}

int run(const std::vector<std::string> &words) {
  bool check = false;
  int rounds = 7;
  int threads = 1;
  int tile = 1;
  std::size_t at = 0;
  for (; at < words.size() && words[at].starts_with("--"); ++at) {
    if (words[at] == "--check") {
      check = true;
      continue;
    }
    if (at + 1 == words.size()) {
      throw std::runtime_error(words[at] + " needs a number");
    }
    const int number = std::max(1, std::stoi(words[at + 1]));
    if (words[at] == "--rounds") {
      rounds = number;
    } else if (words[at] == "--threads") {
      threads = number;
    } else if (words[at] == "--tile") {
      tile = number;
    } else {
      throw std::runtime_error("unknown option " + words[at]);
    }
    ++at;
  }
  if ((words.size() - at) % 2 != 0 || (at == words.size() && !check)) {
    throw std::runtime_error("every FRAME needs its RADII");
  }
  std::vector<Frame> frames;
  for (; at < words.size(); at += 2) {
    frames.push_back(openFrame(words[at], readRadii(words[at + 1]), tile));
  }
  require(seams_set_num_threads(threads), "threads");
  const System sys = openSystem();
  if (check) {
    for (Frame &frame : randomFrames()) {
      frames.push_back(frame);
      frame.ordinary = true;
      frames.push_back(std::move(frame));
    }
    std::printf("%-34s %7s %6s %6s %8s %8s %8s %8s %8s\n", "frame", "sites", "empty", "voro",
                "faces", "voro", "volume", "surface", "face");
    int different = 0;
    for (const Frame &frame : frames) {
      different += agree(sys.get(), frame) ? 0 : 1;
    }
    return different == 0 ? 0 : 1;
  }
  std::printf("%-34s %7s %8s %9s %9s %9s %9s %7s\n", "frame, us per site", "sites", "faces",
              "least", "median", "voro", "median", "ratio");
  for (const Frame &frame : frames) {
    timeBoth(sys.get(), frame, rounds);
  }
  return 0;
}

} // namespace

int main(int argc, char **argv) {
  try {
    return run({argv + 1, argv + argc});
  } catch (const std::exception &error) {
    std::fprintf(stderr, "%s\n", error.what());
    std::fprintf(stderr,
                 "usage: %s [--check] [--rounds N] [--threads N] [--tile K] FRAME RADII ...\n",
                 argv[0]);
    return 2;
  }
}
