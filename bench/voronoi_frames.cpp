// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
// Per-frame Voronoi time on a LAMMPS dump. seams_voronoi_find runs through the
// public C API with a density seed (radius 0). --weights R also times
// chill::voronoiFacetWeights at candidate cutoff R. Loading a frame and freeing
// a result stay outside the timer. One untimed call on the first frame warms
// each path. --stride K keeps every K-th frame and --frames N stops after N
// kept frames.
// --out writes every volume, face and weight in binary, so two builds can be
// compared with bench/voronoi_compare.py.
//
// usage: seams_voronoi_frames DUMP [--reps N] [--frames N] [--stride K]
//                             [--weights R] [--out FILE] [--out-stride K]
//                             [--raw FILE]

#include "seams.h"

#include <mol_sys.hpp>
#include <voronoi_qlm.hpp>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Clock = std::chrono::steady_clock;

struct Frame {
  long step = 0;
  double box9[9] = {};
  std::vector<double> xyz;
  std::vector<int> types;
};

bool readFrame(std::istream &in, Frame &f) {
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("ITEM: TIMESTEP", 0) == 0) break;
  }
  if (!in) return false;
  std::getline(in, line);
  f.step = std::atol(line.c_str());
  std::getline(in, line);
  std::getline(in, line);
  const int n = std::atoi(line.c_str());
  std::getline(in, line);
  if (line.find("xy") != std::string::npos) return false;
  double lo[3], hi[3];
  for (int d = 0; d < 3; ++d) {
    std::getline(in, line);
    std::istringstream row(line);
    row >> lo[d] >> hi[d];
  }
  std::getline(in, line);
  std::istringstream head(line.substr(std::strlen("ITEM: ATOMS")));
  std::vector<std::string> names;
  for (std::string name; head >> name;) names.push_back(name);
  auto col = [&](const char *name) {
    const auto at = std::find(names.begin(), names.end(), name);
    return at == names.end() ? -1 : static_cast<int>(at - names.begin());
  };
  const int cid = col("id"), ctype = col("type"), cx = col("x"), cy = col("y"), cz = col("z");
  if (cid < 0 || cx < 0 || cy < 0 || cz < 0) return false;
  if (n < 0) return false;
  const auto count = static_cast<std::size_t>(n);
  const auto idCol = static_cast<std::size_t>(cid);
  const auto xCol = static_cast<std::size_t>(cx);
  const auto yCol = static_cast<std::size_t>(cy);
  const auto zCol = static_cast<std::size_t>(cz);
  std::vector<long> ids(count);
  std::vector<double> xyz(3 * count);
  std::vector<int> types(count, 1);
  std::vector<std::string> parts(names.size());
  for (std::size_t i = 0; i < count; ++i) {
    std::getline(in, line);
    std::istringstream row(line);
    for (auto &p : parts) row >> p;
    ids[i] = std::atol(parts[idCol].c_str());
    if (ctype >= 0) types[i] = std::atoi(parts[static_cast<std::size_t>(ctype)].c_str());
    xyz[3 * i] = std::atof(parts[xCol].c_str());
    xyz[3 * i + 1] = std::atof(parts[yCol].c_str());
    xyz[3 * i + 2] = std::atof(parts[zCol].c_str());
  }
  std::vector<std::size_t> order(count);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(),
            [&](std::size_t a, std::size_t b) { return ids[a] < ids[b]; });
  f.xyz.resize(xyz.size());
  f.types.resize(count);
  for (std::size_t k = 0; k < count; ++k) {
    for (std::size_t d = 0; d < 3; ++d) f.xyz[3 * k + d] = xyz[3 * order[k] + d];
    f.types[k] = types[order[k]];
  }
  for (int d = 0; d < 3; ++d) {
    f.box9[d] = lo[d];
    f.box9[3 + d] = hi[d] - lo[d];
  }
  return true;
}

Cloud toCloud(const Frame &f) {
  Cloud cloud;
  const int n = static_cast<int>(f.types.size());
  cloud.nop = n;
  cloud.pts.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    auto &p = cloud.pts[static_cast<std::size_t>(i)];
    p.type = f.types[static_cast<std::size_t>(i)];
    p.atomID = i + 1;
    p.molID = i + 1;
    p.x = f.xyz[3 * static_cast<std::size_t>(i)];
    p.y = f.xyz[3 * static_cast<std::size_t>(i) + 1];
    p.z = f.xyz[3 * static_cast<std::size_t>(i) + 2];
    cloud.idIndexMap[i + 1] = i;
  }
  cloud.box = {f.box9[3], f.box9[4], f.box9[5]};
  cloud.boxLow = {f.box9[0], f.box9[1], f.box9[2]};
  return cloud;
}

int check(seams_status s, const char *what) {
  if (s == SEAMS_OK) return 0;
  std::fprintf(stderr, "%s: %s: %s\n", what, seams_status_string(s), seams_last_error());
  return 1;
}

template <typename T>
void put(std::FILE *out, const T *data, std::size_t count) {
  if (count > 0) std::fwrite(data, sizeof(T), count, out);
}

void putCount(std::FILE *out, std::uint64_t value) { put(out, &value, 1); }

void writeCells(std::FILE *out, const seams_voronoi_view &view) {
  putCount(out, view.n_sites);
  putCount(out, view.n_faces);
  putCount(out, view.n_vertices);
  put(out, view.volumes, view.n_sites);
  put(out, view.surface_areas, view.n_sites);
  std::vector<std::uint64_t> sites(view.site_offsets, view.site_offsets + view.n_sites + 1);
  std::vector<std::uint64_t> faces(view.face_offsets, view.face_offsets + view.n_faces + 1);
  put(out, sites.data(), sites.size());
  put(out, view.face_areas, view.n_faces);
  put(out, view.neighbours, view.n_faces);
  put(out, view.shifts, 3 * view.n_faces);
  put(out, faces.data(), faces.size());
  put(out, view.vertex_offsets, 3 * view.n_vertices);
}

void writeWeights(std::FILE *out, const std::vector<chill::VoronoiWeights> &cells) {
  std::vector<std::uint64_t> offsets;
  std::vector<int> neighbours;
  std::vector<double> weights;
  std::vector<std::uint8_t> certified;
  for (const auto &cell : cells) {
    neighbours.insert(neighbours.end(), cell.neighbours.begin(), cell.neighbours.end());
    weights.insert(weights.end(), cell.weights.begin(), cell.weights.end());
    offsets.push_back(neighbours.size());
    certified.push_back(cell.certified ? 1 : 0);
  }
  putCount(out, cells.size());
  putCount(out, neighbours.size());
  put(out, offsets.data(), offsets.size());
  put(out, certified.data(), certified.size());
  put(out, neighbours.data(), neighbours.size());
  put(out, weights.data(), weights.size());
}

double seconds(Clock::time_point t0) {
  return std::chrono::duration<double>(Clock::now() - t0).count();
}

} // namespace

int main(int argc, char **argv) {
  if (argc < 2) {
    std::fprintf(stderr,
                 "usage: %s DUMP [--reps N] [--frames N] [--stride K] [--weights R] "
                 "[--out FILE] [--out-stride K] [--raw FILE]\n",
                 argv[0]);
    return 2;
  }
  const char *dump = argv[1];
  int reps = 1;
  long frameLimit = -1;
  long stride = 1;
  long outStride = 1;
  double weightCutoff = 0.0;
  const char *outPath = nullptr;
  const char *rawPath = nullptr;
  for (int i = 2; i + 1 < argc; i += 2) {
    if (std::strcmp(argv[i], "--reps") == 0) {
      reps = std::max(1, std::atoi(argv[i + 1]));
    } else if (std::strcmp(argv[i], "--frames") == 0) {
      frameLimit = std::atol(argv[i + 1]);
    } else if (std::strcmp(argv[i], "--stride") == 0) {
      stride = std::max(1L, std::atol(argv[i + 1]));
    } else if (std::strcmp(argv[i], "--weights") == 0) {
      weightCutoff = std::atof(argv[i + 1]);
    } else if (std::strcmp(argv[i], "--out") == 0) {
      outPath = argv[i + 1];
    } else if (std::strcmp(argv[i], "--out-stride") == 0) {
      outStride = std::max(1L, std::atol(argv[i + 1]));
    } else if (std::strcmp(argv[i], "--raw") == 0) {
      rawPath = argv[i + 1];
    } else {
      std::fprintf(stderr, "unknown option %s\n", argv[i]);
      return 2;
    }
  }
  std::ifstream in(dump);
  if (!in) {
    std::fprintf(stderr, "cannot read %s\n", dump);
    return 2;
  }
  std::vector<Frame> frames;
  long index = 0;
  for (Frame f; (frameLimit < 0 || static_cast<long>(frames.size()) < frameLimit) &&
                readFrame(in, f);
       f = Frame(), ++index) {
    if (index % stride == 0) frames.push_back(std::move(f));
  }
  if (frames.empty()) {
    std::fprintf(stderr, "%s has no orthorhombic frames\n", dump);
    return 2;
  }
  std::vector<Cloud> clouds;
  if (weightCutoff > 0.0) {
    clouds.reserve(frames.size());
    for (const Frame &f : frames) clouds.push_back(toCloud(f));
  }
  std::FILE *out = outPath != nullptr ? std::fopen(outPath, "wb") : nullptr;
  if (outPath != nullptr && out == nullptr) {
    std::fprintf(stderr, "cannot write %s\n", outPath);
    return 2;
  }
  std::FILE *raw = rawPath != nullptr ? std::fopen(rawPath, "w") : nullptr;
  if (rawPath != nullptr && raw == nullptr) {
    std::fprintf(stderr, "cannot write %s\n", rawPath);
    return 2;
  }
  seams_system *sys = seams_system_create();
  if (sys == nullptr) return 1;
  const auto load = [&](const Frame &f) {
    return check(seams_system_set_frame(sys, f.xyz.data(), static_cast<int>(f.types.size()),
                                        f.box9, f.types.data(), nullptr),
                 "set_frame");
  };

  if (load(frames.front()) != 0) return 1;
  seams_voronoi *warm = nullptr;
  if (check(seams_voronoi_find(sys, 0.0, &warm), "voronoi_find") != 0) return 1;
  seams_voronoi_destroy(warm);
  if (weightCutoff > 0.0) {
    (void)chill::voronoiFacetWeights(clouds.front(), weightCutoff);
  }

  if (raw != nullptr) std::fprintf(raw, "rep frame step sites volumes_s weights_s\n");
  for (int r = 0; r < reps; ++r) {
    double volumes = 0.0;
    double weights = 0.0;
    double volumeSum = 0.0;
    for (std::size_t k = 0; k < frames.size(); ++k) {
      const Frame &f = frames[k];
      if (load(f) != 0) return 1;
      seams_voronoi *cells = nullptr;
      const auto t0 = Clock::now();
      if (check(seams_voronoi_find(sys, 0.0, &cells), "voronoi_find") != 0) return 1;
      const double tv = seconds(t0);
      volumes += tv;
      double tw = 0.0;
      std::vector<chill::VoronoiWeights> facets;
      if (weightCutoff > 0.0) {
        const auto t1 = Clock::now();
        facets = chill::voronoiFacetWeights(clouds[k], weightCutoff);
        tw = seconds(t1);
        weights += tw;
      }
      if (raw != nullptr) {
        std::fprintf(raw, "%d %zu %ld %zu %.9e %.9e\n", r, k, f.step, f.types.size(), tv, tw);
      }
      seams_voronoi_view view{};
      if (check(seams_voronoi_get_view(cells, &view), "voronoi_get_view") != 0) return 1;
      for (std::size_t i = 0; i < view.n_sites; ++i) volumeSum += view.volumes[i];
      if (out != nullptr && r == 0 && static_cast<long>(k) % outStride == 0) {
        putCount(out, static_cast<std::uint64_t>(k));
        writeCells(out, view);
        writeWeights(out, facets);
      }
      seams_voronoi_destroy(cells);
    }
    std::printf("rep %d frames %zu volumes_s %.9f weights_s %.9f volume_sum %.9e\n", r,
                frames.size(), volumes, weights, volumeSum);
    std::fflush(stdout);
  }
  seams_system_destroy(sys);
  if (out != nullptr) std::fclose(out);
  if (raw != nullptr) std::fclose(raw);
  return 0;
}
