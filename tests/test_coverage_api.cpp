#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <seams.h>
#include <seams.hpp>
#include <seams_input.hpp>
#include <topo_two_dim.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace fs = std::filesystem;

struct seams_frame;

extern "C" {
seams_frame *seams_frame_read(const char *path, int frame, int type_filter);
void seams_frame_free(seams_frame *frame);
int seams_frame_index(const seams_frame *frame);
int seams_frame_monolayer(seams_frame *frame, double cutoff, int type, int max_depth,
                          double sheet_area, const char *output_dir, int *counts, int counts_len);
}

namespace {

bool same_bits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

std::string file_text(const fs::path &path) {
  std::ifstream in(path);
  std::ostringstream out;
  out << in.rdbuf();
  return out.str();
}

void fill_cloud(molSys::PointCloud<molSys::Point<double>, double> &cloud, const double *xyz,
                int n, const double *box) {
  cloud.nop = n;
  cloud.box = {box[0], box[1], box[2]};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  cloud.pts.resize(static_cast<std::size_t>(n));
  cloud.idIndexMap.clear();
  for (int i = 0; i < n; ++i) {
    auto &point = cloud.pts[static_cast<std::size_t>(i)];
    point.x = xyz[3 * i];
    point.y = xyz[3 * i + 1];
    point.z = xyz[3 * i + 2];
    point.type = 1;
    point.atomID = i + 1;
    point.molID = point.atomID;
    point.inSlice = true;
    cloud.idIndexMap[point.atomID] = i;
  }
}

} // namespace

TEST_CASE("coverage matches the streamed area on a right triangle", "[coverage][capi]") {
  const double xyz[9] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
  const double box9[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  fill_cloud(cloud, xyz, 3, box9 + 3);
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz, 3, box9, 9, nullptr, nullptr) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  REQUIRE(seams_coverage(sys, 1.5, 0, 3, &xy, &xz, &yz) == SEAMS_OK);
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 1.5, offsets, cols, false));
  const auto sum = topoparam::primitiveRingCoverage(cloud, offsets, cols, 3);
  REQUIRE(same_bits(xy, sum.xy));
  REQUIRE(same_bits(xz, sum.xz));
  REQUIRE(same_bits(yz, sum.yz));
  REQUIRE(xy == 0.5);
  REQUIRE(xz == 0.0);
  REQUIRE(yz == 0.0);
  REQUIRE(seams_coverage(nullptr, 1.5, 0, 3, &xy, &xz, &yz) == SEAMS_ERR_NULL);
  REQUIRE(seams_coverage(sys, 1.5, 0, 3, nullptr, &xz, &yz) == SEAMS_ERR_NULL);
  REQUIRE(seams_coverage(sys, 1.5, 0, 3, &xy, nullptr, &yz) == SEAMS_ERR_NULL);
  REQUIRE(seams_coverage(sys, 1.5, 0, 3, &xy, &xz, nullptr) == SEAMS_ERR_NULL);
  REQUIRE(seams_coverage(sys, 0.0, 0, 3, &xy, &xz, &yz) == SEAMS_ERR_RANGE);
  REQUIRE(seams_coverage(sys, -1.0, 0, 3, &xy, &xz, &yz) == SEAMS_ERR_RANGE);
  REQUIRE(seams_coverage(sys, std::numeric_limits<double>::quiet_NaN(), 0, 3, &xy, &xz, &yz) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_coverage(sys, std::numeric_limits<double>::infinity(), 0, 3, &xy, &xz, &yz) ==
          SEAMS_ERR_RANGE);
  REQUIRE(seams_coverage(sys, 1.5, 0, 2, &xy, &xz, &yz) == SEAMS_ERR_RANGE);
  REQUIRE(seams_coverage(sys, 1.5, 0, 7, &xy, &xz, &yz) == SEAMS_ERR_RANGE);
  seams_system *empty = seams_system_create();
  REQUIRE(empty != nullptr);
  REQUIRE(seams_coverage(empty, 1.5, 0, 3, &xy, &xz, &yz) == SEAMS_ERR_STATE);
  seams_system_destroy(empty);
  seams_system_destroy(sys);
}

TEST_CASE("coverage refuses a list with more entries than an int counts", "[coverage][capi]") {
  // Every atom is a neighbour of all the others.
  constexpr std::size_t n = 46342;
  static_assert(n * (n - 1) > std::numeric_limits<int>::max());
  const std::vector<double> xyz(3 * n, 1.0);
  const double box9[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz.data(), n, box9, 9, nullptr, nullptr) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  CHECK(seams_coverage(sys, 20.0, 0, 3, &xy, &xz, &yz) == SEAMS_ERR_RANGE);
  seams_system_destroy(sys);
}

TEST_CASE("coverage matches the streamed area and the listed area on ice Ih", "[coverage][capi]") {
  molSys::PointCloud<molSys::Point<double>, double> scratch;
  auto cloud = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, scratch);
  REQUIRE(cloud.nop == 128);
  REQUIRE(cloud.box.size() >= 2);
  std::vector<double> xyz(static_cast<std::size_t>(cloud.nop) * 3);
  std::vector<int> types(static_cast<std::size_t>(cloud.nop));
  std::vector<int> ids(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    const auto &point = cloud.pts[static_cast<std::size_t>(i)];
    xyz[static_cast<std::size_t>(3 * i)] = point.x;
    xyz[static_cast<std::size_t>(3 * i + 1)] = point.y;
    xyz[static_cast<std::size_t>(3 * i + 2)] = point.z;
    types[static_cast<std::size_t>(i)] = point.type;
    ids[static_cast<std::size_t>(i)] = point.atomID;
  }
  const double box9[9] = {cloud.boxLow[0], cloud.boxLow[1], cloud.boxLow[2], cloud.box[0],
                          cloud.box[1],     cloud.box[2],     0,             0,
                          0};
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz.data(), static_cast<std::size_t>(cloud.nop), box9, 9,
                                 types.data(), ids.data()) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  REQUIRE(seams_coverage(sys, 3.5, 0, 6, &xy, &xz, &yz) == SEAMS_OK);
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 3.5, offsets, cols, false));
  const auto sum = topoparam::primitiveRingCoverage(cloud, offsets, cols, 6);
  REQUIRE(same_bits(xy, sum.xy));
  REQUIRE(same_bits(xz, sum.xz));
  REQUIRE(same_bits(yz, sum.yz));

  seams_rings *rings = nullptr;
  REQUIRE(seams_rings_find(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, &rings) == SEAMS_OK);
  const int n = seams_rings_count(rings);
  REQUIRE(n > 0);
  std::vector<std::vector<int>> listed(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    std::size_t len = 0;
    REQUIRE(seams_rings_vertices(rings, i, nullptr, 0, &len) == SEAMS_OK);
    listed[static_cast<std::size_t>(i)].resize(len);
    REQUIRE(seams_rings_vertices(rings, i, listed[static_cast<std::size_t>(i)].data(), len, &len) ==
            SEAMS_OK);
  }
  const double sheet = cloud.box[0] * cloud.box[1];
  const auto percent = topoparam::calcCoverageArea(cloud, listed, sheet);
  const double streamed[3] = {xy / sheet * 100.0, xz / sheet * 100.0, yz / sheet * 100.0};
  for (int plane = 0; plane < 3; ++plane) {
    REQUIRE(same_bits(streamed[plane], percent[static_cast<std::size_t>(plane)]));
  }
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

TEST_CASE("coverage matches the listed area on a dump-bcc corner", "[coverage][capi]") {
  molSys::PointCloud<molSys::Point<double>, double> scratch;
  auto full = sinp::readLammpsTrj("traj/bcc-real-30.fixture.lammpstrj", 1, scratch);
  REQUIRE(full.nop == 432);
  // Frame 1 at 3.5 A does not fit as a stored ring list. The corner does,
  // and every neighbour degree stays within the list.
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = full.box;
  cloud.boxLow = full.boxLow;
  cloud.currentFrame = full.currentFrame;
  for (const auto &point : full.pts) {
    if (point.x < 2.5 && point.y < 2.5 && point.z < 2.5) {
      cloud.pts.push_back(point);
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  REQUIRE(cloud.nop > 3);
  REQUIRE(cloud.nop <= 64);
  std::vector<double> xyz(static_cast<std::size_t>(cloud.nop) * 3);
  std::vector<int> types(static_cast<std::size_t>(cloud.nop));
  std::vector<int> ids(static_cast<std::size_t>(cloud.nop));
  cloud.idIndexMap.clear();
  for (int i = 0; i < cloud.nop; ++i) {
    auto &point = cloud.pts[static_cast<std::size_t>(i)];
    point.atomID = i + 1;
    point.molID = point.atomID;
    point.inSlice = true;
    cloud.idIndexMap[point.atomID] = i;
    xyz[static_cast<std::size_t>(3 * i)] = point.x;
    xyz[static_cast<std::size_t>(3 * i + 1)] = point.y;
    xyz[static_cast<std::size_t>(3 * i + 2)] = point.z;
    types[static_cast<std::size_t>(i)] = point.type;
    ids[static_cast<std::size_t>(i)] = point.atomID;
  }
  const double box9[9] = {cloud.boxLow[0], cloud.boxLow[1], cloud.boxLow[2], cloud.box[0],
                          cloud.box[1],     cloud.box[2],     0,             0,
                          0};
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz.data(), static_cast<std::size_t>(cloud.nop), box9, 9,
                                 types.data(), ids.data()) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  REQUIRE(seams_coverage(sys, 3.5, 0, 6, &xy, &xz, &yz) == SEAMS_OK);
  seams_rings *rings = nullptr;
  REQUIRE(seams_rings_find(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, &rings) == SEAMS_OK);
  const int n = seams_rings_count(rings);
  REQUIRE(n > 0);
  std::vector<std::vector<int>> listed(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    std::size_t len = 0;
    REQUIRE(seams_rings_vertices(rings, i, nullptr, 0, &len) == SEAMS_OK);
    listed[static_cast<std::size_t>(i)].resize(len);
    REQUIRE(seams_rings_vertices(rings, i, listed[static_cast<std::size_t>(i)].data(), len, &len) ==
            SEAMS_OK);
  }
  const double sheet = cloud.box[0] * cloud.box[1];
  const auto percent = topoparam::calcCoverageArea(cloud, listed, sheet);
  const double streamed[3] = {xy / sheet * 100.0, xz / sheet * 100.0, yz / sheet * 100.0};
  for (int plane = 0; plane < 3; ++plane) {
    REQUIRE(same_bits(streamed[plane], percent[static_cast<std::size_t>(plane)]));
  }
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

TEST_CASE("the monolayer writer keeps the ice Ih coverage files", "[coverage][driver]") {
  molSys::PointCloud<molSys::Point<double>, double> scratch;
  auto cloud = sinp::readLammpsTrj("traj/ice1h.lammpstrj", 1, scratch);
  REQUIRE(cloud.nop == 128);
  seams_frame *frame = seams_frame_read("traj/ice1h.lammpstrj", 1, 0);
  REQUIRE(frame != nullptr);
  const int frame_no = seams_frame_index(frame);
  cloud.currentFrame = frame_no;
  const double sheet = cloud.box[0] * cloud.box[1];
  auto ids = nneigh::neighListO(3.5, cloud, 1);
  auto idx = nneigh::neighbourListByIndex(cloud, ids);
  auto rings = primitive::ringNetwork(idx, 6);
  const fs::path root =
      fs::temp_directory_path() / ("seams-coverage-api-" + std::to_string(static_cast<long>(getpid())));
  fs::remove_all(root);
  const fs::path old_dir = root / "old";
  const fs::path neu_dir = root / "new";
  fs::create_directories(old_dir);
  fs::create_directories(neu_dir);
  std::string old_path = old_dir.string();
  if (old_path.back() != '/') {
    old_path.push_back('/');
  }
  REQUIRE(ring::polygonRingAnalysis(old_path, rings, idx, cloud, 6, sheet, frame_no) == 0);
  int counts[8] = {};
  REQUIRE(seams_frame_monolayer(frame, 3.5, 1, 6, sheet, neu_dir.string().c_str(), counts, 8) == 0);
  std::vector<fs::path> old_files;
  std::vector<fs::path> new_files;
  for (const auto &entry : fs::recursive_directory_iterator(old_dir)) {
    if (entry.is_regular_file()) {
      old_files.push_back(fs::relative(entry.path(), old_dir));
    }
  }
  for (const auto &entry : fs::recursive_directory_iterator(neu_dir)) {
    if (entry.is_regular_file()) {
      new_files.push_back(fs::relative(entry.path(), neu_dir));
    }
  }
  std::sort(old_files.begin(), old_files.end());
  std::sort(new_files.begin(), new_files.end());
  REQUIRE(old_files == new_files);
  for (const auto &name : old_files) {
    REQUIRE(file_text(old_dir / name) == file_text(neu_dir / name));
  }
  seams_frame_free(frame);
  fs::remove_all(root);
}

TEST_CASE("coverage streams dense frames past degree 64", "[coverage][capi]") {
  molSys::PointCloud<molSys::Point<double>, double> scratch;
  auto cloud = sinp::readLammpsTrj("traj/bcc-real-30.fixture.lammpstrj", 1, scratch);
  REQUIRE(cloud.nop == 432);
  std::vector<int> offsets;
  std::vector<int> cols;
  REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, 2.75, offsets, cols, false));
  int maxDegree = 0;
  for (int i = 0; i < cloud.nop; ++i) {
    maxDegree = std::max(maxDegree,
                         offsets[static_cast<std::size_t>(i) + 1] -
                             offsets[static_cast<std::size_t>(i)]);
  }
  REQUIRE(maxDegree > 64);

  std::vector<double> xyz(static_cast<std::size_t>(cloud.nop) * 3);
  std::vector<int> types(static_cast<std::size_t>(cloud.nop));
  std::vector<int> ids(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    const auto &point = cloud.pts[static_cast<std::size_t>(i)];
    xyz[static_cast<std::size_t>(3 * i)] = point.x;
    xyz[static_cast<std::size_t>(3 * i + 1)] = point.y;
    xyz[static_cast<std::size_t>(3 * i + 2)] = point.z;
    types[static_cast<std::size_t>(i)] = point.type;
    ids[static_cast<std::size_t>(i)] = point.atomID;
  }
  const double box9[9] = {cloud.boxLow[0], cloud.boxLow[1], cloud.boxLow[2], cloud.box[0],
                          cloud.box[1],     cloud.box[2],     0,             0,
                          0};
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz.data(), static_cast<std::size_t>(cloud.nop), box9, 9,
                                 types.data(), ids.data()) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  REQUIRE(seams_coverage(sys, 2.75, 0, 4, &xy, &xz, &yz) == SEAMS_OK);
  const auto sum = topoparam::primitiveRingCoverage(cloud, offsets, cols, 4);
  REQUIRE(same_bits(xy, sum.xy));
  REQUIRE(same_bits(xz, sum.xz));
  REQUIRE(same_bits(yz, sum.yz));

  const auto rings = primitive::ringNetwork(offsets, cols, 4);
  const double sheet = cloud.box[0] * cloud.box[1];
  const auto listed = topoparam::calcCoverageArea(cloud, rings, sheet);
  const double streamed[3] = {xy / sheet * 100.0, xz / sheet * 100.0, yz / sheet * 100.0};
  for (int plane = 0; plane < 3; ++plane) {
    const double want = listed[static_cast<std::size_t>(plane)];
    const double scale = std::max(1.0, std::abs(want));
    REQUIRE_THAT(streamed[plane], Catch::Matchers::WithinAbs(want, 1e-12 * scale));
  }
  seams_system_destroy(sys);
}

TEST_CASE("coverage filters by species and matches the C++ wrapper", "[coverage][capi]") {
  const double xyz[18] = {
      0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
      0.0, 0.0, 4.0, 0.0, 2.0, 4.0, 0.0, 0.0, 6.0,
  };
  const int types[6] = {1, 1, 1, 2, 2, 2};
  const double box9[9] = {0, 0, 0, 20, 20, 20, 0, 0, 0};

  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  REQUIRE(seams_system_set_atoms(sys, xyz, 6, box9, 9, types, nullptr) == SEAMS_OK);
  double xy = 0, xz = 0, yz = 0;
  REQUIRE(seams_coverage(sys, 3.0, 1, 6, &xy, &xz, &yz) == SEAMS_OK);
  REQUIRE(same_bits(xy, 0.5));
  REQUIRE(same_bits(xz, 0.0));
  REQUIRE(same_bits(yz, 0.0));

  REQUIRE(seams_coverage(sys, 3.0, 2, 6, &xy, &xz, &yz) == SEAMS_OK);
  REQUIRE(same_bits(xy, 0.0));
  REQUIRE(same_bits(xz, 0.0));
  REQUIRE(same_bits(yz, 2.0));

  REQUIRE(seams_coverage(sys, 3.0, 99, 6, &xy, &xz, &yz) == SEAMS_OK);
  REQUIRE(same_bits(xy, 0.0));
  REQUIRE(same_bits(xz, 0.0));
  REQUIRE(same_bits(yz, 0.0));

  REQUIRE(seams_coverage(sys, 3.0, 0, 6, &xy, &xz, &yz) == SEAMS_OK);
  REQUIRE(same_bits(xy, 0.5));
  REQUIRE(same_bits(xz, 0.0));
  REQUIRE(same_bits(yz, 2.0));

  seams::System cpp;
  cpp.set_frame(xyz, box9, types);
  const auto area = cpp.coverage(3.0, 0, 6);
  REQUIRE(same_bits(area[0], xy));
  REQUIRE(same_bits(area[1], xz));
  REQUIRE(same_bits(area[2], yz));

  seams_system_destroy(sys);
}

TEST_CASE("coverage matches the listed area on triclinic boxes", "[coverage][capi]") {
  const double box9[9] = {0.0, 0.0, 0.0, 6.0, 6.0, 6.0, 2.8, 1.9, 1.6};
  auto check_tilted = [&](int n, double cutoff, int depth, bool exact_bits) {
    std::vector<double> xyz(static_cast<std::size_t>(n) * 3);
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    cloud.nop = n;
    REQUIRE(nneigh::setBoxFromLammpsEdges(cloud.box, cloud.boxLow, box9[0], box9[1], box9[2],
                                          box9[3], box9[4], box9[5], box9[6], box9[7], box9[8]));
    cloud.currentFrame = 1;
    cloud.pts.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      const double f1 = std::fmod(0.37 * static_cast<double>(i) + 0.13, 1.0);
      const double f2 = std::fmod(0.61 * static_cast<double>(i) + 0.29, 1.0);
      const double f3 = std::fmod(0.83 * static_cast<double>(i) + 0.07, 1.0);
      const double x = box9[3] * f1 + box9[6] * f2 + box9[7] * f3;
      const double y = box9[4] * f2 + box9[8] * f3;
      const double z = box9[5] * f3;
      xyz[static_cast<std::size_t>(3 * i)] = x;
      xyz[static_cast<std::size_t>(3 * i + 1)] = y;
      xyz[static_cast<std::size_t>(3 * i + 2)] = z;
      auto &p = cloud.pts[static_cast<std::size_t>(i)];
      p.x = x;
      p.y = y;
      p.z = z;
      p.type = 1;
      p.atomID = i + 1;
      p.molID = p.atomID;
      p.inSlice = true;
      cloud.idIndexMap[p.atomID] = i;
    }
    seams_system *sys = seams_system_create();
    REQUIRE(sys != nullptr);
    REQUIRE(seams_system_set_atoms(sys, xyz.data(), static_cast<std::size_t>(n), box9, 9,
                                   nullptr, nullptr) == SEAMS_OK);
    double xy = 0, xz = 0, yz = 0;
    REQUIRE(seams_coverage(sys, cutoff, 0, depth, &xy, &xz, &yz) == SEAMS_OK);

    std::vector<int> offsets;
    std::vector<int> cols;
    REQUIRE(nneigh::orthoFullCsr(cloud, nullptr, cutoff, offsets, cols, false));
    int maxDegree = 0;
    for (int i = 0; i < n; ++i) {
      maxDegree = std::max(maxDegree,
                           offsets[static_cast<std::size_t>(i) + 1] -
                               offsets[static_cast<std::size_t>(i)]);
    }
    if (exact_bits) {
      REQUIRE(maxDegree <= 64);
    } else {
      REQUIRE(maxDegree > 64);
    }

    const auto rings = primitive::ringNetwork(offsets, cols, depth);
    REQUIRE(!rings.empty());
    const double sheet = cloud.box[0] * cloud.box[1];
    const auto listed = topoparam::calcCoverageArea(cloud, rings, sheet);
    const double streamed[3] = {xy / sheet * 100.0, xz / sheet * 100.0, yz / sheet * 100.0};
    for (int plane = 0; plane < 3; ++plane) {
      const double want = listed[static_cast<std::size_t>(plane)];
      if (exact_bits) {
        REQUIRE(same_bits(streamed[plane], want));
      } else {
        const double scale = std::max(1.0, std::abs(want));
        REQUIRE_THAT(streamed[plane], Catch::Matchers::WithinAbs(want, 1e-11 * scale));
      }
    }
    seams_system_destroy(sys);
  };

  check_tilted(18, 2.9, 6, true);
  check_tilted(72, 4.9, 3, false);
}
