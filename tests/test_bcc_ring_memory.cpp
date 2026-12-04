// Copyright (c) d-SEAMS developers
// A 432-atom body-centred cell at 3.5 A has 627824952 primitive rings.
// Storing each ring is what coverage and quench ran out of memory on.
// The count and the size histogram have to match that census under an
// address-space cap the stored list cannot fit in, and ring 0 has to be
// the first ring of the same search.

#include "seams.h"

#include <franzblau.hpp>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstring>
#include <string>
#include <vector>

#include <sys/resource.h>

namespace {

void require_ok(seams_status rc) {
  if (rc != SEAMS_OK) {
    FAIL(std::string(seams_status_string(rc)) + " " + seams_last_error_message());
  }
}

struct AddressCap {
  rlimit saved{};
  bool on = false;
  explicit AddressCap(rlim_t bytes) {
    REQUIRE(getrlimit(RLIMIT_AS, &saved) == 0);
    rlimit lim = saved;
    lim.rlim_cur = bytes;
    REQUIRE(setrlimit(RLIMIT_AS, &lim) == 0);
    on = true;
  }
  ~AddressCap() {
    if (on) {
      setrlimit(RLIMIT_AS, &saved);
    }
  }
  AddressCap(const AddressCap &) = delete;
  AddressCap &operator=(const AddressCap &) = delete;
};

long peak_rss_kb() {
  struct rusage usage {};
  if (getrusage(RUSAGE_SELF, &usage) != 0) {
    return -1;
  }
  return usage.ru_maxrss;
}

seams_status identity_quench(const double *xyz, size_t n, const double *box9, size_t box_len,
                             double *xyz_out, size_t xyz_out_len, double *box9_out,
                             size_t box9_out_len, void *) {
  if (xyz != nullptr && xyz_out != nullptr) {
    const std::size_t ncopy = std::min(xyz_out_len, n * 3);
    std::memcpy(xyz_out, xyz, ncopy * sizeof(double));
  }
  if (box9 != nullptr && box9_out != nullptr && box_len >= 9 && box9_out_len >= 9) {
    std::memcpy(box9_out, box9, 9 * sizeof(double));
  }
  return SEAMS_OK;
}

} // namespace

TEST_CASE("a four-cycle is still the stored ring list", "[bcc_rings]") {
  const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
  const double box[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  require_ok(seams_set_num_threads(1));
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  require_ok(seams_system_set_atoms(sys, xyz, 4, box, 9, nullptr, nullptr));
  seams_rings *rings = nullptr;
  require_ok(seams_rings_find(sys, 1.2, 0, SEAMS_GRAPH_CUTOFF, 6, &rings));
  REQUIRE(seams_rings_count(rings) == 1);
  int hist[8] = {};
  require_ok(seams_rings_histogram(rings, hist, 8));
  REQUIRE(hist[4] == 1);
  int atoms[8] = {};
  std::size_t n_out = 0;
  require_ok(seams_rings_vertices(rings, 0, atoms, 8, &n_out));
  REQUIRE(n_out == 4);
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

TEST_CASE("body-centred cutoff rings are counted under a 6 GiB cap", "[bcc_rings]") {
  constexpr int cells = 6;
  constexpr double origin = -0.31;
  constexpr double length = 7.438;
  constexpr double step = length / static_cast<double>(cells);
  std::vector<double> xyz;
  xyz.reserve(static_cast<std::size_t>(cells) * cells * cells * 2 * 3);
  for (int iz = 0; iz < cells; ++iz) {
    for (int iy = 0; iy < cells; ++iy) {
      for (int ix = 0; ix < cells; ++ix) {
        const double x = origin + ix * step;
        const double y = origin + iy * step;
        const double z = origin + iz * step;
        xyz.insert(xyz.end(), {x, y, z, x + 0.5 * step, y + 0.5 * step, z + 0.5 * step});
      }
    }
  }
  const std::size_t n = xyz.size() / 3;
  REQUIRE(n == 432);
  const double box[9] = {origin, origin, origin, length, length, length, 0, 0, 0};

  require_ok(seams_set_num_threads(1));
  seams_system *sys = seams_system_create();
  REQUIRE(sys != nullptr);
  require_ok(seams_system_set_atoms(sys, xyz.data(), n, box, 9, nullptr, nullptr));

  seams_neighbours *nb = nullptr;
  require_ok(seams_neighbours_build(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, &nb));
  std::size_t n_off = 0;
  std::size_t nnz = 0;
  require_ok(seams_neighbours_copy(nb, nullptr, 0, &n_off, nullptr, 0, &nnz));
  std::vector<int> offsets(n_off);
  std::vector<int> cols(nnz);
  require_ok(seams_neighbours_copy(nb, offsets.data(), n_off, &n_off, cols.data(), nnz, &nnz));
  seams_neighbours_destroy(nb);
  int max_deg = 0;
  for (int i = 0; i + 1 < static_cast<int>(offsets.size()); ++i) {
    max_deg = std::max(max_deg, offsets[static_cast<std::size_t>(i) + 1] - offsets[static_cast<std::size_t>(i)]);
  }
  REQUIRE(max_deg == 168);

  const rlim_t cap = static_cast<rlim_t>(6) * 1024 * 1024 * 1024;
  AddressCap limit(cap);

  seams_rings *rings = nullptr;
  require_ok(seams_rings_find(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, &rings));
  int hist[8] = {};
  require_ok(seams_rings_histogram(rings, hist, 8));
  REQUIRE(hist[3] == 1071360);
  REQUIRE(hist[4] == 12541176);
  REQUIRE(hist[5] == 614212416);
  REQUIRE(hist[6] == 0);
  const int total = hist[3] + hist[4] + hist[5];
  REQUIRE(total == 627824952);
  REQUIRE(seams_rings_count(rings) == total);
  std::size_t n_rings = 0;
  require_ok(seams_rings_nrings(rings, &n_rings));
  REQUIRE(n_rings == static_cast<std::size_t>(total));

  int scratch[8] = {};
  std::size_t n_out = 0;
  REQUIRE(seams_rings_vertices(rings, -1, scratch, 8, &n_out) == SEAMS_ERR_RANGE);
  REQUIRE(seams_rings_vertices(rings, total, scratch, 8, &n_out) == SEAMS_ERR_RANGE);

  std::vector<int> raw(n), quenched(n);
  int counts_raw[9] = {};
  int counts_q[9] = {};
  int rings_raw[8] = {};
  int rings_q[8] = {};
  int h_raw = 0, h_q = 0, h_delta = 0, ring_delta = 0, class_delta = 0;
  require_ok(seams_quenched_analysis(sys, identity_quench, nullptr, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, 1, 2,
                                     2.42, 30.0, raw.data(), raw.size(), quenched.data(), quenched.size(),
                                     counts_raw, counts_q, rings_raw, rings_q, 7, &h_raw, &h_q, &h_delta,
                                     &ring_delta, &class_delta));
  REQUIRE(rings_raw[3] == 1071360);
  REQUIRE(rings_raw[4] == 12541176);
  REQUIRE(rings_raw[5] == 614212416);
  REQUIRE(rings_raw[6] == 0);
  REQUIRE(rings_q[3] == rings_raw[3]);
  REQUIRE(rings_q[4] == rings_raw[4]);
  REQUIRE(rings_q[5] == rings_raw[5]);
  REQUIRE(rings_q[6] == 0);
  REQUIRE(ring_delta == 0);

  std::vector<char> mask(n, 0);
  mask[0] = 1;
  const auto src0 = primitive::ringNetwork(offsets, cols, 6, mask);
  REQUIRE(!src0.empty());
  int atoms[8] = {};
  require_ok(seams_rings_vertices(rings, 0, atoms, 8, &n_out));
  REQUIRE(n_out == src0.front().size());
  REQUIRE(std::equal(src0.front().begin(), src0.front().end(), atoms));

  const long peak = peak_rss_kb();
  REQUIRE(peak > 0);
  REQUIRE(peak < 2000000);

  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}
